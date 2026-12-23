#!/usr/bin/env python3
"""Store MemProtMD's ready-to-run simulation zips (Oxford's files/run/at.zip and cg.zip) as parts, so the entry page
can rebuild them without keeping 175 GB of zips.

Each zip is fetched from Oxford, checked (HTTP 200, full length, a valid zip whose members pass their CRC) and split:
  structures  a member identical (SHA-256) to the entry's stored structures/at.pdb or cg.pdb: not stored again
  shared      a member identical to a file in SITE/run-files/ (index.json; force field, lipid topologies, mdp files,
              readme): served by the site, not stored
  entry       anything else (topol.top, posre*.itp, protein topologies, index files): stored gzipped (level 9, no time
              stamp, Content-Encoding: gzip, size and SHA-256 as metadata) at memprotmd/dppc/run/<at|cg>/<member name>
Then the manifest, memprotmd/dppc/run/<at|cg>.json, lists every member in the zip's order with its name, size, SHA-256,
time stamp and source, and the zip's own size and SHA-256. The manifest is written last, so an entry without one is
unfinished and a later run completes it. All writes are create-only (If-None-Match: *) and checked afterwards, except
with replace=True (sync of a rerun simulation, with a role that may overwrite).

Usage: copy_runs.py SITE IDS SHARD NSHARDS RESULTS.tsv [--dry-run] [--minutes=M]
Writes RESULTS.tsv (entry, file, bytes, sha256, stored bytes, result); exits 1 if any had an error.
"""
import hashlib
import io
import json
import os
import re
import sys
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import copy_simfiles as cs  # noqa: E402

cs.KIND['zip'] = (re.compile(rb'\APK\x03\x04'), 'application/zip', False)
COORDS = {'at': re.compile(r'^atomistic-system\.pdb$'), 'cg': re.compile(r'^[0-9a-z_]+-coarsegrain\.pdb$')}
SHARED = {}


def load_shared(site):
    SHARED.update(json.load(open(os.path.join(site, 'run-files', 'index.json'))))


def stored_sha(sid, kind):
    """SHA-256 of the entry's structures/<kind>.pdb as Oxford served it, from its metadata (read anonymously: the bucket
    is public); None if it is not stored."""
    import urllib.error
    import urllib.request
    url = 'https://%s.s3.eu-north-1.amazonaws.com/%s' % (cs.BUCKET, cs.key_of(sid, 'structures/%s.pdb' % kind))
    for k in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, method='HEAD'), timeout=60) as r:
                return r.headers.get('x-amz-meta-sha256')
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                return None
            err = e
        except Exception as e:
            err = e
        time.sleep(2 ** k)
    raise RuntimeError('cannot read %s: %s' % (url, err))


def put_part(s3, sid, name, raw, ctype, packed=True, replace=False):
    """Store one object create-only (or replacing, if asked) and check it; returns the result text."""
    from botocore.exceptions import ClientError
    key = cs.key_of(sid, name)
    sha = hashlib.sha256(raw).hexdigest()
    body = cs.gzip.compress(raw, compresslevel=9, mtime=0) if packed else raw
    enc = 'gzip' if packed else None
    h = cs.head(s3, key)
    if h is not None and cs.identity(h, enc) == (str(len(raw)), sha):
        return 'already present, verified'
    if h is not None and not replace:
        return 'error: a different file is stored'
    cond = {'IfMatch': h['ETag']} if h is not None else {'IfNoneMatch': '*'}
    extra = {'ContentEncoding': enc} if enc else {}
    try:
        s3.put_object(Bucket=cs.BUCKET, Key=key, Body=body, ChecksumAlgorithm='SHA256', ChecksumSHA256=cs.b64(
            hashlib.sha256(body).hexdigest()), ContentType=ctype, Metadata={'sha256': sha, 'bytes': str(len(raw))},
            **cond, **extra)
    except ClientError as e:
        if e.response['Error']['Code'] not in ('PreconditionFailed', 'ConditionalRequestConflict'):
            raise
    h = cs.head(s3, key)
    if h is None or cs.identity(h, enc) != (str(len(raw)), sha):
        return 'error: not stored as sent'
    return ('replaced' if cond.get('IfMatch') else 'uploaded') + ', verified'


def copy_zip(s3, sid, folder, kind, replace=False):
    """Rows for one zip: one per stored part, and one for the zip as a whole. Never raises: a failure is a row."""
    try:
        return _copy_zip(s3, sid, folder, kind, replace)
    except Exception as e:
        return [[sid, '%s.zip' % kind, '', '', '', 'error: %s: %s' % (type(e).__name__, str(e)[:150])]]


def _copy_zip(s3, sid, folder, kind, replace):
    man_key = cs.key_of(sid, 'run/%s.json' % kind)
    if s3 is not None and not replace and cs.head(s3, man_key) is not None:
        return [[sid, '%s.zip' % kind, '', '', '', 'already present, verified when written']]
    raw, why = cs.fetch(cs.ORIGIN + '%s/files/run/%s.zip' % (folder, kind), 'zip')
    if raw is None:
        return [[sid, '%s.zip' % kind, '', '', '', 'missing at Oxford' if why == 'missing' else 'error: fetch: ' + why]]
    zsha = hashlib.sha256(raw).hexdigest()
    try:
        z = zipfile.ZipFile(io.BytesIO(raw))
        bad = z.testzip()
    except Exception as e:
        return [[sid, '%s.zip' % kind, str(len(raw)), zsha, '', 'error: not a valid zip: %s' % e]]
    if bad:
        return [[sid, '%s.zip' % kind, str(len(raw)), zsha, '', 'error: bad CRC in %s' % bad]]
    try:
        coords = stored_sha(sid, kind)
    except Exception as e:
        return [[sid, '%s.zip' % kind, '', '', '', 'error: %s: %s' % (type(e).__name__, str(e)[:150])]]
    rows, members = [], []
    for i in z.infolist():
        if i.is_dir():
            continue
        b = z.read(i)
        sha = hashlib.sha256(b).hexdigest()
        m = {'name': i.filename, 'bytes': len(b), 'sha256': sha, 'date_time': list(i.date_time)}
        if COORDS[kind].match(i.filename) and coords == sha:
            m['source'] = 'structures/%s.pdb' % kind
        elif sha in SHARED:
            m['source'] = 'shared'
        else:
            if '..' in i.filename or i.filename.startswith('/'):
                return [[sid, '%s.zip' % kind, str(len(raw)), zsha, '', 'error: unsafe member name %r' % i.filename]]
            m['source'] = 'run/%s/%s' % (kind, i.filename)
            res = 'dry run' if s3 is None else put_part(s3, sid, m['source'], b, 'application/octet-stream', replace=replace)
            rows.append([sid, m['source'], str(len(b)), sha, '', res])
        members.append(m)
    man = {'zip': '%s.zip' % kind, 'oxford': {'folder': folder, 'bytes': len(raw), 'sha256': zsha}, 'members': members,
           'shared_files': 'https://stansfeldlab.github.io/memprotmd/run-files/<sha256>'}
    if any(r[-1].startswith('error') for r in rows):
        return rows + [[sid, '%s.zip' % kind, str(len(raw)), zsha, '', 'error: parts failed; no manifest written']]
    if s3 is None:
        return rows + [[sid, '%s.zip' % kind, str(len(raw)), zsha, '', 'dry run: %d members, %d stored, %d shared, %d from '
                        'structures' % (len(members), *(sum(m['source'].startswith(p) for m in members) for p in
                                                         ('run/', 'shared', 'structures')))]]
    res = put_part(s3, sid, 'run/%s.json' % kind, json.dumps(man, indent=1).encode(), 'application/json', packed=False,
                   replace=replace)
    return rows + [[sid, '%s.zip' % kind, str(len(raw)), zsha, '', ('manifest ' + res) if not res.startswith('error')
                    else res]]


def main(site, ids, shard, nshards, results, dry=False, minutes=None):
    load_shared(site)
    idx = json.load(open(os.path.join(site, 'data', 'index.json')))
    known = sorted(r[0] for r in idx['pdb'])
    want = known if ids.strip().lower() == 'all' else sorted({cs.site_id(i) for i in re.split(r'[\s,]+', ids.strip()) if i})
    unknown = sorted(set(want) - set(known))
    if unknown:
        sys.exit('not MemProtMD entries: ' + ' '.join(unknown))
    want = want[int(shard)::int(nshards)]
    jobs = []
    for sid in want:
        rec = json.load(open(os.path.join(site, 'data', 'entries', sid + '.json')))
        folder = rec.get('files') or ''
        if rec.get('pending') and not folder:     # a baseline entry: Oxford has no simulation of it yet
            print('%s: no simulation yet, skipped' % sid)
            continue
        if not re.fullmatch(r'[0-9a-z_]+_default_dppc', folder):
            sys.exit('%s: no simulation folder in its entry record' % sid)
        jobs += [(sid, folder, k) for k in ('cg', 'at')]
    s3 = None
    if not dry:
        import boto3
        from botocore.config import Config
        s3 = boto3.client('s3', region_name='eu-north-1', config=Config(retries={'max_attempts': 8, 'mode': 'adaptive'}))
    print('%d entries, %d zips in shard %s of %s' % (len(want), len(jobs), shard, nshards), flush=True)
    rows, t0 = [], time.time()

    def work(j):
        if minutes and time.time() - t0 > minutes * 60:
            return [[j[0], '%s.zip' % j[2], '', '', '', 'not attempted (time limit)']]
        return copy_zip(s3, *j)
    with ThreadPoolExecutor(4) as pool:   # gentle on Oxford's server
        for i, r in enumerate(pool.map(work, jobs)):
            rows += r
            if i % 100 == 99:
                print('%d of %d zips, %.0f min' % (i + 1, len(jobs), (time.time() - t0) / 60), flush=True)
    with open(results, 'w') as f:
        f.write('entry\tfile\tbytes\tsha256\tstored_bytes\tresult\n')
        for r in rows:
            f.write('\t'.join(r) + '\n')
    zips = [r for r in rows if r[1].endswith('.zip')]
    bad = [r for r in rows if r[-1].startswith('error')]
    print('%d zips: %d done now, %d already done, %d missing at Oxford, %d not attempted; %d parts uploaded; %d errors; '
          '%.2f GB of zips read, %.0f min'
          % (len(zips), sum(r[-1].startswith(('manifest', 'dry run')) for r in zips),
             sum(r[-1].startswith('already') for r in zips), sum(r[-1] == 'missing at Oxford' for r in zips),
             sum(r[-1].startswith('not attempted') for r in zips), sum(r[-1].startswith('uploaded') for r in rows),
             len(bad), sum(int(r[2]) for r in zips if r[2]) / 1e9, (time.time() - t0) / 60))
    for r in bad[:50]:
        print('ERROR', r[0], r[1], r[-1])
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    a = [x for x in sys.argv[1:] if not x.startswith('--')]
    mins = next((float(x.split('=')[1]) for x in sys.argv[1:] if x.startswith('--minutes=')), None)
    if len(a) != 5:
        sys.exit(__doc__)
    main(*a, dry='--dry-run' in sys.argv, minutes=mins)
