#!/usr/bin/env python3
"""Copy MemProtMD DPPC simulation files from Oxford's file storage to s3://memprotmd-data/pdb/<entry>/memprotmd/dppc/.

Four sets, each from <oxford>/simulations/<folder>/:
  ready       files/structures/ready.pdb -> pdb/<entry>/input/<entry>-ready.pdb, as it is (the simulation's input)
  structures  files/structures/{web_vis,cg,at,distortions,group_{head,tail,solvent}.contacts}.pdb
              -> structures/<name>.pdb
  data        files/contacts/{by_resid_postprocess,relative_z_histogram}.csv -> contacts/<name>.csv
              {thinning,build_ss_topology,leaflet_summary,sim_validate,sim_complete}.latest.yml -> analysis/<name>.latest.yml
  images      images/<view>.jpg (the 12 views the entry page shows) -> images/<view>.jpg

Each file is checked as it arrives: HTTP 200, as many bytes as the server announced, and the right kind of content
(PDB: ATOM or HETATM records; CSV: a header row with commas; YAML: a key; JPEG: the JPEG signature). A file Oxford
does not have (404) is recorded as missing, not as an error. PDB, CSV and YAML files are stored gzipped (level 9, no
time stamp) with Content-Encoding: gzip, so the URL keeps its name and browsers unpack them; JPEGs are stored as they
are. Every object carries the size and SHA-256 of the file as Oxford serves it as metadata (bytes, sha256) and the
SHA-256 of the stored bytes as its S3 checksum.

Uploads are create-only (If-None-Match: *): an existing object is never replaced, except by copy_file(replace=True),
which sync_simfiles.py uses for a simulation Oxford has rerun: a stored file whose size or SHA-256 differs from
Oxford's is then replaced, conditional on the object being the one just read (If-Match). Every object is checked after upload
with HeadObject. An object already stored by this script (its encoding, and size and SHA-256 in its metadata) is not
fetched from Oxford again: it was checked when it was written, and a repeated run only fills the gaps. With
--refetch, every file is fetched again and compared with what is stored. Writes RESULTS.tsv, one row per file; exits
1 if any file is neither verified nor missing.

Usage: copy_simfiles.py SITE SET IDS SHARD NSHARDS RESULTS.tsv [--dry-run] [--minutes=M] [--refetch]
  SITE      the site directory (memprotmd), for data/index.json and each entry's folder name
  SET       ready, structures, data or images
  IDS       'all' or entry IDs (pdb_00001a0s or 1a0s), comma or space separated
  SHARD/NSHARDS   this job's share of the IDs
  --dry-run fetch, check and pack, but send nothing to S3
  --minutes start no new file after M minutes (the S3 session lasts an hour); the files left are recorded as
            'not attempted' and a later run picks them up
"""
import base64
import gzip
import hashlib
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor

BUCKET = 'memprotmd-data'
ORIGIN = 'https://memprotmd.bioch.ox.ac.uk/data/memprotmd/simulations/'
VIEWS = ['top-distortions', 'front-distortions', 'bottom-distortions', 'front-cg_lipids', 'front-at_lipids', 'front-cartoon'] + \
        ['front-contacts-%s-%s' % (g, r) for g in ('head', 'tail', 'solvent') for r in ('cartoon', 'surface')]
# set -> [(path under the simulation folder, path under memprotmd/dppc/, kind)]
SETS = {
    'ready': [('files/structures/ready.pdb', 'input/ready.pdb', 'ready')],
    'structures': [('files/structures/%s.pdb' % n, 'structures/%s.pdb' % n, 'pdb') for n in
                   ['web_vis', 'cg', 'at', 'distortions', 'group_head.contacts', 'group_tail.contacts', 'group_solvent.contacts']],
    'data': [('files/contacts/%s.csv' % n, 'contacts/%s.csv' % n, 'csv') for n in ('by_resid_postprocess', 'relative_z_histogram')] +
            [('%s.latest.yml' % n, 'analysis/%s.latest.yml' % n, 'yml') for n in
             ('thinning', 'build_ss_topology', 'leaflet_summary', 'sim_validate', 'sim_complete')],
    'images': [('images/%s.jpg' % v, 'images/%s.jpg' % v, 'jpg') for v in VIEWS],
}
KIND = {   # content check, content type, stored gzipped
    'pdb': (re.compile(rb'^(ATOM  |HETATM)', re.M), 'chemical/x-pdb', True),
    'csv': (re.compile(rb'\A[^\n]*,[^\n]*\n'), 'text/csv', True),
    'yml': (re.compile(rb'^[A-Za-z_][^\n:]*:', re.M), 'application/yaml', True),
    'jpg': (re.compile(rb'\A\xff\xd8\xff'), 'image/jpeg', False),
    'ready': (re.compile(rb'^(ATOM  |HETATM)', re.M), 'chemical/x-pdb', False),   # stored plain, as before
}
UA = {'User-Agent': 'memprotmd-copy-simfiles (GitHub Actions)'}


def site_id(i):
    i = i.strip().lower()
    return i if i.startswith('pdb_') else 'pdb_0000' + i


def fetch(url, kind, tries=6):
    """(bytes, None), (None, 'missing'), or (None, reason) after every try failed."""
    why = None
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=300) as r:
                want = r.headers.get('Content-Length')
                raw = r.read()
            if want is not None and len(raw) != int(want):
                why = 'short read: %d of %s bytes' % (len(raw), want)
            elif not KIND[kind][0].search(raw):
                why = 'not a %s file' % kind
            else:
                return raw, None
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None, 'missing'
            why = 'HTTP %d' % e.code
        except Exception as e:
            why = '%s: %s' % (type(e).__name__, str(e)[:100])
        time.sleep(min(60, 5 * 2 ** k))
    return None, why


def head(s3, key):
    from botocore.exceptions import ClientError
    try:
        return s3.head_object(Bucket=BUCKET, Key=key, ChecksumMode='ENABLED')
    except ClientError as e:
        if e.response['Error']['Code'] in ('404', 'NoSuchKey', 'NotFound'):
            return None
        raise


def b64(hexs):
    return base64.b64encode(bytes.fromhex(hexs)).decode()


REFETCH = False


def key_of(sid, dest):
    if dest == 'input/ready.pdb':
        return 'pdb/%s/input/%s-ready.pdb' % (sid, sid)
    return 'pdb/%s/memprotmd/dppc/%s' % (sid, dest)


def identity(h, enc):
    """(bytes, sha256) of the file as Oxford served it, from a stored object's head: its metadata, or for a plain
    object stored without metadata (ready.pdb from the sweep) its size and full-object SHA-256 checksum."""
    if h is None or h.get('ContentEncoding') != enc:
        return None
    meta = h.get('Metadata') or {}
    if re.fullmatch(r'[0-9a-f]{64}', meta.get('sha256', '')) and meta.get('bytes', '').isdigit():
        return meta['bytes'], meta['sha256']
    c = h.get('ChecksumSHA256') or ''
    if enc is None and c and '-' not in c:
        return str(h['ContentLength']), base64.b64decode(c).hex()
    return None


def copy_file(s3, sid, folder, src, dest, kind, replace=False):
    """One row of the results: entry, file, bytes, sha256, stored bytes, result.
    replace: fetch the file even if stored, and replace a stored copy that differs (a rerun simulation)."""
    url = ORIGIN + '%s/%s' % (folder, src)
    key = key_of(sid, dest)
    check, ctype, packed = KIND[kind]
    enc = 'gzip' if packed else None
    h = None
    if s3 is not None:
        try:
            h = head(s3, key)
        except Exception as e:
            return [sid, dest, '', '', '', 'error: %s: %s' % (type(e).__name__, str(e)[:150])]
        have = identity(h, enc)
        if have and not REFETCH and not replace:
            return [sid, dest, have[0], have[1], str(h['ContentLength']), 'already present, verified when written']
    raw, why = fetch(url, kind)
    if raw is None:
        if why == 'missing' and h is not None:
            # nothing is deleted: the publishing role cannot, and a file Oxford dropped is better kept than lost
            return [sid, dest, '', '', str(h['ContentLength']), 'missing at Oxford, stored copy kept']
        return [sid, dest, '', '', '', 'missing at Oxford' if why == 'missing' else 'error: fetch: ' + why]
    sha = hashlib.sha256(raw).hexdigest()
    body = gzip.compress(raw, compresslevel=9, mtime=0) if packed else raw
    bsha = hashlib.sha256(body).hexdigest()
    row = [sid, dest, str(len(raw)), sha, str(len(body))]
    if s3 is None:
        return row + ['dry run, packed']
    try:
        from botocore.exceptions import ClientError
        action = 'already present'
        same = identity(h, enc) == (str(len(raw)), sha)
        if h is None or (replace and not same):
            extra = {'ContentEncoding': enc} if enc else {}
            cond = {'IfMatch': h['ETag']} if h is not None else {'IfNoneMatch': '*'}
            try:
                s3.put_object(Bucket=BUCKET, Key=key, Body=body, ChecksumAlgorithm='SHA256',
                              ChecksumSHA256=b64(bsha), ContentType=ctype, Metadata={'sha256': sha, 'bytes': str(len(raw))},
                              **cond, **extra)
                action = 'uploaded' if h is None else 'replaced'
            except ClientError as e:
                if e.response['Error']['Code'] not in ('PreconditionFailed', 'ConditionalRequestConflict'):
                    raise
                if h is not None:
                    return row + ['error: changed by someone else while being replaced']
            h = head(s3, key)
        elif same:
            action = 'unchanged' if replace else 'already present'
        if h is None:
            return row + ['error: not found after upload']
        if identity(h, enc) != (str(len(raw)), sha):
            return row + ['error: %s; stored file is a different one (%s)' % (action, identity(h, enc))]
        if action in ('uploaded', 'replaced') and (h['ContentLength'] != len(body) or h.get('ChecksumSHA256') != b64(bsha)):
            return row + ['error: %s; stored size or checksum does not match' % action]
        return row + [action + ', verified']
    except Exception as e:  # report and carry on; the run fails at the end
        return row + ['error: %s: %s' % (type(e).__name__, str(e)[:150])]


def main(site, which, ids, shard, nshards, results, dry=False, minutes=None):
    if which not in SETS:
        sys.exit('SET must be one of ' + ', '.join(SETS))
    idx = json.load(open(os.path.join(site, 'data', 'index.json')))
    known = sorted(r[0] for r in idx['pdb'])
    if ids.strip().lower() == 'all':
        want = known
    else:
        want = sorted({site_id(i) for i in re.split(r'[\s,]+', ids.strip()) if i})
        unknown = sorted(set(want) - set(known))
        if unknown:
            sys.exit('not MemProtMD entries: ' + ' '.join(unknown))
    want = want[int(shard)::int(nshards)]
    jobs = []
    for sid in want:
        e = json.load(open(os.path.join(site, 'data', 'entries', sid + '.json')))
        folder = e.get('files')
        if e.get('pending') and not folder:     # a baseline entry: Oxford has no simulation of it yet
            print('%s: no simulation yet, skipped' % sid)
            continue
        if not folder or not re.fullmatch(r'[0-9a-z_]+_default_dppc', folder):
            sys.exit('%s: no simulation folder in its entry record' % sid)
        jobs += [(sid, folder) + f for f in SETS[which]]
    s3 = None
    if not dry:
        import boto3
        from botocore.config import Config
        s3 = boto3.client('s3', region_name='eu-north-1', config=Config(retries={'max_attempts': 8, 'mode': 'adaptive'}))
    print('%d entries, %d files in shard %s of %s' % (len(want), len(jobs), shard, nshards), flush=True)
    rows, t0 = [], time.time()

    def work(j):
        if minutes and time.time() - t0 > minutes * 60:
            return [j[0], j[3], '', '', '', 'not attempted (time limit)']
        return copy_file(s3, *j)
    with ThreadPoolExecutor(4) as pool:   # gentle on Oxford's server
        for i, r in enumerate(pool.map(work, jobs)):
            rows.append(r)
            if i % 200 == 199:
                print('%d of %d files, %.0f min' % (i + 1, len(jobs), (time.time() - t0) / 60), flush=True)
    with open(results, 'w') as f:
        f.write('entry\tfile\tbytes\tsha256\tstored_bytes\tresult\n')
        for r in rows:
            f.write('\t'.join(r) + '\n')
    bad = [r for r in rows if r[-1].startswith('error')]
    miss = [r for r in rows if r[-1] == 'missing at Oxford']
    raw = sum(int(r[2]) for r in rows if r[2])
    gz = sum(int(r[4]) for r in rows if r[4])
    print('%d files: %d uploaded, %d already present, %d missing at Oxford, %d not attempted, %d errors; '
          '%.2f GB unpacked, %.2f GB stored, %.0f min'
          % (len(rows), sum(r[-1].startswith('uploaded') for r in rows), sum(r[-1].startswith('already') for r in rows),
             len(miss), sum(r[-1].startswith('not attempted') for r in rows), len(bad), raw / 1e9, gz / 1e9,
             (time.time() - t0) / 60))
    for r in bad[:50]:
        print('ERROR', r[0], r[1], r[-1])
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    a = [x for x in sys.argv[1:] if not x.startswith('--')]
    mins = next((float(x.split('=')[1]) for x in sys.argv[1:] if x.startswith('--minutes=')), None)
    REFETCH = '--refetch' in sys.argv
    if len(a) != 6:
        sys.exit(__doc__)
    main(*a, dry='--dry-run' in sys.argv, minutes=mins)
