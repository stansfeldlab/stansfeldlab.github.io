#!/usr/bin/env python3
"""Copy each MemProtMD DPPC simulation's structure files from Oxford's file storage to
s3://memprotmd-data/pdb/<entry>/memprotmd/dppc/structures/<name>.pdb.

The files, all from <oxford>/simulations/<folder>/files/structures/:
  web_vis.pdb                       the snapshot the site's 3D view shows
  cg.pdb                            the coarse-grained system at the end of the simulation
  at.pdb                            the atomistic conversion of that system (MemProtMD's own, not CCD2MD's)
  distortions.pdb                   the bilayer distortion around the protein
  group_{head,tail,solvent}.contacts.pdb   the protein with contacts to lipid heads, tails and solvent

Each file is checked as it arrives: HTTP 200, as many bytes as the server announced, and PDB records inside. A file
Oxford does not have (404) is recorded as missing, not as an error. Files are stored gzipped (level 9, no time stamp)
with Content-Encoding: gzip, so the URL still ends .pdb and browsers unpack them. The object carries the size and
SHA-256 of the unpacked file as metadata (bytes, sha256) and the SHA-256 of the stored bytes as its S3 checksum.

Uploads are create-only (If-None-Match: *): an existing object is never replaced. Every object is checked after upload
with HeadObject. An object already stored by this script (gzip encoding, unpacked size and SHA-256 in its metadata) is
not fetched from Oxford again: it was checked when it was written, and a repeated run only fills the gaps. With
--refetch, every file is fetched again and compared with what is stored. Writes RESULTS.tsv, one row per file; exits 1 if any file is neither verified nor missing.

Usage: copy_structures.py SITE IDS SHARD NSHARDS RESULTS.tsv [--dry-run] [--minutes=M] [--refetch]
  SITE      the site directory (memprotmd), for data/index.json and each entry's folder name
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
NAMES = ['web_vis', 'cg', 'at', 'distortions', 'group_head.contacts', 'group_tail.contacts', 'group_solvent.contacts']
UA = {'User-Agent': 'memprotmd-copy-structures (GitHub Actions)'}
RECORD = re.compile(rb'^(ATOM  |HETATM)', re.M)


def site_id(i):
    i = i.strip().lower()
    return i if i.startswith('pdb_') else 'pdb_0000' + i


def fetch(url, tries=6):
    """(bytes, None), (None, 'missing'), or (None, reason) after every try failed."""
    why = None
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=300) as r:
                want = r.headers.get('Content-Length')
                raw = r.read()
            if want is not None and len(raw) != int(want):
                why = 'short read: %d of %s bytes' % (len(raw), want)
            elif not RECORD.search(raw):
                why = 'no ATOM or HETATM records'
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


def copy_file(s3, sid, folder, name):
    """One row of the results: entry, file, unpacked bytes, unpacked sha256, stored bytes, result."""
    url = ORIGIN + '%s/files/structures/%s.pdb' % (folder, name)
    key = 'pdb/%s/memprotmd/dppc/structures/%s.pdb' % (sid, name)
    if s3 is not None and not REFETCH:
        try:
            h = head(s3, key)
        except Exception as e:
            return [sid, name, '', '', '', 'error: %s: %s' % (type(e).__name__, str(e)[:150])]
        meta = (h or {}).get('Metadata') or {}
        if h is not None and h.get('ContentEncoding') == 'gzip' and re.fullmatch(r'[0-9a-f]{64}', meta.get('sha256', '')) \
                and meta.get('bytes', '').isdigit():
            return [sid, name, meta['bytes'], meta['sha256'], str(h['ContentLength']), 'already present, verified when written']
    raw, why = fetch(url)
    if raw is None:
        return [sid, name, '', '', '', 'missing at Oxford' if why == 'missing' else 'error: fetch: ' + why]
    sha = hashlib.sha256(raw).hexdigest()
    gz = gzip.compress(raw, compresslevel=9, mtime=0)
    gsha = hashlib.sha256(gz).hexdigest()
    row = [sid, name, str(len(raw)), sha, str(len(gz))]
    if s3 is None:
        return row + ['dry run, packed']
    try:
        from botocore.exceptions import ClientError
        h = head(s3, key)
        action = 'already present'
        if h is None:
            try:
                s3.put_object(Bucket=BUCKET, Key=key, Body=gz, IfNoneMatch='*', ChecksumAlgorithm='SHA256',
                              ChecksumSHA256=b64(gsha), ContentType='chemical/x-pdb', ContentEncoding='gzip',
                              Metadata={'sha256': sha, 'bytes': str(len(raw))})
                action = 'uploaded'
            except ClientError as e:
                if e.response['Error']['Code'] not in ('PreconditionFailed', 'ConditionalRequestConflict'):
                    raise
            h = head(s3, key)
        if h is None:
            return row + ['error: not found after upload']
        meta = h.get('Metadata') or {}
        if meta.get('sha256') != sha or meta.get('bytes') != str(len(raw)):
            return row + ['error: %s; stored file is a different one (sha256 %s)' % (action, meta.get('sha256'))]
        if action == 'uploaded' and (h['ContentLength'] != len(gz) or h.get('ChecksumSHA256') != b64(gsha)):
            return row + ['error: uploaded; stored size or checksum does not match']
        if h.get('ContentEncoding') != 'gzip':
            return row + ['error: %s; stored without Content-Encoding gzip' % action]
        return row + [action + ', verified']
    except Exception as e:  # report and carry on; the run fails at the end
        return row + ['error: %s: %s' % (type(e).__name__, str(e)[:150])]


def main(site, ids, shard, nshards, results, dry=False, minutes=None):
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
        if not folder or not re.fullmatch(r'[0-9a-z_]+_default_dppc', folder):
            sys.exit('%s: no simulation folder in its entry record' % sid)
        jobs += [(sid, folder, n) for n in NAMES]
    s3 = None
    if not dry:
        import boto3
        from botocore.config import Config
        s3 = boto3.client('s3', region_name='eu-north-1', config=Config(retries={'max_attempts': 8, 'mode': 'adaptive'}))
    print('%d entries, %d files in shard %s of %s' % (len(want), len(jobs), shard, nshards), flush=True)
    rows, t0 = [], time.time()

    def work(j):
        if minutes and time.time() - t0 > minutes * 60:
            return [j[0], j[2], '', '', '', 'not attempted (time limit)']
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
    if len(a) != 5:
        sys.exit(__doc__)
    main(*a, dry='--dry-run' in sys.argv, minutes=mins)
