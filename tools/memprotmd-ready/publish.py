#!/usr/bin/env python3
"""Publish swept MemProtMD ready.pdb files to s3://memprotmd-data/pdb/pdb_0000<id>/input/pdb_0000<id>-ready.pdb.

Each file must match the sweep manifest (size, SHA-256) before it is sent. Uploads are create-only
(If-None-Match: *) with a SHA-256 checksum; an existing object is never replaced, only checked. Every object is
checked afterwards with HeadObject (size and SHA-256). Writes RESULTS.tsv; exits 1 if any entry is not verified.

Usage: publish.py MANIFEST.tsv FILES_DIR IDS RESULTS.tsv       (IDS: 'all' or comma/space separated IDs)
"""
import base64
import csv
import hashlib
import os
import re
import sys
from concurrent.futures import ThreadPoolExecutor

import boto3
from botocore.config import Config
from botocore.exceptions import ClientError

BUCKET = 'memprotmd-data'


def key_for(pid):
    return f'pdb/pdb_0000{pid}/input/pdb_0000{pid}-ready.pdb'


def remote(s3, key):
    """(bytes, sha256 hex) of an existing object, or None."""
    try:
        h = s3.head_object(Bucket=BUCKET, Key=key, ChecksumMode='ENABLED')
    except ClientError as e:
        if e.response['Error']['Code'] in ('404', 'NoSuchKey', 'NotFound'):
            return None
        raise
    b64 = h.get('ChecksumSHA256')
    return h['ContentLength'], (base64.b64decode(b64).hex() if b64 and '-' not in b64 else None)


def publish(s3, row, files):
    pid, want_b, want_s = row['id'], int(row['bytes']), row['sha256']
    key = key_for(pid)
    path = os.path.join(files, pid + '.pdb')
    try:
        raw = open(path, 'rb').read()
        if len(raw) != want_b or hashlib.sha256(raw).hexdigest() != want_s:
            return pid, key, 'local file does not match the manifest'
        have = remote(s3, key)
        action = 'already present'
        if have is None:
            try:
                s3.put_object(Bucket=BUCKET, Key=key, Body=raw, IfNoneMatch='*', ChecksumAlgorithm='SHA256',
                              ChecksumSHA256=base64.b64encode(bytes.fromhex(want_s)).decode(),
                              ContentType='chemical/x-pdb')
                action = 'uploaded'
            except ClientError as e:
                if e.response['Error']['Code'] not in ('PreconditionFailed', 'ConditionalRequestConflict'):
                    raise
            have = remote(s3, key)
        if have is None:
            return pid, key, 'not found after upload'
        if have != (want_b, want_s):
            return pid, key, f'{action}; remote {have[0]} bytes, sha256 {have[1]} does not match'
        return pid, key, action + ', verified'
    except Exception as e:  # report and carry on; the run fails at the end
        return pid, key, f'error: {type(e).__name__}: {str(e)[:150]}'


def main(manifest, files, ids, results):
    rows = [r for r in csv.DictReader(open(manifest), delimiter='\t') if r['status'] == 'ok']
    for r in rows:
        if not re.fullmatch(r'[1-9][0-9a-z]{3}', r['id']) or not re.fullmatch(r'[0-9a-f]{64}', r['sha256']):
            sys.exit(f"manifest row not valid: {r['id']}")
    if ids.strip().lower() != 'all':
        want = set(re.split(r'[\s,]+', ids.strip().lower())) - {''}
        unknown = want - {r['id'] for r in rows}
        if unknown:
            sys.exit(f"not in the sweep manifest as ok: {' '.join(sorted(unknown))}")
        rows = [r for r in rows if r['id'] in want]
    s3 = boto3.client('s3', region_name='eu-north-1', config=Config(retries={'max_attempts': 8, 'mode': 'adaptive'}))
    with ThreadPoolExecutor(8) as pool:
        out = list(pool.map(lambda r: publish(s3, r, files), rows))
    with open(results, 'w') as f:
        f.write('id\tkey\tresult\n')
        for row in sorted(out):
            f.write('\t'.join(row) + '\n')
    bad = [o for o in out if not o[2].endswith('verified')]
    print(f'{len(out)} entries: {sum(o[2].startswith("uploaded") for o in out)} uploaded, '
          f'{sum(o[2].startswith("already") for o in out) - sum(1 for o in bad if o[2].startswith("already"))} already '
          f'present and verified, {len(bad)} not verified')
    for o in bad[:50]:
        print('NOT VERIFIED', *o)
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    main(*sys.argv[1:])
