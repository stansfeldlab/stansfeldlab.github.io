#!/usr/bin/env python3
"""Publish reviewed entries of a "MemProtMD systems" run to s3://memprotmd-data/pdb/pdb_0000<id>/.

For each entry: every 'staged' dataset becomes 'validated' (validation 'passed', with the review statement, the
systems run and the date); 'failed' and 'pending' datasets stay as they are. layout.py check must then pass, which
for a validated dataset requires its model file, the software and the deposited CIF. Uploads are create-only
(If-None-Match: *) with a SHA-256 checksum, and every object is checked afterwards with HeadObject (size and
SHA-256). Data files go first, then the datasets' metadata.json, and the entry's metadata.json last: the website
reads an entry only through that file, so an entry that fails part-way is never shown. An entry whose metadata.json
is already in S3 is left alone (create-only: published entries are never changed).

Usage: publish.py SYSTEMS_DIR IDS REVIEW RUN_URL RESULTS.tsv     (SYSTEMS_DIR holds pdb/pdb_0000<id>/...)
"""
import base64
import datetime
import json
import re
import sys
from pathlib import Path

import boto3
from botocore.config import Config
from botocore.exceptions import ClientError

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'memprotmd-layout'))
import layout  # noqa: E402

BUCKET = 'memprotmd-data'
TYPES = {'.pdb': 'chemical/x-pdb', '.cif': 'chemical/x-cif', '.json': 'application/json',
         '.npz': 'application/octet-stream'}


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


def put(s3, key, path):
    """Upload create-only and verify; returns 'uploaded' or 'already present' (identical), else raises."""
    want = layout.digest(path)
    action = 'already present'
    if remote(s3, key) is None:
        try:
            s3.put_object(Bucket=BUCKET, Key=key, Body=path.read_bytes(), IfNoneMatch='*', ChecksumAlgorithm='SHA256',
                          ChecksumSHA256=base64.b64encode(bytes.fromhex(want['sha256'])).decode(),
                          ContentType=TYPES.get(path.suffix, 'text/plain'))
            action = 'uploaded'
        except ClientError as e:
            if e.response['Error']['Code'] not in ('PreconditionFailed', 'ConditionalRequestConflict'):
                raise
    have = remote(s3, key)
    if have != (want['bytes'], want['sha256']):
        raise RuntimeError(f'{key}: remote {have} does not match {want["bytes"]} bytes, sha256 {want["sha256"]}')
    return action


def validate(base, key, review, run, today):
    entry = base / 'pdb' / key
    root = json.loads((entry / 'metadata.json').read_text())
    marked = []
    for name, ref in root['datasets'].items():
        meta_path = entry / ref['metadata']
        meta = json.loads(meta_path.read_text())
        if meta['status'] != 'staged':
            continue
        meta.update(status='validated', validation='passed',
                    validation_record={'review': review, 'systems_run': run, 'date': today})
        meta_path.write_text(json.dumps(meta, indent=2) + '\n')
        ref['status'] = 'validated'
        marked.append(name)
    (entry / 'metadata.json').write_text(json.dumps(root, indent=2) + '\n')
    layout.check(base, key)
    return marked


def publish(s3, base, key):
    entry = base / 'pdb' / key
    if remote(s3, f'pdb/{key}/metadata.json') is not None:
        return 'already published (left unchanged)'
    files = sorted(p for p in entry.rglob('*') if p.is_file())
    data = [p for p in files if p.name != 'metadata.json']
    metas = [p for p in files if p.name == 'metadata.json' and p.parent != entry]
    counts = {'uploaded': 0, 'already present': 0}
    for p in data + metas + [entry / 'metadata.json']:
        counts[put(s3, f'pdb/{key}/{p.relative_to(entry).as_posix()}', p)] += 1
    return f"{counts['uploaded']} uploaded, {counts['already present']} already present, all verified"


def main(systems, ids, review, run, results):
    base = Path(systems)
    want = sorted(set(re.split(r'[\s,]+', ids.strip().lower())) - {''})
    if not want or not all(re.fullmatch(r'[1-9][0-9a-z]{3}', i) for i in want):
        sys.exit('IDS must be PDB IDs')
    if not review.strip():
        sys.exit('a review statement is required')
    today = datetime.date.today().isoformat()
    s3 = boto3.client('s3', region_name='eu-north-1', config=Config(retries={'max_attempts': 8, 'mode': 'adaptive'}))
    out = []
    for i in want:
        key = layout.canonical(i)
        try:
            if not (base / 'pdb' / key / 'metadata.json').is_file():
                raise RuntimeError('not assembled in this run')
            marked = validate(base, key, review.strip(), run, today)
            if not marked:
                raise RuntimeError('no staged dataset to validate')
            out.append((i, ','.join(marked), publish(s3, base, key)))
        except Exception as e:  # report and carry on; the run fails at the end
            out.append((i, '', f'error: {type(e).__name__}: {str(e)[:200]}'))
    with open(results, 'w') as f:
        f.write('id\tvalidated\tresult\n')
        for row in out:
            f.write('\t'.join(row) + '\n')
    for row in out:
        print(*row, sep='\t')
    sys.exit(1 if any(r[2].startswith('error') for r in out) else 0)


if __name__ == '__main__':
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    main(*sys.argv[1:])
