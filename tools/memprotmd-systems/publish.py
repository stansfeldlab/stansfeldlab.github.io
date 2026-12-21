#!/usr/bin/env python3
"""Publish reviewed entries of a "MemProtMD systems" run to s3://memprotmd-data/pdb/pdb_0000<id>/.

For each entry: every 'staged' dataset becomes 'validated' (validation 'passed', with the review statement, the
systems run and the date); 'failed' and 'pending' datasets stay as they are. layout.py check must then pass, which
for a validated dataset requires its model file, the software and the deposited CIF. Uploads are create-only
(If-None-Match: *) with a SHA-256 checksum, and every object is checked afterwards with HeadObject (size and
SHA-256). Data files go first, then the datasets' metadata.json, and the entry's metadata.json last: the website
reads an entry only through that file, so an entry that fails part-way is never shown. An entry whose metadata.json
is already in S3 is left alone (create-only: published entries are never changed).

The CHARMM36 force field CCD2MD ships with each system (topology/charmm36-ccd2md.ff/, about 8 MB) is the same in
almost every build, so it is stored once: share_forcefield uploads it to ccd2md/forcefields/charmm36-ccd2md.ff-<id>/,
where <id> is a hash of its files' names and SHA-256, and takes it out of the entry. The dataset's metadata.json
records the shared folder with every file's size and SHA-256 under "forcefield"; to run a system, copy that folder
to topology/charmm36-ccd2md.ff/ (topol.top includes it there). A build whose force field differs gets its own folder.

Text files (.pdb, .cif, .itp, .top, .mdp, .json, .tsv, .txt, .gro) are stored gzipped and served with
Content-Encoding: gzip, as the copy of Oxford's files is: browsers and Mol* unpack them on the fly; with curl, use
--compressed. The gzip stream is deterministic (no name, mtime 0), so a repeated upload stores the same bytes. The
entries' metadata.json files stay plain. Every object carries the unpacked file's size and SHA-256 as metadata
(x-amz-meta-bytes, x-amz-meta-sha256: the values in the dataset's "files"), and its S3 checksum is that of the
stored bytes; both are checked after upload.

Usage: publish.py SYSTEMS_DIR IDS REVIEW RUN_URL RESULTS.tsv     (SYSTEMS_DIR holds pdb/pdb_0000<id>/...)
"""
import base64
import datetime
import gzip
import hashlib
import json
import re
import shutil
import sys
from pathlib import Path

import boto3
from botocore.config import Config
from botocore.exceptions import ClientError

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'memprotmd-layout'))
import layout  # noqa: E402

BUCKET = 'memprotmd-data'
FF = 'charmm36-ccd2md.ff'
SHARED = 'ccd2md/forcefields/'
PACK = {'.pdb', '.cif', '.itp', '.top', '.mdp', '.json', '.tsv', '.txt', '.gro'}   # stored gzipped
TYPES = {'.pdb': 'chemical/x-pdb', '.cif': 'chemical/x-cif', '.json': 'application/json',
         '.npz': 'application/octet-stream'}


def remote(s3, key):
    """(stored bytes, stored sha256 hex, unpacked bytes, unpacked sha256, content encoding) of an object, or None."""
    try:
        h = s3.head_object(Bucket=BUCKET, Key=key, ChecksumMode='ENABLED')
    except ClientError as e:
        if e.response['Error']['Code'] in ('404', 'NoSuchKey', 'NotFound'):
            return None
        raise
    b64 = h.get('ChecksumSHA256')
    meta = h.get('Metadata') or {}
    return (h['ContentLength'], base64.b64decode(b64).hex() if b64 and '-' not in b64 else None,
            int(meta['bytes']) if 'bytes' in meta else None, meta.get('sha256'), h.get('ContentEncoding'))


def packed(path):
    """The bytes to store and their Content-Encoding: gzipped (deterministically) for text files, except metadata.json."""
    raw = path.read_bytes()
    if path.suffix in PACK and path.name != 'metadata.json':
        return gzip.compress(raw, compresslevel=9, mtime=0), 'gzip'
    return raw, None


def put(s3, key, path):
    """Upload create-only and verify; returns 'uploaded' or 'already present' (identical), else raises.
    An object already there passes if its stored bytes match what would be stored now, or, for an object written
    before files were packed, if it is that file unpacked."""
    want = layout.digest(path)
    body, enc = packed(path)
    stored = {'bytes': len(body), 'sha256': hashlib.sha256(body).hexdigest()}
    action = 'already present'
    if remote(s3, key) is None:
        try:
            extra = {'ContentEncoding': enc} if enc else {}
            s3.put_object(Bucket=BUCKET, Key=key, Body=body, IfNoneMatch='*', ChecksumAlgorithm='SHA256',
                          ChecksumSHA256=base64.b64encode(bytes.fromhex(stored['sha256'])).decode(),
                          ContentType=TYPES.get(path.suffix, 'text/plain'),
                          Metadata={'sha256': want['sha256'], 'bytes': str(want['bytes'])}, **extra)
            action = 'uploaded'
        except ClientError as e:
            if e.response['Error']['Code'] not in ('PreconditionFailed', 'ConditionalRequestConflict'):
                raise
    have = remote(s3, key)
    fresh = have and have[:2] == (stored['bytes'], stored['sha256']) and have[4] == enc and \
        have[2:4] == (want['bytes'], want['sha256'])
    legacy = have and have[:2] == (want['bytes'], want['sha256']) and not have[4]
    if not (fresh or legacy):
        raise RuntimeError(f'{key}: remote {have} does not match {stored["bytes"]} bytes stored ({enc or "plain"}), '
                           f'{want["bytes"]} bytes unpacked, sha256 {want["sha256"]}')
    return action


def share_forcefield(s3, base, key):
    """Move each CCD2MD dataset's force field to the shared folder named by its contents; returns those folders."""
    entry = base / 'pdb' / key
    folders = []
    for name in ('ccd2md/dppc', 'ccd2md/physiological'):
        ff = entry / name / 'topology' / FF
        meta_path = entry / name / 'metadata.json'
        if not ff.is_dir() or not meta_path.is_file():
            continue
        files = [{'path': p.relative_to(ff).as_posix(), **layout.digest(p)} for p in sorted(ff.rglob('*')) if p.is_file()]
        if not files:
            continue
        ident = hashlib.sha256(''.join(f"{f['path']}\t{f['sha256']}\n" for f in files).encode()).hexdigest()[:16]
        folder = f'{SHARED}{FF}-{ident}/'
        for f in files:                      # shared copy first, so no entry ever points at a missing file
            put(s3, folder + f['path'], ff / f['path'])
        meta = json.loads(meta_path.read_text())
        prefix = f'topology/{FF}/'
        meta['files'] = [f for f in meta['files'] if not f['path'].startswith(prefix)]
        meta['forcefield'] = {**(meta.get('forcefield') or {'name': FF}), 'path': prefix, 'shared': folder,
                              'files': files,
                              'note': 'not stored with the entry: the identical files are in the shared folder (same bucket); '
                                      'copy them to ' + prefix + ' before running, as topol.top includes them from there'}
        meta_path.write_text(json.dumps(meta, indent=2) + '\n')
        shutil.rmtree(ff)
        folders.append(folder)
    return folders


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
            if remote(s3, f'pdb/{key}/metadata.json') is None:
                share_forcefield(s3, base, key)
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
