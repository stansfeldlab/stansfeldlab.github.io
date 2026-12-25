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

Adding a dataset to a published entry (--add ccd2md/physiological): an entry published with DPPC only keeps its
physiological dataset 'pending' or 'failed'. With --add, only that dataset is taken from this run: it must be
'staged' here and 'pending' or 'failed' in S3. A validated dataset is replaced only when a reviewed deletion
(memprotmd-delete.yml) has removed all its files first (a beta-barrel built lying flat, for example); --add
ccd2md/dppc then rebuilds the DPPC dataset the same way, and its validation record says it replaced a deleted one. Its force field is shared as
above, it is marked validated and checked on its own (layout.check_dataset), its files are uploaded (an object a
failed build left at the same key is replaced), then its metadata.json, then the entry's metadata.json: the published
one with only that dataset's status changed, written with If-Match on the version read at the start, so a concurrent
change is refused rather than overwritten. Replacing needs the MemProtMDAddDataset role (tools/memprotmd-aws); the
bucket's versioning keeps every replaced object recoverable. Files of the earlier failed build that the new one does
not have stay in S3, unlisted.

Usage: publish.py SYSTEMS_DIR IDS REVIEW RUN_URL RESULTS.tsv [--add DATASET]   (SYSTEMS_DIR holds pdb/pdb_0000<id>/...)
"""
import base64
import datetime
import gzip
import hashlib
import json
import re
import urllib.parse
import urllib.request
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import boto3
from botocore.config import Config
from botocore.exceptions import ClientError

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'memprotmd-layout'))
sys.path.insert(0, str(Path(__file__).resolve().parent))
import boxcheck  # noqa: E402
import layout  # noqa: E402

BUCKET = 'memprotmd-data'
WORKERS = 16          # files of one entry uploaded at a time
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


def put(s3, key, path, replace=False, if_match=None):
    """Upload create-only and verify; returns 'uploaded' or 'already present' (identical), else raises.
    An object already there passes if its stored bytes match what would be stored now, or, for an object written
    before files were packed, if it is that file unpacked. With replace, an object that differs is overwritten
    (If-Match on its ETag, or on IF_MATCH when given) and 'replaced' is returned."""
    want = layout.digest(path)
    body, enc = packed(path)
    stored = {'bytes': len(body), 'sha256': hashlib.sha256(body).hexdigest()}
    action = 'already present'
    have = remote(s3, key)
    if have is not None and replace:
        same = have[:2] == (stored['bytes'], stored['sha256']) and have[4] == enc and \
            have[2:4] == (want['bytes'], want['sha256'])
        if not same:
            extra = {'ContentEncoding': enc} if enc else {}
            s3.put_object(Bucket=BUCKET, Key=key, Body=body, IfMatch=if_match or etag(s3, key), ChecksumAlgorithm='SHA256',
                          ChecksumSHA256=base64.b64encode(bytes.fromhex(stored['sha256'])).decode(),
                          ContentType=TYPES.get(path.suffix, 'text/plain'),
                          Metadata={'sha256': want['sha256'], 'bytes': str(want['bytes'])}, **extra)
            action = 'replaced'
    elif have is None:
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


def put_all(s3, pairs):
    """put() each (key, path), several at a time; returns the actions. The first failure is raised, after the uploads
    under way have finished, so nothing that depends on these files is written after it."""
    with ThreadPoolExecutor(WORKERS) as pool:
        return list(pool.map(lambda kp: put(s3, *kp), pairs))


def etag(s3, key):
    return s3.head_object(Bucket=BUCKET, Key=key)['ETag']


def share_forcefield(s3, base, key, names=('ccd2md/dppc', 'ccd2md/physiological')):
    """Move each CCD2MD dataset's force field to the shared folder named by its contents; returns those folders."""
    entry = base / 'pdb' / key
    folders = []
    for name in names:
        ff = entry / name / 'topology' / FF
        meta_path = entry / name / 'metadata.json'
        if not ff.is_dir() or not meta_path.is_file():
            continue
        files = [{'path': p.relative_to(ff).as_posix(), **layout.digest(p)} for p in sorted(ff.rglob('*')) if p.is_file()]
        if not files:
            continue
        ident = hashlib.sha256(''.join(f"{f['path']}\t{f['sha256']}\n" for f in files).encode()).hexdigest()[:16]
        folder = f'{SHARED}{FF}-{ident}/'
        # shared copy first, so no entry ever points at a missing file
        put_all(s3, [(folder + f['path'], ff / f['path']) for f in files])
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


def check_pose(name, meta, review):
    """Refuse a CCD2MD build whose pose in the membrane looks wrong (posecheck.py), unless the review statement says
    that a person looked at it."""
    pose = ((meta.get('build') or {}).get('ccd2md') or {}).get('pose_check') or {}
    if pose.get('ok') is False and 'pose reviewed' not in review.lower():
        raise RuntimeError(f"{name}: pose to review ({'; '.join(pose.get('reasons', []))}); to publish it anyway, say "
                           "'pose reviewed' in the review statement")


def check_box(name, entry):
    """Refuse a system whose protein is too near its own periodic copy (boxcheck.py)."""
    structure = entry / name / 'structure.pdb'
    if name.startswith('ccd2md/') and structure.is_file():
        gap = boxcheck.image_gap(structure)
        if gap is not None and gap < boxcheck.MIN_GAP:
            raise RuntimeError(f'{name}: box too small, the protein is {gap:.1f} A from its periodic copy '
                               f'(at least {boxcheck.MIN_GAP:.0f}); rebuild it')


def validate(base, key, review, run, today):
    entry = base / 'pdb' / key
    root = json.loads((entry / 'metadata.json').read_text())
    marked = []
    for name, ref in root['datasets'].items():
        meta_path = entry / ref['metadata']
        meta = json.loads(meta_path.read_text())
        if meta['status'] != 'staged':
            continue
        check_pose(name, meta, review)
        check_box(name, entry)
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
    for step in (data, metas, [entry / 'metadata.json']):     # each step complete and verified before the next
        for action in put_all(s3, [(f'pdb/{key}/{p.relative_to(entry).as_posix()}', p) for p in step]):
            counts[action] += 1
    return f"{counts['uploaded']} uploaded, {counts['already present']} already present, all verified"


def listed(prefix):
    """The keys under PREFIX in the bucket's public listing (the bucket is publicly listable over HTTPS)."""
    url = f'https://{BUCKET}.s3.eu-north-1.amazonaws.com/?list-type=2&max-keys=5&prefix={urllib.parse.quote(prefix)}'
    with urllib.request.urlopen(url, timeout=60) as r:
        return re.findall(r'<Key>([^<]+)</Key>', r.read().decode())


def add(s3, base, key, name, review, run, today):
    """Add dataset NAME of this run to the published entry KEY (see the module docstring)."""
    entry = base / 'pdb' / key
    obj = s3.get_object(Bucket=BUCKET, Key=f'pdb/{key}/metadata.json')
    tag, root = obj['ETag'], json.loads(obj['Body'].read())
    published = root['datasets'][name]['status']
    # a validated dataset is replaced only after a reviewed deletion (memprotmd-delete.yml) removed its files,
    # its metadata.json included: the bucket's public listing must show nothing left under it
    retracted = published == 'validated' and not listed(f'pdb/{key}/{name}/')
    if published not in ('pending', 'failed') and not retracted:
        raise RuntimeError(f'{name} is {published} in S3; only a pending or failed dataset, or a validated one whose '
                           'files a reviewed deletion removed, is replaced')
    if root['input']['status'] == 'pending':
        raise RuntimeError('the published entry has no deposited CIF')
    meta_path = entry / name / 'metadata.json'
    meta = json.loads(meta_path.read_text())
    if meta['status'] != 'staged':
        raise RuntimeError(f'{name} is {meta["status"]} in this run, not staged')
    check_pose(name, meta, review)
    check_box(name, entry)
    share_forcefield(s3, base, key, (name,))
    meta = json.loads(meta_path.read_text())
    meta.update(status='validated', validation='passed',
                validation_record={'review': review, 'systems_run': run, 'date': today,
                                   'added_to_published_entry': True,
                                   **({'replaces_deleted_dataset': True} if retracted else {})})
    meta_path.write_text(json.dumps(meta, indent=2) + '\n')
    layout.check_dataset(entry, key, name, meta, True)
    counts = {'uploaded': 0, 'already present': 0, 'replaced': 0}
    for p in sorted(q for q in (entry / name).rglob('*') if q.is_file() and q != meta_path):
        counts[put(s3, f'pdb/{key}/{p.relative_to(entry).as_posix()}', p, replace=True)] += 1
    counts[put(s3, f'pdb/{key}/{name}/metadata.json', meta_path, replace=True)] += 1
    root['datasets'][name]['status'] = 'validated'
    merged = entry.parent / f'{key}.published' / 'metadata.json'     # named metadata.json: stored plain
    merged.parent.mkdir(exist_ok=True)
    merged.write_text(json.dumps(root, indent=2) + '\n')
    put(s3, f'pdb/{key}/metadata.json', merged, replace=True, if_match=tag)
    return (f"{name} added: {counts['uploaded']} uploaded, {counts['replaced']} replaced, "
            f"{counts['already present']} already present, entry metadata updated, all verified")


def main(systems, ids, review, run, results, add_dataset=None):
    base = Path(systems)
    want = sorted(set(re.split(r'[\s,]+', ids.strip().lower())) - {''})
    if not want or not all(re.fullmatch(r'[1-9][0-9a-z]{3}', i) for i in want):
        sys.exit('IDS must be PDB IDs')
    if not review.strip():
        sys.exit('a review statement is required')
    today = datetime.date.today().isoformat()
    s3 = boto3.client('s3', region_name='eu-north-1', config=Config(retries={'max_attempts': 8, 'mode': 'adaptive'},
                                                                       max_pool_connections=WORKERS))
    out = []
    for i in want:
        key = layout.canonical(i)
        try:
            if not (base / 'pdb' / key / 'metadata.json').is_file():
                raise RuntimeError('not assembled in this run')
            if add_dataset:
                out.append((i, add_dataset, add(s3, base, key, add_dataset, review.strip(), run, today)))
                continue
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
    args = sys.argv[1:]
    extra = None
    if len(args) == 7 and args[5] == '--add':
        extra = args.pop(6)
        args.pop(5)
        if extra not in ('ccd2md/physiological', 'ccd2md/dppc'):
            sys.exit('--add takes ccd2md/physiological or ccd2md/dppc')
    if len(args) != 5:
        sys.exit(__doc__)
    main(*args, add_dataset=extra)
