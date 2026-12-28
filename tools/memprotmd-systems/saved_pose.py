#!/usr/bin/env python3
"""The orientation and membrane deformation published with an entry, as folders for ccd2md -mpin and -mdin, and
martinize2's output for -mzin where the entry has it (builds since 28 December 2026).

A physiological system added to a published entry (memprotmd-systems.yml, membranes 'physiological') starts from the
entry's own MemPrO pose and MemPrOD deformations, which its DPPC system was built in, instead of predicting both again:
the two membranes then hold the protein in the same pose, and only the membrane is built. ccd2md checks that the
protein is the same (residues, chain order, backbone within 2 A) and that the deformations are for that pose.

OUT/Rank_1/ gets oriented_rank_1.pdb, info_rank_1.txt and Deformations/ (Deformations.pdb, Membrane_Data/, Energy.txt,
HeadGroup_contacts.pdb where there are any), named as MemPrO and MemPrOD name them, and OUT/martinize/ the
coarse-grained protein, its topology and molecule files, if they were kept; every file is checked against the
size and SHA-256 its dataset records. The entry's mempro, memprod and ccd2md/dppc datasets must all be validated.

Usage: saved_pose.py ID OUT            download the pose
       saved_pose.py ID --status       only say whether the entry has one and which systems: prints JSON
       saved_pose.py ID --system FILE  download the entry's DPPC system (structure.pdb)
"""
import gzip
import hashlib
import json
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

BUCKET = 'https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/'
NEEDED = ('mempro', 'memprod', 'ccd2md/dppc')
NAMES = {('mempro', 'oriented.pdb'): 'oriented_rank_1.pdb', ('mempro', 'info_rank_1.txt'): 'info_rank_1.txt',
         ('memprod', 'deformed.pdb'): 'Deformations/Deformations.pdb',
         ('memprod', 'analysis/Energy.txt'): 'Deformations/Energy.txt',
         ('memprod', 'analysis/HeadGroup_contacts.pdb'): 'Deformations/HeadGroup_contacts.pdb'}


def fetch(url):
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                body = r.read()
                return gzip.decompress(body) if r.headers.get('Content-Encoding') == 'gzip' else body
        except urllib.error.HTTPError as e:
            if e.code in (403, 404) or attempt == 4:
                raise
        except OSError:
            if attempt == 4:
                raise
        time.sleep(5 * (attempt + 1))


def target(dataset, path):
    """Where a dataset's file goes under Rank_1, or None when ccd2md does not need it."""
    if dataset == 'mempro' and path.startswith('martinize/'):
        return '../' + path
    if dataset == 'memprod' and path.startswith('Membrane_Data/'):
        return 'Deformations/' + path
    return NAMES.get((dataset, path))


def status(ident, get=fetch):
    """{'ok', 'reason', 'physiological'}: whether the published entry has a pose to build from."""
    try:
        root = json.loads(get(f'{BUCKET}pdb_0000{ident}/metadata.json'))
    except urllib.error.HTTPError as e:
        if e.code in (403, 404):
            return {'ok': False, 'reason': 'not published', 'physiological': None}
        raise
    have = {name: d['status'] for name, d in root['datasets'].items()}
    missing = [n for n in NEEDED if have.get(n) != 'validated']
    return {'ok': not missing, 'reason': 'not validated: ' + ', '.join(missing) if missing else '',
            'physiological': have.get('ccd2md/physiological')}


def download(ident, dataset, wanted, get=fetch):
    """{path under Rank_1: bytes} of a dataset's files for which wanted(dataset, path) gives a name, all checked."""
    base = f'{BUCKET}pdb_0000{ident}/{dataset}/'
    meta = json.loads(get(base + 'metadata.json'))
    if meta['status'] != 'validated':
        raise SystemExit(f'{ident}: {dataset} is {meta["status"]}, not validated')
    out = {}
    for f in meta['files']:
        name = wanted(dataset, f['path'])
        if not name:
            continue
        body = get(base + urllib.parse.quote(f['path']))
        if len(body) != f['bytes'] or hashlib.sha256(body).hexdigest() != f['sha256']:
            raise SystemExit(f'{ident}: {dataset}/{f["path"]} is not the file its metadata records')
        out[name] = body
    return out


def pose(ident, out, get=fetch):
    files = {**download(ident, 'mempro', target, get), **download(ident, 'memprod', target, get)}
    for name in ('oriented_rank_1.pdb', 'info_rank_1.txt', 'Deformations/Deformations.pdb'):
        if name not in files:
            raise SystemExit(f'{ident}: the entry has no {name}')
    if not any(n.startswith('Deformations/Membrane_Data/') for n in files):
        raise SystemExit(f'{ident}: the entry has no Membrane_Data from MemPrOD')
    for name, body in files.items():
        path = os.path.normpath(os.path.join(out, 'Rank_1', name))
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, 'wb') as f:
            f.write(body)
    return sorted(files)


if __name__ == '__main__':
    args = sys.argv[1:]
    if len(args) == 2 and args[1] == '--status':
        print(json.dumps(status(args[0])))
    elif len(args) == 3 and args[1] == '--system':
        found = download(args[0], 'ccd2md/dppc', lambda d, p: p if p == 'structure.pdb' else None)
        with open(args[2], 'wb') as f:
            f.write(found['structure.pdb'])
    elif len(args) == 2 and not args[1].startswith('--'):
        print(f'{args[0]}: saved pose, {len(pose(*args))} files')
    else:
        sys.exit(__doc__)
