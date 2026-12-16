#!/usr/bin/env python3
"""Fetch published MemProtMD ready.pdb files and audit them, writing nothing outside OUT_DIR.

The entries are those of MemProtMD's index (memprotmd/data/index.json, list 'pdb'). Each is stored under its
short ID when listed in the index's shortFiles, otherwise under its full ID (pdb_000010ac), as the website does.
For each entry: download https://memprotmd.bioch.ox.ac.uk/.../<storage>_default_dppc/files/structures/ready.pdb,
record its size and SHA-256, and run tools/ccd2md-test/prepare_ready.py on it (non-protein residues removed,
modified residues kept, terminal oxygens, backbone gaps). The file itself is kept unchanged as OUT_DIR/<id>.pdb.

Usage: sweep.py INDEX.json SHARD NSHARDS OUT_DIR MANIFEST.tsv
"""
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request

URL = 'https://memprotmd.bioch.ox.ac.uk/data/memprotmd/simulations/{}_default_dppc/files/structures/ready.pdb'
PREPARE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'ccd2md-test', 'prepare_ready.py')
COLUMNS = ['id', 'storage', 'status', 'bytes', 'sha256', 'residues', 'chains', 'non_protein_removed', 'nonstandard_protein_kept',
           'hetatm_records', 'gaps', 'terminal_o_fixed', 'note']


def fetch(pid):
    for attempt in range(4):
        try:
            with urllib.request.urlopen(URL.format(pid), timeout=120) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            err = e
        except Exception as e:  # network
            err = e
        time.sleep(5 * (attempt + 1))
    raise RuntimeError(f'download failed: {err}')


def entries(index_path):
    """(4-character ID, storage name) for every entry of the MemProtMD index."""
    index = json.load(open(index_path))
    short = set(index.get('shortFiles', '').split())
    out = []
    for row in index['pdb']:
        full = row[0]
        if not re.fullmatch(r'pdb_0000[1-9][0-9a-z]{3}', full):
            raise ValueError(f'unexpected entry ID {full}')
        out.append((full[-4:], full[-4:] if full[-4:] in short else full))
    return sorted(set(out))


def main(index_path, shard, nshards, out_dir, manifest):
    shard, nshards = int(shard), int(nshards)
    ids = entries(index_path)[shard::nshards]
    os.makedirs(out_dir, exist_ok=True)
    with open(manifest, 'w') as out, tempfile.TemporaryDirectory() as tmp:
        out.write('\t'.join(COLUMNS) + '\n')
        for pid, storage in ids:
            row = dict.fromkeys(COLUMNS, '')
            row.update(id=pid, storage=storage)
            try:
                raw = fetch(storage)
            except RuntimeError as e:
                row.update(status='error', note=str(e)[:200])
                raw = None
            if raw is None and not row['status']:
                row['status'] = 'missing'
            if raw is not None:
                row.update(bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())
                path = os.path.join(out_dir, pid + '.pdb')
                with open(path, 'wb') as f:
                    f.write(raw)
                rep = os.path.join(tmp, 'r.json')
                p = subprocess.run([sys.executable, '-I', PREPARE, path, os.path.join(tmp, 'p.pdb'), rep],
                                   capture_output=True, text=True)
                if p.returncode:
                    row.update(status='unusable', note=(p.stderr or p.stdout).strip().splitlines()[-1][:200])
                else:
                    r = json.load(open(rep))
                    row.update(status='ok', residues=r['residues'],
                               chains=''.join(c if c.strip() else '_' for c in r['chain_ids']),
                               non_protein_removed=json.dumps(r['non_protein_removed'], separators=(',', ':')),
                               nonstandard_protein_kept=json.dumps(r['nonstandard_protein_kept'], separators=(',', ':')),
                               hetatm_records=r['hetatm_records'], gaps=len(r['gaps']),
                               terminal_o_fixed=len(r['terminal_o_renamed']) + len(r['terminal_o_dropped']))
            out.write('\t'.join(str(row[c]) for c in COLUMNS) + '\n')
            out.flush()
            time.sleep(0.2)   # be gentle with the MemProtMD server


if __name__ == '__main__':
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    main(*sys.argv[1:])
