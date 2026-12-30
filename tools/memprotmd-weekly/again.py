#!/usr/bin/env python3
"""The candidate list for a rebuild (memprotmd-weekly.yml 'again'): entries named by hand, in place of the membrane screen's.

They go to MemPrO as new entries do, so a published entry is rebuilt from a pose with the right way up by UniProt, a curved
membrane where it needs one, and the insertion check. ID:1 is a beta-barrel. The number of residues, which gives a large
entry a job of its own, is that of the deposited assembly (RCSB's data API), or LARGE where it cannot be had.

Usage: again.py OUTDIR ID[:1] ...
"""
import csv
import json
import os
import re
import sys
import urllib.request

API = 'https://data.rcsb.org/rest/v1/core/%s/%s'
LARGE = 99999
FIELDS = ['pdb', 'call', 'barrel', 'helical_spans', 'beta_spans', 'residues', 'oxford_queue', 'title', 'fragment']


def get(kind, name):
    with urllib.request.urlopen(API % (kind, name), timeout=60) as f:
        return json.load(f)


def row(item, fetch=get):
    m = re.fullmatch(r'([1-9][0-9a-zA-Z]{3})(?::([01]))?', item)
    if not m:
        raise SystemExit(f'not a PDB ID, or ID:1 for a beta-barrel: {item}')
    pdb = m[1].lower()
    try:
        title = fetch('entry', pdb)['struct']['title']
    except Exception:
        title = ''
    try:
        residues = int(fetch('assembly', pdb + '/1')['rcsb_assembly_info']['modeled_polymer_monomer_count'])
    except Exception:
        residues = LARGE
    return dict(pdb=pdb, call='integral candidate', barrel=int(m[2] or 0), helical_spans='', beta_spans='', residues=residues,
                oxford_queue='', title=' '.join(title.split()), fragment=0)


def main(outdir, items):
    os.makedirs(os.path.join(outdir, 'screen'), exist_ok=True)
    rows = list({r['pdb']: r for r in map(row, items)}.values())
    for name, data, fields in (('candidates.tsv', rows, FIELDS), ('incomplete.tsv', [], ['pdb', 'call', 'error'])):
        with open(os.path.join(outdir, name), 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=fields, delimiter='\t')
            w.writeheader()
            w.writerows(data)
    print(f'{len(rows)} to rebuild')


if __name__ == '__main__':
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2:])
