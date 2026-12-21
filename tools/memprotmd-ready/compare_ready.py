#!/usr/bin/env python3
"""Compare a ready.pdb made by from_cif.py with MemProtMD's (Oxford's) for the same entry.

Reports residue and atom counts, whether the residue sequences agree (histidine names unified), the chain breaks
(C-N over 3.5 A) of each, and the Calpha and heavy-atom RMSD after superposition where the residues pair up.

Usage: compare_ready.py OURS.pdb OXFORD.pdb  (prints one JSON line)
"""
import json
import sys

import numpy as np

HIS = {'HIS', 'HSD', 'HSE', 'HSP', 'HID', 'HIE', 'HIP', 'HISD', 'HISE', 'HISH', 'HISA', 'HISB'}
NAME = {'LYSH': 'LYS', 'LYN': 'LYS', 'ASPH': 'ASP', 'ASH': 'ASP', 'GLUH': 'GLU', 'GLH': 'GLU', 'CYS2': 'CYS',
        'CYX': 'CYS', 'ARGN': 'ARG'}


def read(path):
    res, order = {}, []
    for l in open(path):
        if not l.startswith(('ATOM', 'HETATM')):
            continue
        key = (l[21], l[22:27])
        if key not in res:
            rn = l[17:21].strip()
            rn = 'HIS' if rn in HIS else NAME.get(rn, rn)
            res[key] = {'name': rn, 'atoms': {}}
            order.append(key)
        res[key]['atoms'][l[12:16].strip()] = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return [res[k] for k in order]


def breaks(rs):
    n = 0
    for a, b in zip(rs, rs[1:]):
        if 'C' in a['atoms'] and 'N' in b['atoms'] and np.linalg.norm(a['atoms']['C'] - b['atoms']['N']) > 3.5:
            n += 1
    return n


def rmsd(p, q):
    p, q = p - p.mean(0), q - q.mean(0)
    u, _, vt = np.linalg.svd(p.T @ q)
    d = np.sign(np.linalg.det(u @ vt))
    r = u @ np.diag([1, 1, d]) @ vt
    return float(np.sqrt(((p @ r - q) ** 2).sum(1).mean()))


def main(ours, oxford):
    a, b = read(ours), read(oxford)
    heavy = lambda rs: sum(1 for r in rs for n in r['atoms'] if not n.startswith('H') and not n[0].isdigit())
    out = {'residues': [len(a), len(b)], 'heavy_atoms': [heavy(a), heavy(b)],
           'atoms': [sum(len(r['atoms']) for r in a), sum(len(r['atoms']) for r in b)],
           'breaks': [breaks(a), breaks(b)], 'sequence_identical': [r['name'] for r in a] == [r['name'] for r in b]}
    if len(a) == len(b):
        ca = [(r['atoms']['CA'], s['atoms']['CA']) for r, s in zip(a, b) if 'CA' in r['atoms'] and 'CA' in s['atoms']]
        out['ca_rmsd'] = round(rmsd(np.array([x for x, _ in ca]), np.array([y for _, y in ca])), 3)
        hv = [(r['atoms'][n], s['atoms'][n]) for r, s in zip(a, b) if r['name'] == s['name']
              for n in r['atoms'] if not n.startswith('H') and n in s['atoms']]
        out['heavy_rmsd'] = round(rmsd(np.array([x for x, _ in hv]), np.array([y for _, y in hv])), 3)
        out['heavy_paired'] = len(hv)
        diff = [i for i, (r, s) in enumerate(zip(a, b)) if r['name'] != s['name']]
        out['name_differences'] = [(i, a[i]['name'], b[i]['name']) for i in diff[:10]]
    print(json.dumps(out))


if __name__ == '__main__':
    main(*sys.argv[1:3])
