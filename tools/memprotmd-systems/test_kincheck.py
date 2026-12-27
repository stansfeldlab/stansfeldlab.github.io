#!/usr/bin/env python3
"""kincheck.py on made-up trimers: which way up is found from single chains, whatever order the chains are in."""
import os
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import kincheck  # noqa: E402

NAMES = [k for k, v in kincheck.sidecheck.AA.items() if k in
         'ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split()]


def write(xyz, names):
    f = tempfile.NamedTemporaryFile('w', suffix='.pdb', delete=False)
    for i, (p, n) in enumerate(zip(xyz, names)):
        f.write('ATOM  %5d  CA  %s A%4d    %8.3f%8.3f%8.3f\n' % (i % 99999 + 1, n, i % 9999 + 1, *p))
    f.close()
    return f.name


rng = np.random.default_rng(1)
steps = rng.normal(size=(120, 3))
chain = np.cumsum(3.8 * steps / np.linalg.norm(steps, axis=1)[:, None], axis=0)
chain += np.array([40, 0, 0]) - chain.mean(0)
names = [NAMES[k] for k in rng.integers(0, 20, 120)] * 3


def trimer(order):
    out = []
    for k in order:
        a = 2 * np.pi * k / 3
        out.append(chain @ np.array([[np.cos(a), np.sin(a), 0], [-np.sin(a), np.cos(a), 0], [0, 0, 1]]))
    return np.concatenate(out)


one = write(trimer([0, 1, 2]), names)
other_order = write(trimer([0, 2, 1]), names)
turned = write(trimer([0, 2, 1]) * np.array([-1, 1, -1]), names)
assert kincheck.chain_normal(one, one)[0] > 0.99
assert kincheck.chain_normal(one, other_order)[0] > 0.99
assert kincheck.chain_normal(one, turned)[0] < -0.99
assert kincheck.decide([], []) is None and kincheck.decide(['a'], []) and not kincheck.decide(['a'], ['b'])
lps = 'ATOM      1  PO1 KLA A   1       0.000   0.000  %6.3f\nATOM      2  P   POPEA   2       0.000   0.000  10.000\n'
assert kincheck.lps_side(lps % 50) == 1 and kincheck.lps_side(lps % -50) == -1 and kincheck.lps_side('') is None
print('ok')
