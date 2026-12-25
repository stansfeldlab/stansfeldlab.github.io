#!/usr/bin/env python3
"""How far a system's protein is from its own periodic copies in the membrane plane.

CCD2MD sizes the box as the protein plus 20 A on each side, so copies should be about 40 A apart (median of 177 builds:
37 A between heavy atoms). Until CCD2AT PR 38 the box was sized before MemPrOD's deformations turned the protein, and
long proteins ended up as near as 9 A (34OC). publish.py refuses a system under MIN_GAP: the protein would feel its
copy, or have only a lipid or two between them.

Usage: boxcheck.py STRUCTURE.pdb[.gz] ...
"""
import collections
import gzip
import math
import sys

MIN_GAP = 30.0
AMINO = set('ALA ARG ASN ASP CYS CYX GLN GLU GLY HIS HSD HSE HSP HID HIE HIP ILE LEU LYS MET PHE PRO SER THR TRP TYR '
            'VAL MSE SEP TPO PTR'.split())


def read(path):
    """(box a, b, whether it is rectangular, protein heavy atoms)"""
    with open(path, 'rb') as f:
        zipped = f.read(2) == b'\x1f\x8b'
    box, right, atoms = None, False, []
    with (gzip.open(path, 'rt') if zipped else open(path)) as f:
        for l in f:
            if l.startswith('CRYST1'):
                box = float(l[6:15]), float(l[15:24])
                right = all(abs(float(l[i:i + 7]) - 90) < 0.01 for i in (33, 40, 47))
            elif l.startswith('ATOM') and l[17:20] in AMINO and l[12:16].strip().lstrip('0123456789')[:1] != 'H':
                atoms.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    return box, right, atoms


def nearest(a, b, limit):
    """the smallest distance between two sets of points, up to limit"""
    grid = collections.defaultdict(list)
    for p in b:
        grid[tuple(int(c // limit) for c in p)].append(p)
    best = limit
    for p in a:
        i, j, k = (int(c // limit) for c in p)
        for cell in ((i + x, j + y, k + z) for x in (-1, 0, 1) for y in (-1, 0, 1) for z in (-1, 0, 1)):
            for q in grid.get(cell, ()):
                d = math.dist(p, q)
                if d < best:
                    best = d
    return best


def image_gap(path, limit=MIN_GAP):
    """Distance (A) between the protein and its nearest copy in the membrane plane, at most limit; None if the file has
    no rectangular box or no protein."""
    box, right, atoms = read(path)
    if not box or not right or not atoms:
        return None
    best = limit
    for sx, sy in ((1, 0), (0, 1), (1, 1), (1, -1)):
        copy = [(x + sx * box[0], y + sy * box[1], z) for x, y, z in atoms]
        near_a, near_b = atoms, copy
        for d in (0, 1):            # only atoms near enough to the other copy's extent can count
            lo, hi = min(p[d] for p in copy) - best, max(p[d] for p in copy) + best
            near_a = [p for p in near_a if lo <= p[d] <= hi]
            lo, hi = min(p[d] for p in atoms) - best, max(p[d] for p in atoms) + best
            near_b = [p for p in near_b if lo <= p[d] <= hi]
        if near_a and near_b:
            best = nearest(near_a, near_b, best)
    return best


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    for p in sys.argv[1:]:
        gap = image_gap(p, 45.0)
        print(p, 'unknown' if gap is None else '%.1f' % gap, 'ok' if gap is None or gap >= MIN_GAP else 'too close')
