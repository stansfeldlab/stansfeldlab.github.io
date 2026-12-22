#!/usr/bin/env python3
"""Does the built protein cross its membrane? Counts membrane crossings of the C-alpha trace in a CCD2MD system
(CG2AT's atomistic PDB), against the planes of the lipid phosphorus atoms, the membrane normal along z as CCD2MD
builds it.

The membrane centre and half-thickness h come from the phosphorus atoms, the two leaflets split at their median z.
A crossing, as in tools/memprotmd-weekly/insertion.py for MemPrO's beads but against the phosphate planes: the trace
goes from below -0.6h to above +0.6h (or back) with at most 60 residues between; the trace breaks where neighbouring C-alpha atoms are over 5 A
apart (a gap: missing residues are never bridged).

A beta-barrel lying flat in the membrane, as MemPrO's coarse search sometimes leaves one, has no crossings; any
barrel the right way through has about one per strand. Tested on published systems: flat 1PRN and 1H6S (DPPC) and
2POR (outer membrane) give 0, 1 and 0; 1QJ9 (DPPC) 8, 6IVK 10 in both membranes, 1PRN (outer membrane) 46.
A barrel left tilted across the membrane scores a few (5PRN in the outer membrane: 4, its C-alpha atoms spread over
69 A of the normal against 37 A when built upright). Over the 658 published barrel systems (DPPC and physiological),
crossings per strand fall in two groups: 13 systems at 0 to 0.2 (flat or tilted), all others at 0.6 or more (small
8-stranded barrels such as PagP, 1MM4, score 6: short strands, not all past the cut). ok: at least half as many
crossings as strands (the site's topology groups 'beta-N'), and at least MIN_CROSSINGS.

Usage: crosscheck.py SYSTEM.pdb OUT.json [STRANDS]
"""
import json
import math
import sys

import numpy as np

MIN_CROSSINGS = 4        # at least, for any barrel
PER_STRAND = 0.5         # and at least half its strands, when the strand count is known
FRACTION = 0.6   # of the phosphate half-thickness: about 12 A from the centre, the edge of the hydrophobic core
MAX_INSIDE = 60
BREAK = 5.0
AA = set('ALA ARG ASN ASP CYS GLN GLU GLY HIS HSD HSE HSP HIE HID HIP CYX ILE LEU LYS LYN MET PHE PRO SER THR TRP '
         'TYR VAL ASH GLH'.split())


def read(path):
    ca, p = [], []
    with open(path) as handle:
        for line in handle:
            if not line.startswith(('ATOM', 'HETATM')):
                continue
            name, res = line[12:16].strip(), line[17:21].strip()
            try:
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            except ValueError:
                continue
            if name == 'CA' and res in AA:
                ca.append(xyz)
            elif res not in AA and (line[76:78].strip() == 'P' or (not line[76:78].strip() and name[:1] == 'P' and len(name) <= 2)):
                p.append(xyz[2])
    return np.array(ca).reshape(-1, 3), np.array(p)


def crossings(ca, p):
    if len(p) < 20 or len(ca) < 2:
        raise ValueError(f'{len(p)} phosphorus atoms and {len(ca)} C-alpha atoms: not a membrane system')
    mid = np.median(p)
    up, lo = np.median(p[p > mid]), np.median(p[p <= mid])
    centre, half = (up + lo) / 2, (up - lo) / 2
    cut = FRACTION * half
    breaks = np.linalg.norm(np.diff(ca, axis=0), axis=1) > BREAK
    n, side, inside = 0, None, 0
    for i, z in enumerate(ca[:, 2] - centre):
        if i and breaks[i - 1]:
            side, inside = None, 0
        s = 'low' if z < -cut else 'high' if z > cut else None
        if s is None:
            inside += 1
            continue
        if side and s != side and inside <= MAX_INSIDE:
            n += 1
        side, inside = s, 0
    return n, float(2 * half)


def main():
    path, out = sys.argv[1:3]
    strands = int(sys.argv[3]) if len(sys.argv) > 3 and sys.argv[3] else None
    ca, p = read(path)
    n, thickness = crossings(ca, p)
    need = max(MIN_CROSSINGS, math.ceil(PER_STRAND * strands)) if strands else MIN_CROSSINGS
    record = {'ok': n >= need, 'crossings': n, 'phosphate_thickness_A': round(thickness, 1), 'strands': strands,
              'min_crossings': need, 'ca_atoms': len(ca), 'phosphorus_atoms': len(p)}
    with open(out, 'w') as f:
        json.dump(record, f, indent=1)
    print(json.dumps(record))


if __name__ == '__main__':
    main()
