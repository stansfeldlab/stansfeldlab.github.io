#!/usr/bin/env python3
"""Is a protein inserted into the membrane? A decision from MemPrO's result, as CCD2MD runs MemPrO in a build.

Reads MemPrO's info_rank_1.txt and oriented_rank_1.pdb (coarse-grained, membrane centred at z = 0, DUM beads at the
membrane surfaces) and makes one of three calls:

  continue  at least MIN_TM membrane residues, potential energy per membrane residue below CONTINUE_RATIO, and the
            backbone crosses the membrane at least MIN_CROSSINGS times;
  stop      fewer than MIN_TM membrane residues, or energy per membrane residue above STOP_RATIO, or above
            WEAK_RATIO with fewer than MIN_CROSSINGS crossings;
  hold      anything else: for the maintainer to review.

A crossing is a continuous stretch of backbone beads (no gap over 5 A between neighbours) that goes from below -c
to above +c, or back, with at most 60 beads in between, where c = 0.8 x the membrane half-thickness (the largest
|z| of the DUM beads). In a curved membrane (MemPrO -c) every z is the height above its midplane (curved.py).

Calibration (run 50921268147, 2026-12-22; MemPrO 0.9.7 on ready.pdb made from the CIF, as CCD2MD runs it). Beta
barrels used -mt 24, the rest MemPrO's default of 28 A:
  published helical membrane proteins   58 continue, 1 hold, 1 stop          (60)
  published beta-barrels                314 continue, 2 hold                 (316)
  soluble proteins (DeepTMHMM globular) 274 stop, 6 hold, none continue      (280)
  screen 'needs review'                 1 continue, 13 hold, 131 stop        (145)
  published, non-barrel, from their published MemPrO results: 596 continue, 20 hold, 3 stop (619)
At 28 A, 11 of the beta-barrels (the porins 1PRN, 2POR, 3POR, 6PRN, 1BH3 among them) lay flat with no crossing;
at 24 A all 316 cross. So barrels are run with -mt 24.

Usage: insertion.py INFO.txt ORIENTED.pdb[.gz] OUT.json [--setting TEXT]
"""
import argparse
import gzip
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curved  # noqa: E402

MIN_TM = 40
CONTINUE_RATIO = 0.3
WEAK_RATIO = 0.5
STOP_RATIO = 0.8
MIN_CROSSINGS = 2
CROSS_FRACTION = 0.8
MAX_INSIDE = 60
BREAK = 5.0     # A between neighbouring backbone beads


def read_info(path):
    text = open(path).read()
    pe = float(re.search(r'Potential Energy \(rel\): (\S+)', text).group(1))
    m = re.search(r'Transmembrane residues \(T\):\n(\S*)\n(\S*)', text)
    tn = m.group(2) if m else ''
    thick = re.search(r'\(Inner\) Membrane Thickness: ([0-9.]+)', text)
    spans = [len(s) for s in re.findall('T+', tn)]
    return dict(potential_energy=pe, residues=len(tn), membrane_residues=tn.count('T'),
                longest_membrane_stretch=max(spans or [0]),
                membrane_thickness_A=float(thick.group(1)) if thick else None)


def read_beads(path, curvature=(0.0, 0.0)):
    op = gzip.open if path.endswith('.gz') else open
    bb, dum = [], []
    with op(path, 'rt') as handle:
        for line in handle:
            if not line.startswith(('ATOM', 'HETATM')):
                continue
            try:
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            except ValueError:
                continue
            if line[17:20] == 'DUM':
                dum.append(xyz)
            elif line[12:16].strip() == 'BB':
                bb.append(xyz)
    if not dum:
        raise ValueError(f'{path}: no membrane (DUM) beads')
    return np.array(bb).reshape(-1, 3), float(np.abs(curved.height(dum, curvature)).max())


def crossings(bb, half, fraction=CROSS_FRACTION, max_inside=MAX_INSIDE, curvature=(0.0, 0.0)):
    if len(bb) < 2:
        return 0
    c = fraction * half
    breaks = np.linalg.norm(np.diff(bb, axis=0), axis=1) > BREAK
    n, side, inside = 0, None, 0
    for i, z in enumerate(curved.height(bb, curvature)):
        if i and breaks[i - 1]:
            side, inside = None, 0
        s = 'low' if z < -c else 'high' if z > c else None
        if s is None:
            inside += 1
            continue
        if side and s != side and inside <= max_inside:
            n += 1
        side, inside = s, 0
    return n


def decide(info, n_cross):
    tm = info['membrane_residues']
    if tm < MIN_TM:
        return 'stop', f'{tm} membrane residues (< {MIN_TM})'
    ratio = info['potential_energy'] / tm
    if ratio > STOP_RATIO:
        return 'stop', f'energy per membrane residue {ratio:.2f} (> {STOP_RATIO})'
    if ratio > WEAK_RATIO and n_cross < MIN_CROSSINGS:
        return 'stop', f'energy per membrane residue {ratio:.2f} (> {WEAK_RATIO}) and {n_cross} crossings'
    if ratio < CONTINUE_RATIO and n_cross >= MIN_CROSSINGS:
        return 'continue', f'{tm} membrane residues, energy per residue {ratio:.2f}, {n_cross} crossings'
    return 'hold', f'{tm} membrane residues, energy per residue {ratio:.2f}, {n_cross} crossings'


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('info')
    ap.add_argument('oriented')
    ap.add_argument('out')
    ap.add_argument('--setting', default='')
    ap.add_argument('--flat', help="insertion.json of the pose in a flat membrane: its call is kept if it was 'hold'")
    a = ap.parse_args()
    info = read_info(a.info)
    curvature = curved.curvature(a.info)
    bb, half = read_beads(a.oriented, curvature)
    n = crossings(bb, half, curvature=curvature)
    call, reason = decide(info, n)
    if a.flat:
        flat = json.load(open(a.flat))
        if any(curvature):
            reason += f", in a curved membrane (flat: {flat['reason']})"
            if call == 'continue' and flat['call'] != 'continue':
                call = 'hold'                # a curved membrane does not make a doubtful protein a membrane protein
    tm = info['membrane_residues']
    record = dict(call=call, reason=reason, setting=a.setting, **info,
                  energy_per_membrane_residue=round(info['potential_energy'] / tm, 3) if tm else None,
                  crossings=n, half_thickness_A=round(half, 2), curvature=list(curvature),
                  rule=dict(min_membrane_residues=MIN_TM, continue_ratio=CONTINUE_RATIO, weak_ratio=WEAK_RATIO,
                            stop_ratio=STOP_RATIO, min_crossings=MIN_CROSSINGS, crossing_fraction=CROSS_FRACTION))
    json.dump(record, open(a.out, 'w'), indent=1)
    print(call, reason)


if __name__ == '__main__':
    main()
