#!/usr/bin/env python3
"""Is the protein placed sensibly in the membrane of a CCD2MD build? Checks the MemPrO pose the build used.

CCD2MD runs MemPrO's search again in every build, and the search does not always end in the same pose: 22MC
(PSI-LHCI) was upright in the weekly check (energy -90) and 36 deg over and 18 A out of the membrane in its build
(energy +395). Two tests, on MemPrO's oriented_rank_1.pdb (coarse-grained, membrane centred at z = 0) and
info_rank_1.txt:

  reference  with the pose the weekly check accepted (--reference): the build's pose is off if it has moved (membrane
             normal turned over MAX_ANGLE, or the membrane shifted over MAX_SHIFT along it) and its energy is higher
             than the reference's by over MIN_EXCESS per membrane residue; or if the energy alone is higher by over
             MAX_EXCESS. A pose that moved to an energy as good is accepted. Turning the protein over (sidedness)
             does not count as moving: sidecheck.py looks after that.
  tilt       with or without a reference: with at least MIN_HELICES hydrophobic helices, their common axis should be
             within MAX_TILT of the membrane normal.

Calibration (23 December 2026). Against the weekly check's poses, 6 of the 41 builds published that day are off: 22MC,
9UQ9 and 9URA (tilted 36, 37 and 28 deg), 9URB and 9UQ6 (shifted 7-8 A at a higher energy) and 10KJ (energy only).
The tilt test alone, on a random 335 published entries with 8 helices or more: 6 over 25 deg, 4 of them lying flat
(3RKO, 9ASC, 9TAK, 8DBQ, over 80 deg), then 9URA and 3NMO (26 deg); all but 26 are within 15 deg. Proteins with few
helices can be tilted for good reason (UGCG, 3 helices at 30-50 deg in every run), so the tilt test leaves them out.

Usage: posecheck.py ORIENTED.pdb INFO.txt OUT.json [--reference ORIENTED.pdb[.gz] INFO.txt]
       posecheck.py --better A.json B.json    prints A or B: the one to keep (one that is ok, else the lower energy)
Exit status 0 whatever the verdict; read "ok" in OUT.json.
"""
import argparse
import gzip
import json
import re
import sys

import numpy as np

MAX_ANGLE = 15.0      # deg
MAX_SHIFT = 7.0       # A
MIN_EXCESS = 0.03     # MemPrO energy per membrane residue
MAX_EXCESS = 0.3
MIN_HELICES = 8
MAX_TILT = 25.0       # deg
CORE = 14.0           # A from the membrane centre: the residues whose heights give the shift
WINDOW = 18           # residues of a membrane-spanning helix
KD = dict(ILE=4.5, VAL=4.2, LEU=3.8, PHE=2.8, CYS=2.5, MET=1.9, ALA=1.8, GLY=-0.4, THR=-0.7, SER=-0.8, TRP=-0.9,
          TYR=-1.3, PRO=-1.6)


def read_beads(path):
    """Backbone beads and residue names, in file order."""
    xyz, names = [], []
    with (gzip.open if path.endswith('.gz') else open)(path, 'rt') as handle:
        for line in handle:
            if line.startswith(('ATOM', 'HETATM')) and line[12:16].strip() == 'BB' and line[17:20] != 'DUM':
                xyz.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
                names.append(line[17:20])
    if not xyz:
        raise ValueError(f'{path}: no backbone beads')
    return np.array(xyz), names


def read_info(path):
    """MemPrO's energy and its number of membrane residues."""
    text = open(path).read()
    m = re.search(r'Transmembrane residues \(T\):\n(\S*)\n(\S*)', text)
    return float(re.search(r'Potential Energy \(rel\): (\S+)', text).group(1)), (m.group(2).count('T') if m else 0)


def helix_axes(xyz, names):
    """Unit axis of the most hydrophobic WINDOW residues of every hydrophobic helix that long."""
    n = len(xyz)
    step = np.linalg.norm(np.diff(xyz, axis=0), axis=1)
    turn3, turn4 = (np.linalg.norm(xyz[k:] - xyz[:-k], axis=1) for k in (3, 4))
    kd = np.array([KD.get(r, -3.5) for r in names])
    helical = np.zeros(n, bool)
    for i in range(n - 4):
        if 3.8 < turn3[i] < 6.3 and 4.8 < turn4[i] < 7.4 and (step[i:i + 4] < 4.6).all():
            helical[i:i + 5] = True
    axes, i = [], 0
    while i < n:
        j = i
        if helical[i]:
            while j + 1 < n and helical[j + 1] and step[j] < 4.6:
                j += 1
            if j - i + 1 >= WINDOW:
                mean = [kd[k:k + WINDOW].mean() for k in range(i, j - WINDOW + 2)]
                k = i + int(np.argmax(mean))
                if max(mean) >= 1:
                    v = xyz[k + WINDOW - 4:k + WINDOW].mean(0) - xyz[k:k + 4].mean(0)
                    axes.append(v / np.linalg.norm(v))
        i = j + 1
    return np.array(axes).reshape(-1, 3)


def tilt(axes):
    """Angle (deg) between the helices' common axis, whichever way each runs, and z."""
    vectors = np.linalg.eigh(axes.T @ axes)[1]
    return float(np.degrees(np.arccos(min(1.0, abs(vectors[2, 2])))))


def moved(ref, xyz):
    """How far the membrane moved relative to the protein from pose REF to pose XYZ: the angle between the normals
    (0-90 deg, either way up) and the shift along the normal (A), over the residues in the reference's membrane."""
    p, q = ref - ref.mean(0), xyz - xyz.mean(0)
    u, _, vt = np.linalg.svd(p.T @ q)
    r = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt        # p @ r ~ q
    cos = float((np.array([0, 0, 1.0]) @ r)[2])
    core = np.abs(ref[:, 2]) < CORE
    if not core.any():
        core = np.ones(len(ref), bool)
    way = 1 if cos >= 0 else -1
    shift = float(np.mean(xyz[core, 2] - way * ref[core, 2]))
    return float(np.degrees(np.arccos(min(1.0, abs(cos))))), shift


def check(oriented, info, reference=None):
    xyz, names = read_beads(oriented)
    energy, residues = read_info(info)
    axes = helix_axes(xyz, names)
    record = {'ok': True, 'reasons': [], 'energy': energy, 'membrane_residues': residues, 'helices': len(axes),
              'helix_tilt_deg': round(tilt(axes), 1) if len(axes) else None, 'reference': None}
    if len(axes) >= MIN_HELICES and record['helix_tilt_deg'] > MAX_TILT:
        record['reasons'].append(f"{len(axes)} helices tilted {record['helix_tilt_deg']} deg (over {MAX_TILT:g})")
    if reference:
        ref, ref_names = read_beads(reference[0])
        ref_energy, ref_residues = read_info(reference[1])
        if ref_names != names:
            record['reference'] = {'note': 'not the same residues as the build: not compared'}
        else:
            angle, shift = moved(ref, xyz)
            excess = (energy - ref_energy) / max(ref_residues, 1)
            record['reference'] = {'energy': ref_energy, 'membrane_residues': ref_residues,
                                   'angle_deg': round(angle, 1), 'shift_A': round(shift, 1),
                                   'energy_excess_per_residue': round(excess, 3)}
            if excess > MIN_EXCESS and (angle > MAX_ANGLE or abs(shift) > MAX_SHIFT):
                record['reasons'].append(f'moved {angle:.0f} deg and {abs(shift):.0f} A from the checked pose, at a '
                                         f'higher energy ({energy:g} against {ref_energy:g})')
            elif excess > MAX_EXCESS:
                record['reasons'].append(f'energy {energy:g}, against {ref_energy:g} for the checked pose')
    record['ok'] = not record['reasons']
    record['rule'] = {'max_angle_deg': MAX_ANGLE, 'max_shift_A': MAX_SHIFT, 'min_excess': MIN_EXCESS,
                      'max_excess': MAX_EXCESS, 'min_helices': MIN_HELICES, 'max_tilt_deg': MAX_TILT}
    return record


def main():
    if sys.argv[1:2] == ['--better'] and len(sys.argv) == 4:
        a, b = (json.load(open(f)) for f in sys.argv[2:])
        print('A' if (not a['ok'], a['energy']) <= (not b['ok'], b['energy']) else 'B')
        return
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('oriented')
    ap.add_argument('info')
    ap.add_argument('out')
    ap.add_argument('--reference', nargs=2, metavar=('ORIENTED', 'INFO'))
    a = ap.parse_args()
    record = check(a.oriented, a.info, a.reference)
    with open(a.out, 'w') as handle:
        json.dump(record, handle, indent=1)
    print(json.dumps(record))


if __name__ == '__main__':
    main()
