#!/usr/bin/env python3
"""Prepare a published MemProtMD ready.pdb for CCD2MD without changing CCD2MD.

MemProtMD names the two C-terminal oxygens O1/O2 (GROMOS). martinize2 0.15 rejects any
second terminal oxygen supplied in the input (O2 or OXT) because it rebuilds OXT itself,
so O1 is renamed O and O2 is dropped. CG2AT reads O1/O2 as O, so nothing downstream needs O2.

Also reports backbone gaps (C-N over 3.5 A). ready.pdb has blank chain IDs and continuous numbering,
so a gap is either residues missing from the experimental structure (7AKY: retinal lysine 204) or
the boundary between two deposited chains (1QD6: peptide chain A, then chain C). Either way it is
kept and must stay a chain break; map_author_numbering.py says which.
cg2at-lite up to 0.9.4 joins the coarse-grained chain across them and stops in its RMSD check;
verify_output.py decides whether the installed cg2at-lite has the fix (pstansfeld/cg2at-lite#41)
and checks the final structure is not bonded across a gap.

Usage: prepare_ready.py input.pdb output.pdb report.json
"""
import json
import math
import sys

AMINO = {'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'HSD', 'HSE', 'HSP',
         'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL'}
CG2AT_SPLIT = 3.5  # read_in.py: new atomistic chain above this C-N distance


def main(src, dst, report_path):
    lines = open(src).read().splitlines()
    atoms = [i for i, l in enumerate(lines) if l.startswith(('ATOM  ', 'HETATM'))]
    if not atoms:
        sys.exit(f'{src}: no ATOM records')

    def key(l):
        return (l[21], l[22:27])

    renamed, dropped, out = [], [], []
    for l in lines:
        if l.startswith('ATOM  ') and l[17:20] in AMINO:
            name = l[12:16].strip()
            if name in ('O1', 'OT1', 'OC1'):
                l = l[:12] + ' O  ' + l[16:]
                renamed.append(f'{l[17:20]}{l[22:27].strip()}')
            elif name in ('O2', 'OT2', 'OC2', 'OXT'):
                dropped.append(f'{l[17:20]}{l[22:27].strip()}')
                continue
        out.append(l)

    gaps, prev_c, prev_res = [], None, None
    for l in out:
        if not (l.startswith('ATOM  ') and l[17:20] in AMINO):
            continue
        name = l[12:16].strip()
        xyz = tuple(float(l[i:i + 8]) for i in (30, 38, 46))
        if name == 'N' and prev_c is not None and key(l) != prev_res:
            d = math.dist(prev_c, xyz)
            if d > CG2AT_SPLIT:
                gaps.append({'after': prev_res[1].strip(), 'before': l[22:27].strip(), 'chain': l[21].strip(),
                             'distance': round(d, 2), 'known_cg2at_mismatch': True})
        if name == 'C':
            prev_c, prev_res = xyz, key(l)

    open(dst, 'w').write('\n'.join(out) + '\n')
    residues = len({key(l) for l in out if l.startswith('ATOM  ') and l[17:20] in AMINO})
    report = {
        'residues': residues,
        'chain_ids': sorted({l[21] for l in out if l.startswith('ATOM  ')}),
        'hetatm_records': sum(1 for l in out if l.startswith('HETATM')),
        'terminal_o_renamed': renamed,
        'terminal_o_dropped': dropped,
        'gaps': gaps,
        'known_cg2at_mismatch': any(g['known_cg2at_mismatch'] for g in gaps),
    }
    json.dump(report, open(report_path, 'w'), indent=1)
    print(json.dumps(report))


if __name__ == '__main__':
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
