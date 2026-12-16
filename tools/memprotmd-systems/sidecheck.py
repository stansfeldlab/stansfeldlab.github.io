#!/usr/bin/env python3
"""Is a built system the right way up for its membrane? For asymmetric membranes (the outer membrane: Kdo2-lipid A
in the upper leaflet), the protein's cytoplasmic side (periplasmic, for the outer membrane) must be at -z, the lower
leaflet, as MemPrO's convention has it.

The evidence is the entry's orientation decision for its MemProtMD snapshot (tools/memprotmd-orientation/orient.py):
'flip' true means the snapshot has that side at +z. The built protein's CA atoms are superposed on the snapshot's
(residues matched by sequence); the built system is right when the snapshot's +z maps onto the built +z for an
entry kept as it is, and onto the built -z for an entry the evidence turns over.

Usage: sidecheck.py BUILT.pdb SNAPSHOT.pdb FLIP OUT.json     (FLIP: true or false)
Writes {ok, normal_z, matched, snapshot_flip}; exits 0 when the check ran (ok true or false), 2 when it could not.
"""
import difflib
import json
import sys

import numpy as np

AA = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H',
      'HSD': 'H', 'HSE': 'H', 'HSP': 'H', 'HID': 'H', 'HIE': 'H', 'HIP': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K',
      'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V', 'CYX': 'C'}


def ca(path):
    seq, xyz = [], []
    for l in open(path, errors='replace'):
        if l.startswith('ATOM') and l[12:16].strip() == 'CA' and l[17:20] in AA:
            try:
                xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
            except ValueError:
                continue
            seq.append(AA[l[17:20]])
    return ''.join(seq), np.array(xyz)


def normal_z(built, snapshot):
    """z component of the snapshot's +z after superposing the snapshot's CA on the built CA, and the pairs used."""
    sa, pa = ca(snapshot)
    sb, pb = ca(built)
    blocks = [m for m in difflib.SequenceMatcher(None, sa, sb, autojunk=False).get_matching_blocks() if m.size >= 5]
    ia = [m.a + k for m in blocks for k in range(m.size)]
    ib = [m.b + k for m in blocks for k in range(m.size)]
    if len(ia) < 20:
        return None, len(ia)
    p, q = pa[ia], pb[ib]
    pc, qc = p - p.mean(0), q - q.mean(0)
    u, _, vt = np.linalg.svd(pc.T @ qc)
    d = np.sign(np.linalg.det(u @ vt))
    r = u @ np.diag([1, 1, d]) @ vt          # snapshot @ r ~ built
    return float((np.array([0, 0, 1.0]) @ r)[2]), len(ia)


if __name__ == '__main__':
    if len(sys.argv) != 5 or sys.argv[3] not in ('true', 'false'):
        sys.exit(__doc__)
    flip = sys.argv[3] == 'true'
    nz, n = normal_z(sys.argv[1], sys.argv[2])
    out = {'snapshot_flip': flip, 'matched': n, 'normal_z': None if nz is None else round(nz, 3), 'ok': None}
    if nz is not None and abs(nz) > 0.5:
        out['ok'] = (nz < 0) == flip
    json.dump(out, open(sys.argv[4], 'w'), indent=1)
    print(json.dumps(out))
    sys.exit(0 if out['ok'] is not None else 2)
