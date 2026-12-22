#!/usr/bin/env python3
"""Neutralise a CCD2MD system whose atomistic protein charge differs from the coarse-grained one.

Insane4MemPrO adds the ions that neutralise the coarse-grained system, using martinize2's protein charge. CG2AT then
makes an atomistic protein whose charge can differ: at chain breaks it charges both new termini where martinize2
often leaves them neutral, and a histidine can be protonated in the atomistic topology but not in the coarse-grained
one. Nothing neutralises the system again, so grompp stops on "net charge with Ewald electrostatics" for the
production .mdp files.

This step sums the charges of the system as topol.top defines it (following its #include and #ifdef/#define the way
grompp does). If the net charge is a nonzero whole number of at most MAX in size, it replaces that many bulk water
molecules with counter-ions (Cl- for a positive system, Na+ for a negative one): the waters furthest from the
membrane centre along z (periodic), at least 8 A from any other ion and from each other. The new ions are written
directly after the water, in the structure and in [ molecules ], as genion does. A larger or fractional charge is
left alone and reported, so a real fault (6OQT, 6WNR: about -210, an ion-count problem) still fails visibly.

The original files are kept as topol.top.pre-neutralise and ID.pdb.pre-neutralise.

Usage: neutralise.py DIR ID RECORD.json      (DIR holds topol.top and ID.pdb, as CCD2MD leaves them)
"""
import json
import os
import re
import shutil
import sys

import numpy as np

MAX = 5
WATER = {'SOL', 'TIP3', 'TIP3P', 'WAT', 'HOH', 'TIP3P_CHARMM'}
CATION, ANION = ('NA', 'SOD'), ('CL', 'CLA')
SPACING = 8.0       # A


def read_topology(top):
    """({MOLNAME: (charge, natoms, [(atom name, residue name)])}, [[name, count, line index]], top lines)."""
    defines, mols = set(), {}
    state = {'name': None, 'section': None}

    def parse(path, stack):
        here = os.path.dirname(path)
        for raw in open(path, errors='replace'):
            line = raw.split(';')[0].strip()
            if not line:
                continue
            if line.startswith('#'):
                words = line.split()
                d = words[0]
                if d in ('#ifdef', '#ifndef'):
                    on = (words[1] in defines) == (d == '#ifdef')
                    stack.append(on and all(stack))
                    continue
                if d == '#else':
                    parent = all(stack[:-1])
                    stack[-1] = parent and not stack[-1]
                    continue
                if d == '#endif':
                    stack.pop()
                    continue
                if not all(stack):
                    continue
                if d == '#define':
                    defines.add(words[1])
                elif d == '#include':
                    inc = words[1].strip('"<>')
                    for cand in (os.path.join(here, inc), os.path.join(os.path.dirname(top), inc)):
                        if os.path.isfile(cand):
                            parse(cand, stack)
                            break
                continue
            if not all(stack):
                continue
            m = re.match(r'\[\s*(\w+)\s*\]', line)
            if m:
                state['section'] = m.group(1)
                continue
            if state['section'] == 'moleculetype':
                state['name'] = line.split()[0].upper()
                mols[state['name']] = [0.0, 0, []]
                state['section'] = 'moleculetype-done'
            elif state['section'] == 'atoms' and state['name']:
                p = line.split()
                if len(p) >= 7:
                    mols[state['name']][0] += float(p[6])
                    mols[state['name']][1] += 1
                    mols[state['name']][2].append((p[4], p[3]))

    parse(top, [True])
    lines = open(top).read().split('\n')
    molecules, inside = [], False
    for i, raw in enumerate(lines):
        line = raw.split(';')[0].strip()
        if re.match(r'\[\s*molecules\s*\]', line):
            inside = True
            continue
        if inside and line.startswith('['):
            inside = False
        if inside and line and not line.startswith('#'):
            name, count = line.split()[:2]
            molecules.append([name, int(count), i])
    return {k: tuple(v) for k, v in mols.items()}, molecules, lines


def main(folder, ident, record):
    top, pdb = os.path.join(folder, 'topol.top'), os.path.join(folder, f'{ident}.pdb')
    mols, molecules, toplines = read_topology(top)
    missing = sorted({n for n, _, _ in molecules if n.upper() not in mols})
    if missing:
        raise SystemExit(f'molecule types not found in the topology: {missing}')
    charge = sum(mols[n.upper()][0] * c for n, c, _ in molecules)
    rec = {'net_charge_before': round(charge, 4), 'ions_added': None}
    q = round(charge)
    if abs(charge) < 0.01:
        rec['result'] = 'already neutral'
    elif abs(charge - q) > 0.01 or abs(q) > MAX:
        rec['result'] = f'not neutralised: net charge {charge:.3f} is not a whole number of at most {MAX}'
    else:
        rec.update(neutralise(pdb, top, mols, molecules, toplines, q))
        mols2, molecules2, _ = read_topology(top)
        rec['net_charge_after'] = round(sum(mols2[n.upper()][0] * c for n, c, _ in molecules2), 4)
        rec['result'] = 'neutralised' if abs(rec['net_charge_after']) < 0.01 else 'failed'
    json.dump(rec, open(record, 'w'), indent=1)
    print(json.dumps(rec))
    return 0 if rec['result'] != 'failed' else 1


def neutralise(pdb, top, mols, molecules, toplines, q):
    ion = next((n for n in (ANION if q > 0 else CATION) if n in mols), None)
    if ion is None:
        raise SystemExit('no counter-ion molecule type in the topology')
    ion_atom, ion_res = mols[ion][2][0]
    waters = [k for k, (n, _, _) in enumerate(molecules) if n.upper() in WATER and mols[n.upper()][1] == 3]
    if len(waters) != 1:
        raise SystemExit(f'expected one water block in [ molecules ], found {len(waters)}')
    wk = waters[0]
    lines = open(pdb).read().split('\n')
    atom_idx = [i for i, l in enumerate(lines) if l.startswith(('ATOM', 'HETATM'))]
    total = sum(mols[n.upper()][1] * c for n, c, _ in molecules)
    if total != len(atom_idx):
        raise SystemExit(f'{len(atom_idx)} atoms in the structure, {total} in the topology')
    cryst = next((l for l in lines if l.startswith('CRYST1')), None)
    box = np.array([float(cryst[6:15]), float(cryst[15:24]), float(cryst[24:33])]) if cryst else None
    xyz = np.array([[float(lines[i][30:38]), float(lines[i][38:46]), float(lines[i][46:54])] for i in atom_idx])
    start, blocks = 0, []
    for n, c, _ in molecules:
        size = mols[n.upper()][1] * c
        blocks.append((n, start, start + size))
        start += size
    ions = [k for k, (n, _, _) in enumerate(molecules) if n.upper() in CATION + ANION]
    ion_xyz = np.concatenate([xyz[blocks[k][1]:blocks[k][2]] for k in ions]) if ions else np.zeros((0, 3))
    solute = np.ones(len(xyz), bool)
    for k in waters + ions:
        solute[blocks[k][1]:blocks[k][2]] = False
    centre = xyz[solute, 2].mean()
    w0, w1 = blocks[wk][1], blocks[wk][2]
    ox = xyz[w0:w1:3]

    def dist(a, b):
        d = np.abs(b - a)
        if box is not None:
            d = np.minimum(d, box - d)
        return np.sqrt((d ** 2).sum(-1))

    dz = np.abs(ox[:, 2] - centre)
    if box is not None:
        dz = np.minimum(dz, box[2] - dz)
    chosen, taken = [], list(ion_xyz)
    for w in np.argsort(-dz):
        if len(chosen) == abs(q):
            break
        if taken and dist(ox[w], np.array(taken)).min() < SPACING:
            continue
        chosen.append(int(w))
        taken.append(ox[w])
    if len(chosen) < abs(q):
        raise SystemExit('not enough bulk water to replace')
    for p in (pdb, top):
        shutil.copyfile(p, p + '.pre-neutralise')
    drop = {atom_idx[w0 + 3 * w + j] for w in chosen for j in range(3)}
    last_water = atom_idx[w1 - 1]
    resnum = int(lines[last_water][22:26]) if lines[last_water][22:26].strip().isdigit() else 0
    serial = int(lines[last_water][6:11]) if lines[last_water][6:11].strip().isdigit() else 0
    name4 = ion_atom if len(ion_atom) == 4 else f' {ion_atom:<3s}'
    new_ions = []
    for k, w in enumerate(chosen):
        x, y, z = ox[w]
        r = (resnum + 1 + k) % 10000
        el = 'CL' if ion in ANION else 'NA'
        new_ions.append(f'ATOM  {(serial + 1 + k) % 100000:5d} {name4:4.4s} {ion_res:<4.4s} {r:4d}    '
                        f'{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el:>2s}')
    out = []
    for i, l in enumerate(lines):
        if i in drop:
            continue
        out.append(l)
        if i == last_water:
            out.extend(new_ions)
    open(pdb, 'w').write('\n'.join(out))
    name, count, li = molecules[wk]
    toplines[li] = f'{name:<12s} {count - abs(q)}'
    toplines.insert(li + 1, f'{ion:<12s} {abs(q)}')
    open(top, 'w').write('\n'.join(toplines))
    return {'ions_added': {ion: abs(q)}, 'waters_replaced': abs(q),
            'ion_positions': [[round(float(v), 2) for v in ox[w]] for w in chosen]}


if __name__ == '__main__':
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    sys.exit(main(*sys.argv[1:]))
