#!/usr/bin/env python3
"""Make a MemProtMD ready.pdb from a deposited mmCIF, without Oxford.

The steps are MemProtMD's own (the maintainer's pdb-fix.py), run with the GROMACS command line instead of
GromacsWrapper:

  1. protein only: gmx make_ndx, then gmx trjconv with the default 'Protein' group;
  2. missing heavy atoms within residues completed: pdb2pqr30 --ff CHARMM --keep-chain (missing residues stay
     missing, so a gap stays a chain break);
  3. gmx pdb2gmx -ignh -ff charmm27 -water tip3p (hydrogens rebuilt);
  4. gmx editconf -d 8 -c (centred in a box with 8 nm on every side);
  5. 5,000 steps of steepest-descent minimisation in vacuum (emtol 100, emstep 0.001), grompp -maxwarn 5;
  6. gmx trjconv of the minimised structure, group System.

The input structure is model 1 of the CIF: biological assembly 1 where the entry has one, otherwise the deposited
asymmetric unit, as MemProtMD does (--structure auto, the default; assembly or asu force one), with alternative conformations reduced to the first and hydrogens removed,
written as PDB by gemmi.

Usage: from_cif.py ENTRY.cif READY.pdb READY.json [--structure auto|assembly|asu] [--workdir DIR]
"""
import argparse
import json
import os
import shutil
import subprocess
import tempfile

import gemmi

EM_MDP = 'integrator = steep\nnsteps = 5000\nemtol = 100\nemstep = 0.001\n'


def gmx(args, stdin=None, cwd=None):
    r = subprocess.run(['gmx', '-quiet'] + args, input=stdin, text=True, cwd=cwd, capture_output=True)
    if r.returncode:
        raise RuntimeError(f"gmx {args[0]} failed:\n{r.stderr[-3000:]}")
    return r.stderr


def structure_pdb(cif, out, which):
    st = gemmi.read_structure(cif)
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    if which == 'auto':
        which = 'assembly' if st.assemblies else 'asu'
    if which == 'assembly':
        if not st.assemblies:
            raise ValueError('no biological assembly in the CIF')
        model = gemmi.make_assembly(st.assemblies[0], st[0], gemmi.HowToNameCopiedChain.Short)
        name = st.assemblies[0].name
    else:
        model, name = st[0], 'asymmetric unit'
    new = gemmi.Structure()
    new.cell, new.spacegroup_hm = st.cell, st.spacegroup_hm
    new.add_model(model)
    new.setup_entities()
    new.write_pdb(out, gemmi.PdbWriteOptions(minimal=True))
    return {'structure': which, 'assembly': name, 'chains': len(model), 'cif_entry': st.name}


def residues(pdb):
    seen, n = set(), 0
    for line in open(pdb):
        if line.startswith(('ATOM', 'HETATM')):
            key = (line[21], line[22:27])
            if key not in seen:
                seen.add(key)
                n += 1
    return n


def make(cif, ready, which='auto', workdir=None):
    work = workdir or tempfile.mkdtemp(prefix='ready-')
    os.makedirs(work, exist_ok=True)
    rec = structure_pdb(cif, os.path.join(work, 'input.pdb'), which)
    gmx(['make_ndx', '-f', 'input.pdb', '-o', 'index.ndx'], stdin='q\n', cwd=work)
    gmx(['trjconv', '-f', 'input.pdb', '-s', 'input.pdb', '-n', 'index.ndx', '-o', 'protein-only.pdb'],
        stdin='Protein\n', cwd=work)
    r = subprocess.run(['pdb2pqr30', '--ff', 'CHARMM', '--keep-chain', 'protein-only.pdb', 'pqr.pdb'], cwd=work,
                       capture_output=True, text=True)
    if r.returncode or not os.path.getsize(os.path.join(work, 'pqr.pdb')):
        raise RuntimeError(f'pdb2pqr30 failed:\n{r.stderr[-3000:]}')
    gmx(['pdb2gmx', '-f', 'pqr.pdb', '-ignh', '-ff', 'charmm27', '-water', 'tip3p', '-o', 'conf.pdb'], cwd=work)
    gmx(['editconf', '-f', 'conf.pdb', '-d', '8', '-c', '-o', 'conf.pdb'], cwd=work)
    with open(os.path.join(work, 'em.mdp'), 'w') as f:
        f.write(EM_MDP)
    gmx(['grompp', '-f', 'em.mdp', '-maxwarn', '5', '-o', 'em', '-c', 'conf.pdb'], cwd=work)
    log = gmx(['mdrun', '-deffnm', 'em', '-c', 'clean.pdb', '-ntmpi', '1'], cwd=work)
    gmx(['trjconv', '-f', 'clean.pdb', '-o', 'ready.pdb', '-s', 'em.tpr'], stdin='System\n', cwd=work)
    shutil.copyfile(os.path.join(work, 'ready.pdb'), ready)
    final = [l for l in log.splitlines() if 'Potential Energy' in l or 'converged' in l.lower()]
    rec.update(residues_input=residues(os.path.join(work, 'protein-only.pdb')), residues_ready=residues(ready),
               minimisation=final[-3:],
               steps=['make_ndx/trjconv Protein', 'pdb2pqr30 --ff CHARMM --keep-chain',
                      'pdb2gmx -ignh -ff charmm27 -water tip3p', 'editconf -d 8 -c', 'em steep 5000 (emtol 100)',
                      'trjconv System'])
    if not workdir:
        shutil.rmtree(work, ignore_errors=True)
    return rec


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('cif')
    ap.add_argument('ready')
    ap.add_argument('record')
    ap.add_argument('--structure', choices=['auto', 'assembly', 'asu'], default='auto')
    ap.add_argument('--workdir')
    a = ap.parse_args()
    rec = make(a.cif, a.ready, a.structure, a.workdir)
    json.dump(rec, open(a.record, 'w'), indent=1)
    print(json.dumps(rec))
