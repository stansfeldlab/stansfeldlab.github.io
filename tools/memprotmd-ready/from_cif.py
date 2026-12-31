#!/usr/bin/env python3
"""Make a MemProtMD ready.pdb from a deposited mmCIF, without Oxford.

The steps are MemProtMD's own (the maintainer's pdb-fix.py), run with the GROMACS command line instead of
GromacsWrapper:

  1. protein only: gmx make_ndx, then gmx trjconv with the default 'Protein' group;
  2. missing heavy atoms within residues completed: pdb2pqr30 --ff CHARMM --keep-chain, through pdb2pqr_run.py (no
     limit on how many are rebuilt, as the older pdb2pqr; missing residues stay missing, so a gap stays a chain break);
  3. gmx pdb2gmx -ignh -ff charmm27 -water tip3p (hydrogens rebuilt);
  4. gmx editconf -d 8 -c (centred in a box with 8 nm on every side);
  5. 5,000 steps of steepest-descent minimisation in vacuum (emtol 100, emstep 0.001), grompp -maxwarn 5, with the
     Calpha atoms held where the experiment put them (freezegrps C-alpha): in vacuum the two new charged termini
     at a short gap otherwise pull together (7L0Q, 9CNY: 6 A gaps closed to 3-3.8 A, read as joined downstream);
  6. gmx trjconv of the minimised structure, group System.

The input structure is model 1 of the CIF: biological assembly 1 where the entry has one, otherwise the deposited
asymmetric unit, as MemProtMD does (--structure auto, the default; assembly or asu force one), with alternative conformations reduced to the first and hydrogens removed,
written as PDB by gemmi. Modified amino acids would be dropped by the 'Protein' group and leave a hole in the
chain (7AKY's retinal lysine), so each is first turned into its parent amino acid: MSE into MET (Se becomes SD), LYR
into LYS (the retinal is dropped), and any other into the parent the CIF names (_pdbx_struct_mod_residue or
_chem_comp.mon_nstd_parent_comp_id), keeping only the parent's heavy atoms; pdb2pqr rebuilds any that are missing.
A residue with no N, CA and C is left out. Every conversion is recorded.

Partners added for crystallisation or cryo-EM are removed, from what the CIF itself records (and listed in the
record): an entity whose description names an antibody, Fab, Fv, scFv, nanobody (also as Nb1, Nb_TM1, Elen-Nb1-Nb2),
sybody, megabody, VHH or immunoglobulin is left out whole; and the residues of a chain that _struct_ref_seq maps to a
fusion partner's UniProt entry (FUSIONS: T4 lysozyme, BRIL/cytochrome b562) are cut out, which leaves a chain break. Every gap becomes a chain end before pdb2gmx, which would otherwise bond across it (and
the minimisation would pull the ends together): each stretch of residues with no missing residue, no C-N over
3.5 A and no residue other than the 20 standard amino acids (which the 'Protein' group drops) becomes its own chain,
named so that neighbouring stretches always differ (pdb2gmx starts a new chain where the chain ID changes).

For an entry deposited as a single subunit of an oligomer (SthK: 35VD-35VL and 35VT, one chain of the tetramer from
symmetry-expanded particles), --assemble TEMPLATE.cif puts copies of the cleaned subunit onto every chain of the
template that holds the same protein (tools/memprotmd-assemble/from_template.py) before the clean-up below, so the
copies are labelled, completed and minimised together. The result is a model, not the deposited structure.

Usage: from_cif.py ENTRY.cif READY.pdb READY.json [--structure auto|assembly|asu] [--workdir DIR] [--assemble TEMPLATE.cif]
"""
import argparse
import json
import re
import os
import shutil
import subprocess
import sys
import tempfile

import gemmi

STANDARD = {'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO',
            'SER', 'THR', 'TRP', 'TYR', 'VAL'}
HEAVY = {'ALA': 'CB', 'ARG': 'CB CG CD NE CZ NH1 NH2', 'ASN': 'CB CG OD1 ND2', 'ASP': 'CB CG OD1 OD2', 'CYS': 'CB SG',
         'GLN': 'CB CG CD OE1 NE2', 'GLU': 'CB CG CD OE1 OE2', 'GLY': '', 'HIS': 'CB CG ND1 CD2 CE1 NE2',
         'ILE': 'CB CG1 CG2 CD1', 'LEU': 'CB CG CD1 CD2', 'LYS': 'CB CG CD CE NZ', 'MET': 'CB CG SD CE',
         'PHE': 'CB CG CD1 CD2 CE1 CE2 CZ', 'PRO': 'CB CG CD', 'SER': 'CB OG', 'THR': 'CB OG1 CG2',
         'TRP': 'CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2', 'TYR': 'CB CG CD1 CD2 CE1 CE2 CZ OH', 'VAL': 'CB CG1 CG2'}
HEAVY = {k: {'N', 'CA', 'C', 'O', 'OXT'} | set(v.split()) for k, v in HEAVY.items()}
FUSIONS = {'P00720': 'T4 lysozyme', 'P0ABE7': 'BRIL (cytochrome b562)'}
BINDER = re.compile(r'(?i)\b(?:fab|fv|scfv|nanobod(?:y|ies)|sybod(?:y|ies)|megabod(?:y|ies)|antibod(?:y|ies)|'
                    r'immunoglobulin|vhh|igg\d?)\b|(?<![A-Za-z])Nb(?=[0-9_\-])')
PARENT = {'MSE': 'MET', 'LYR': 'LYS'}
RENAME = {('MSE', 'SE'): ('SD', 'S')}
NAMES = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789'
EM_MDP = ('integrator = steep\nnsteps = 5000\nemtol = 100\nemstep = 0.001\n'
          'freezegrps = C-alpha\nfreezedim = Y Y Y\n')
HERE = os.path.dirname(os.path.abspath(__file__))


def gmx(args, stdin=None, cwd=None):
    r = subprocess.run(['gmx', '-quiet'] + args, input=stdin, text=True, cwd=cwd, capture_output=True)
    if r.returncode:
        raise RuntimeError(f"gmx {args[0]} failed:\n{r.stderr[-3000:]}")
    return r.stderr


def parents(cif):
    """Modified residue name -> standard parent amino acid, as the CIF records it."""
    block = gemmi.cif.read(cif).sole_block()
    out = dict(PARENT)
    for tag, a, b in (('_pdbx_struct_mod_residue.', 'label_comp_id', 'parent_comp_id'),
                      ('_chem_comp.', 'id', 'mon_nstd_parent_comp_id')):
        for row in block.find(tag, [a, b]):
            name, parent = row.str(0), row.str(1)
            if parent in STANDARD and name not in STANDARD:
                out.setdefault(name, parent)
    return out


def standardise(model, table):
    """Turn modified amino acids into their parents in place; returns {name: count} of the conversions."""
    done = {}
    for chain in model:
        for res in chain:
            parent = table.get(res.name)
            if not parent:
                continue
            names = {a.name for a in res}
            if not {'N', 'CA', 'C'} <= names:
                continue
            for i in reversed(range(len(res))):
                a = res[i]
                new = RENAME.get((res.name, a.name))
                if new:
                    a.name, a.element = new[0], gemmi.Element(new[1])
                if a.name not in HEAVY[parent]:
                    del res[i]
            key = f'{res.name}->{parent}'
            done[key] = done.get(key, 0) + 1
            res.name, res.het_flag = parent, 'A'
    return done


def partners(cif, model):
    """Remove antibody-type entities and fusion-partner residues from MODEL in place; returns what was removed."""
    block = gemmi.cif.read(cif).sole_block()
    desc = {r.str(0): r.str(1) for r in block.find('_entity.', ['id', 'pdbx_description'])}
    binders = {e for e, d in desc.items() if BINDER.search(d)}
    ref = {r.str(0): (r.str(1), r.str(2)) for r in block.find('_struct_ref.', ['id', 'entity_id', 'pdbx_db_accession'])}
    cuts = {}
    for r in block.find('_struct_ref_seq.', ['ref_id', 'seq_align_beg', 'seq_align_end']):
        entity, acc = ref.get(r.str(0), (None, None))
        if acc in FUSIONS:
            cuts.setdefault(entity, set()).add((int(r.str(1)), int(r.str(2)), acc))
    removed = {'entities': {e: desc[e] for e in sorted(binders)}, 'fusions': []}
    for chain in model:
        for i in reversed(range(len(chain))):
            res = chain[i]
            e = res.entity_id
            if e in binders:
                del chain[i]
                continue
            for beg, end, acc in cuts.get(e, ()):
                if res.label_seq is not None and beg <= res.label_seq <= end:
                    del chain[i]
                    break
    for e, spans in cuts.items():
        for beg, end, acc in sorted(spans):
            removed['fusions'].append({'entity': e, 'description': desc.get(e), 'partner': FUSIONS[acc],
                                       'uniprot': acc, 'label_seq': [beg, end]})
    for i in reversed(range(len(model))):
        if not len(model[i]):
            del model[i]
    return removed


def assemble_copies(model, template, st):
    """The subunit of MODEL (one chain, cleaned) copied onto every chain of TEMPLATE that holds the same protein
    (tools/memprotmd-assemble/from_template.py): for an entry deposited as one subunit of an oligomer. The copies are
    made in memory, so each residue keeps its label_seq and the chains are split at the real breaks below."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'memprotmd-assemble'))
    import from_template
    built, report = from_template.build_model(template, model)
    if report['call'] != 'ok':
        raise ValueError('the assembly was not built: ' + '; '.join(report['reasons']))
    return built, report


# Entries whose assembly 1 is built round the wrong axis of the crystal, its copies hardly touching. The copies are kept,
# each moved by whole cells to where it packs against the others.
REPACK = {'3M9I': 'aquaporin-0 octamer: the deposited operators turn the subunit about the 4-fold axis between tetramers, where the lipids are'}


def repacked(model, cell, reach=8.0):
    """(model, CA pairs under REACH A between its copies before and after) with each copy shifted by whole cells along a and b
    to where it touches those already placed most, starting from the first."""
    import numpy as np
    from scipy.spatial import cKDTree
    ca = [np.array([a.pos.tolist() for r in c for a in r if a.name == 'CA']) for c in model]
    touch = lambda x, others: sum(cKDTree(x).count_neighbors(cKDTree(o), reach) for o in others)
    total = lambda xs: sum(touch(xs[i], xs[i + 1:]) for i in range(len(xs)))
    steps = [np.array(cell.orthogonalize(gemmi.Fractional(i, j, 0)).tolist()) for i in (0, -1, 1, -2, 2) for j in (0, -1, 1, -2, 2)]
    done, left = {0: np.zeros(3)}, set(range(1, len(ca)))
    while left:
        near = [ca[k] + s for k, s in done.items()]
        _, k, n = max(((touch(ca[k] + s, near), k, n) for k in left for n, s in enumerate(steps)), key=lambda t: (t[0], -t[1], -t[2]))
        done[k] = steps[n]
        left.discard(k)
    for k, chain in enumerate(model):
        for residue in chain:
            for atom in residue:
                atom.pos = gemmi.Position(*(np.array(atom.pos.tolist()) + done[k]))
    return model, total(ca), total([ca[k] + done[k] for k in range(len(ca))])


def structure_pdb(cif, out, which, assemble=None):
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
    removed = partners(cif, model)
    chains = len(model)
    converted = standardise(model, parents(cif))
    assembly_report = moved = None
    if which == 'assembly' and st.name.upper() in REPACK:
        model, before, after = repacked(model, st.cell)
        moved = {'why': REPACK[st.name.upper()], 'ca_pairs_within_8A_between_copies': [int(before), int(after)]}
    if assemble:
        model, assembly_report = assemble_copies(model, assemble, st)
        chains = len(model)
    model, nseg = split_at_gaps(model)
    new = gemmi.Structure()
    new.cell, new.spacegroup_hm = st.cell, st.spacegroup_hm
    new.add_model(model)
    new.write_pdb(out, gemmi.PdbWriteOptions(minimal=True))
    return {'structure': which, 'assembly': name, 'chains': chains, 'built_from_template': assembly_report, 'repacked': moved, 'segments': nseg, 'converted': converted, 'removed': removed,
            'cif_entry': st.name}


def split_at_gaps(model):
    """A model with each unbroken stretch of standard amino acids as its own chain; the number of chain breaks."""
    segments = []
    for chain in model:
        prev = None
        for res in chain:
            if res.name not in STANDARD:
                prev = None
                continue
            # label_seq numbers the entity's sequence; a model that has been through a PDB file has none, so the
            # author numbering stands in, or every residue would become a chain of its own
            nums = (res.label_seq, prev.label_seq) if prev is not None and res.label_seq is not None \
                and prev.label_seq is not None else \
                ((res.seqid.num, prev.seqid.num) if prev is not None else (None, None))
            joined = prev is not None and nums[0] is not None and nums[0] == nums[1] + 1 and \
                prev.find_atom('C', '*') and res.find_atom('N', '*') and \
                prev.find_atom('C', '*').pos.dist(res.find_atom('N', '*').pos) <= 3.5
            if not joined:
                segments.append([])
            segments[-1].append(res)
            prev = res
    out = gemmi.Model('1')
    for k, seg in enumerate(segments):
        ch = gemmi.Chain(NAMES[k % len(NAMES)])
        for res in seg:
            ch.add_residue(res)
        out.add_chain(ch)
    return out, len(segments)


def residues(pdb):
    seen, n = set(), 0
    for line in open(pdb):
        if line.startswith(('ATOM', 'HETATM')):
            key = (line[21], line[22:27])
            if key not in seen:
                seen.add(key)
                n += 1
    return n


def pdb2pqr_in_groups(work, src, out):
    """pdb2pqr30 on src, in groups of at most len(NAMES) chains, joined in order into out.

    A structure with more stretches than there are chain IDs reuses IDs (split_at_gaps names neighbouring stretches
    differently, which is all pdb2gmx needs), but pdb2pqr gathers residues by chain ID and would join two stretches
    that share one (21JR: 64 stretches; stretch 63 appended to chain A after its C-terminus). Within a group every ID
    is unique."""
    groups, ids, prev = [[]], set(), None
    for line in open(os.path.join(work, src)):
        if not line.startswith(('ATOM', 'HETATM')):
            continue
        cid = line[21]
        if cid != prev and cid in ids:
            groups.append([])
            ids = set()
        ids.add(cid)
        prev = cid
        groups[-1].append(line)
    joined = []
    for k, lines in enumerate(groups):
        name = f'group{k}.pdb'
        with open(os.path.join(work, name), 'w') as f:
            f.writelines(lines)
            f.write('END\n')
        r = subprocess.run([sys.executable, '-I', os.path.join(HERE, 'pdb2pqr_run.py'), '--ff', 'CHARMM',
                            '--keep-chain', name, f'pqr{k}.pdb'], cwd=work, capture_output=True, text=True)
        if r.returncode or not os.path.isfile(os.path.join(work, f'pqr{k}.pdb')):
            raise RuntimeError(f'pdb2pqr30 failed:\n{r.stderr[-3000:]}')
        joined += [l for l in open(os.path.join(work, f'pqr{k}.pdb')) if l.startswith(('ATOM', 'HETATM', 'TER'))]
    with open(os.path.join(work, out), 'w') as f:
        f.writelines(joined)
        f.write('END\n')
    return len(groups)


def make(cif, ready, which='auto', workdir=None, assemble=None):
    work = workdir or tempfile.mkdtemp(prefix='ready-')
    os.makedirs(work, exist_ok=True)
    rec = structure_pdb(cif, os.path.join(work, 'input.pdb'), which, assemble)
    gmx(['make_ndx', '-f', 'input.pdb', '-o', 'index.ndx'], stdin='q\n', cwd=work)
    gmx(['trjconv', '-f', 'input.pdb', '-s', 'input.pdb', '-n', 'index.ndx', '-o', 'protein-only.pdb'],
        stdin='Protein\n', cwd=work)
    pdb2pqr_in_groups(work, 'protein-only.pdb', 'pqr.pdb')
    gmx(['pdb2gmx', '-f', 'pqr.pdb', '-ignh', '-ff', 'charmm27', '-water', 'tip3p', '-o', 'conf.pdb'], cwd=work)
    gmx(['editconf', '-f', 'conf.pdb', '-d', '8', '-c', '-o', 'conf.pdb'], cwd=work)
    with open(os.path.join(work, 'em.mdp'), 'w') as f:
        f.write(EM_MDP)
    gmx(['make_ndx', '-f', 'conf.pdb', '-o', 'em.ndx'], stdin='q\n', cwd=work)
    gmx(['grompp', '-f', 'em.mdp', '-maxwarn', '5', '-o', 'em', '-c', 'conf.pdb', '-n', 'em.ndx'], cwd=work)
    log = gmx(['mdrun', '-deffnm', 'em', '-c', 'clean.pdb', '-ntmpi', '1'], cwd=work)
    gmx(['trjconv', '-f', 'clean.pdb', '-o', 'ready.pdb', '-s', 'em.tpr'], stdin='System\n', cwd=work)
    shutil.copyfile(os.path.join(work, 'ready.pdb'), ready)
    final = [l for l in log.splitlines() if 'Potential Energy' in l or 'converged' in l.lower()]
    rec.update(residues_input=residues(os.path.join(work, 'protein-only.pdb')), residues_ready=residues(ready),
               minimisation=final[-3:],
               steps=['make_ndx/trjconv Protein', 'pdb2pqr30 --ff CHARMM --keep-chain (pdb2pqr_run.py)',
                      'pdb2gmx -ignh -ff charmm27 -water tip3p', 'editconf -d 8 -c', 'em steep 5000 (emtol 100, C-alpha frozen)',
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
    ap.add_argument('--assemble', help="a template entry's CIF: build the oligomer by copying this entry's subunit "
                                       'onto every chain of the template that holds the same protein')
    a = ap.parse_args()
    rec = make(a.cif, a.ready, a.structure, a.workdir, a.assemble)
    json.dump(rec, open(a.record, 'w'), indent=1)
    print(json.dumps(rec))
