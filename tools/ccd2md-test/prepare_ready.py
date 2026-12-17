#!/usr/bin/env python3
"""Prepare a published MemProtMD ready.pdb for CCD2MD without changing CCD2MD.

MemProtMD names the two C-terminal oxygens O1/O2 (GROMOS). martinize2 0.15 rejects any
second terminal oxygen supplied in the input (O2 or OXT) because it rebuilds OXT itself,
so O1 is renamed O and O2 is dropped. CG2AT reads O1/O2 as O, so nothing downstream needs O2.

Everything that is not protein is removed first: ready.pdb is meant to be protein only, but some
carry other residues as ATOM records (5BKI: crystal waters, SOL), which make martinize2 stop on its
warnings. A residue is protein if it is a standard amino acid or has a full N/CA/C backbone; a
modified amino acid therefore stays in the chain (and is reported), rather than leaving a hole.
Removed residues are reported by name.

A residue that CG2AT-lite would read as a chain of its own is removed and reported: no C-N of 3.5 A
or less to the residue before or after it, in either direction (so a cyclic peptide numbered against
its chain, 1BY5 ferrichrome, still counts as joined). That is a free amino acid ligand (8ACW: lysine)
or a single residue between missing ones; CG2AT-lite cannot convert a one-residue chain (IndexError in
find_connect). A terminal residue on a stretched bond (2X27, C-N 2.47 A) stays.

Also reports backbone gaps (C-N over 3.5 A). ready.pdb has blank chain IDs and continuous numbering,
so a gap is either residues missing from the experimental structure (7AKY: retinal lysine 204) or
the boundary between two deposited chains (1QD6: peptide chain A, then chain C). Either way it is
kept and must stay a chain break; map_author_numbering.py says which.
cg2at-lite up to 0.9.4 joins the coarse-grained chain across them and stops in its RMSD check;
verify_output.py decides whether the installed cg2at-lite has the fix (pstansfeld/cg2at-lite#41)
and checks the final structure is not bonded across a gap.

Given the entry ID, also removes the short ligand and peptide entities listed for it in
remove_fragments.tsv (beside this script): those marked Remove on the keep/remove list of 2026-12-17.
Each listed range must hold exactly the listed residue names, or preparation stops: the list is in
ready.pdb numbering and must never remove the wrong residues.

Usage: prepare_ready.py input.pdb output.pdb report.json [entry_id]
"""
import collections
import csv
import json
import math
import os
import sys

AMINO = {'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'HSD', 'HSE', 'HSP',
         'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL'}
CG2AT_SPLIT = 3.5  # read_in.py: new atomistic chain above this C-N distance


def single_residues(lines):
    """Protein residues that CG2AT-lite would read as a one-residue chain: no C-N within CG2AT_SPLIT of
    the residue before or after them, either way round."""
    res = []
    for l in lines:
        if not l.startswith(('ATOM  ', 'HETATM')):
            continue
        k = (l[21], l[22:27])
        if not res or res[-1]['key'] != k:
            res.append({'key': k, 'name': l[17:21].strip(), 'N': None, 'C': None})
        name = l[12:16].strip()
        if name in ('N', 'C') and res[-1][name] is None:
            res[-1][name] = tuple(float(l[i:i + 8]) for i in (30, 38, 46))

    def bonded(a, b):
        return a['key'][0] == b['key'][0] and any(
            x['C'] and y['N'] and math.dist(x['C'], y['N']) <= CG2AT_SPLIT for x, y in ((a, b), (b, a)))

    return [r for i, r in enumerate(res)
            if not (i and bonded(res[i - 1], r)) and not (i + 1 < len(res) and bonded(r, res[i + 1]))]


REMOVE_LIST = os.environ.get('PREPARE_REMOVE_LIST') or os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                                         'remove_fragments.tsv')  # override: tests only


def listed_fragments(entry):
    """The listed fragments of this entry: (chain, from, to, residue names, entity)."""
    rows = csv.DictReader((l for l in open(REMOVE_LIST) if not l.startswith('#')), delimiter='\t')
    return [(r['chain'] or ' ', int(r['from']), int(r['to']), r['sequence'].split(), r['entity']) for r in rows
            if r['id'] == entry.lower()]


def main(src, dst, report_path, entry=None):
    lines = open(src).read().splitlines()
    atoms = [i for i, l in enumerate(lines) if l.startswith(('ATOM  ', 'HETATM'))]
    if not atoms:
        sys.exit(f'{src}: no ATOM records')

    def key(l):
        return (l[21], l[22:27])

    # protein residues: standard amino acids, or anything with a full N/CA/C backbone
    names = {}
    for i in atoms:
        names.setdefault((lines[i][21], lines[i][22:27], lines[i][17:21].strip()), set()).add(lines[i][12:16].strip())
    protein = {k for k, a in names.items() if k[2] in AMINO or {'N', 'CA', 'C'} <= a}
    removed, nonstandard = {}, {}
    for k in names:
        if k not in protein:
            removed[k[2]] = removed.get(k[2], 0) + 1
        elif k[2] not in AMINO:
            nonstandard[k[2]] = nonstandard.get(k[2], 0) + 1
    if not protein:
        sys.exit(f'{src}: no protein residues')
    lines = [l for l in lines if not l.startswith(('ATOM  ', 'HETATM'))
             or (l[21], l[22:27], l[17:21].strip()) in protein]

    entities = []
    for chain, lo, hi, names, entity in listed_fragments(entry) if entry else []:
        def listed(l):
            return l.startswith(('ATOM  ', 'HETATM')) and l[21] == chain and lo <= int(l[22:26]) <= hi
        found = []
        for l in lines:
            if listed(l):
                if not found or found[-1][0] != l[21:27]:
                    found.append((l[21:27], l[17:21].strip()))
        if [n for _, n in found] != names:
            sys.exit(f'{src}: remove_fragments.tsv lists {chain.strip()}{lo}-{hi} as {" ".join(names)}, '
                     f'the input has {" ".join(n for _, n in found) or "nothing"} there')
        lines = [l for l in lines if not listed(l)]
        entities.append({'chain': chain.strip(), 'from': str(lo), 'to': str(hi), 'sequence': ' '.join(names), 'entity': entity})
    left = {(l[21], l[22:27], l[17:21].strip()) for l in lines if l.startswith(('ATOM  ', 'HETATM'))}
    protein &= left
    nonstandard = dict(collections.Counter(k[2] for k in protein if k[2] not in AMINO))

    singles = single_residues(lines)
    if len(singles) == len({(k[0], k[1]) for k in protein}):
        sys.exit(f'{src}: every protein residue is a single residue')
    drop = {r['key'] for r in singles}
    lines = [l for l in lines if not l.startswith(('ATOM  ', 'HETATM')) or (l[21], l[22:27]) not in drop]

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
        if not l.startswith(('ATOM  ', 'HETATM')):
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
    residues = len(protein) - len(singles)
    report = {
        'residues': residues,
        'chain_ids': sorted({l[21] for l in out if l.startswith('ATOM  ')}),
        'hetatm_records': sum(1 for l in out if l.startswith('HETATM')),
        'non_protein_removed': removed,
        'entities_removed': entities,
        'single_residues_removed': [{'resname': r['name'], 'resid': r['key'][1].strip(), 'chain': r['key'][0].strip()}
                                    for r in singles],
        'nonstandard_protein_kept': nonstandard,
        'terminal_o_renamed': renamed,
        'terminal_o_dropped': dropped,
        'gaps': gaps,
        'known_cg2at_mismatch': any(g['known_cg2at_mismatch'] for g in gaps),
    }
    json.dump(report, open(report_path, 'w'), indent=1)
    print(json.dumps(report))


if __name__ == '__main__':
    if len(sys.argv) not in (4, 5):
        sys.exit(__doc__)
    main(*sys.argv[1:])
