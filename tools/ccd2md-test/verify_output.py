#!/usr/bin/env python3
"""Check a CCD2MD run on its actual files, not only its exit code.

Usage: verify_output.py ID WORKDIR RESULT.json
WORKDIR holds <id>-prepared.pdb (input), <id>.pdb (final system), trial.log, exit.status,
prepare.json and <id>_CG2AT/FINAL/structure_quality.dat.
"""
import collections
import importlib.util
import json
import math
import os
import re
import sys

AMINO = {'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'HSD', 'HSE', 'HSP',
         'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL'}
HIS = {'HSD', 'HSE', 'HSP'}
LIPIDS = {'DPPC', 'POPE', 'POPG', 'CARD', 'POPC'}
WATER = {'SOL', 'TIP3', 'HOH', 'WAT'}


def cg2at_has_gap_fix():
    """True when the installed cg2at-lite keeps chain breaks at missing residues
    (pstansfeld/cg2at-lite#41). Reads the source rather than importing it: importing
    cg2at_lite.bin parses the command line."""
    spec = importlib.util.find_spec('cg2at_lite')
    if spec is None or not spec.submodule_search_locations:
        return False
    src = os.path.join(list(spec.submodule_search_locations)[0], 'bin', 'at_mod.py')
    return os.path.exists(src) and 'def cg_chain_break' in open(src).read()


def sequence(path):
    seq, prev = [], None
    for l in open(path):
        if l.startswith('ATOM  ') and l[17:20] in AMINO:
            k = (l[21], l[22:27])
            if k != prev:
                seq.append('HIS' if l[17:20] in HIS else l[17:20])
                prev = k
    return seq


def chain_breaks(path, cutoff=2.0):
    """Number of consecutive protein residues whose C-N distance shows no peptide bond."""
    n, prev_c, prev_k = 0, None, None
    for l in open(path):
        if not (l.startswith('ATOM  ') and l[17:20] in AMINO):
            continue
        k, name = (l[21], l[22:27]), l[12:16].strip()
        xyz = tuple(float(l[i:i + 8]) for i in (30, 38, 46))
        if name == 'N' and prev_c is not None and k != prev_k and math.dist(prev_c, xyz) > cutoff:
            n += 1
        if name == 'C':
            prev_c, prev_k = xyz, k
    return n


def main(pid, wd, out):
    r = {'id': pid}
    r['exit'] = open(os.path.join(wd, 'exit.status')).read().strip() if os.path.exists(os.path.join(wd, 'exit.status')) else 'missing'
    r['prepare'] = json.load(open(os.path.join(wd, 'prepare.json')))
    log = open(os.path.join(wd, 'trial.log'), errors='replace').read() if os.path.exists(os.path.join(wd, 'trial.log')) else ''
    errs = [l.strip() for l in log.splitlines() if re.search(r'^(Error|ERROR|\w*Error:)|AssertionError', l.strip())]
    r['errors'] = errs[-3:]
    side = re.search(r'Sidedness \(rank 1\): ([^\n]+)', log)
    r['sidedness'] = side.group(1)[:200] if side else None
    r['low_confidence_orientation'] = bool(side and 'low-confidence' in side.group(1))

    final = os.path.join(wd, f'{pid}.pdb')
    problems = []
    if os.path.getsize(final) if os.path.exists(final) else 0:
        a, b = sequence(os.path.join(wd, f'{pid}-prepared.pdb')), sequence(final)
        r['residues_in'], r['residues_out'] = len(a), len(b)
        r['sequence_identical'] = a == b
        names = collections.Counter(l[17:21].strip() for l in open(final) if l.startswith(('ATOM  ', 'HETATM')))
        r['lipid_atoms'] = sum(v for k, v in names.items() if k in LIPIDS)
        r['water_atoms'] = sum(v for k, v in names.items() if k in WATER)
        if not r['sequence_identical']:
            problems.append('protein sequence differs from input')
        # residues missing from the input must stay a chain break, never be bonded across
        r['chain_breaks_out'] = chain_breaks(final)
        if r['chain_breaks_out'] < len(r['prepare']['gaps']):
            problems.append(f"gap bonded across missing residues ({len(r['prepare']['gaps'])} gaps in, "
                            f"{r['chain_breaks_out']} breaks out)")
        if not r['lipid_atoms']:
            problems.append('no lipids')
        if not r['water_atoms']:
            problems.append('no water')
        # the deposited (author) numbering must map onto every output residue
        amap = os.path.join(wd, 'author-map.json')
        if os.path.exists(amap):
            r['author_map'] = json.load(open(amap))
            if not r['author_map']['all_mapped']:
                problems.append('author numbering not mapped')
        else:
            problems.append('no author numbering map')
    else:
        problems.append('no final system')
    if not os.path.exists(os.path.join(wd, 'topol.top')):
        problems.append('no topol.top')
    q = os.path.join(wd, f'{pid}_CG2AT', 'FINAL', 'structure_quality.dat')
    if os.path.exists(q):
        rows = [l.split() for l in open(q) if re.match(r'\s+\d+\s', l)]
        r['bb_rmsd'] = [{'chain': x[0], 'de_novo': float(x[1]), 'aligned': float(x[2])} for x in rows]
    if r['exit'] != '0':
        problems.append(f'exit {r["exit"]}')
    r['problems'] = problems
    r['cg2at_gap_fix'] = cg2at_has_gap_fix()
    gap_expected = r['prepare']['known_cg2at_mismatch'] and not r['cg2at_gap_fix']
    r['outcome'] = 'pass' if not problems else ('expected fail (CG2AT gap)' if gap_expected else 'fail')
    if r['outcome'] == 'pass' and r['low_confidence_orientation']:
        r['outcome'] = 'pass, check orientation'
    json.dump(r, open(out, 'w'), indent=1)
    print(json.dumps(r))


if __name__ == '__main__':
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
