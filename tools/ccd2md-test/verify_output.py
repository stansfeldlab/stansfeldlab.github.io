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


def segments(path, cutoff=2.0):
    """The protein as bonded segments: split where the chain ID changes or a C-N distance shows no
    peptide bond. Each segment is its residue names; the order of segments is not kept."""
    res, prev = [], None
    for l in open(path):
        if not (l.startswith('ATOM  ') and l[17:20] in AMINO):
            continue
        k = (l[21], l[22:27])
        if k != prev:
            res.append({'chain': l[21], 'name': 'HIS' if l[17:20] in HIS else l[17:20], 'N': None, 'C': None})
            prev = k
        name = l[12:16].strip()
        if name in ('N', 'C') and res[-1][name] is None:
            res[-1][name] = tuple(float(l[i:i + 8]) for i in (30, 38, 46))
    segs = []
    for a, b in zip([None] + res, res):
        if a is None or a['chain'] != b['chain'] or a['C'] is None or b['N'] is None or math.dist(a['C'], b['N']) > cutoff:
            segs.append([])
        segs[-1].append(b['name'])
    return collections.Counter(' '.join(x) for x in segs)


def bb_rmsd(path):
    """Backbone RMSD rows of CG2AT's structure_quality.dat: chain, de novo, aligned. A row CG2AT left incomplete (no
    aligned value when it wrote no aligned structure) is kept with the missing values as None, not read as a crash."""
    out = []
    for line in open(path, errors='replace'):
        if not re.match(r'\s+\d+\s', line):
            continue
        x = line.split()
        vals = []
        for v in x[1:3]:
            try:
                vals.append(float(v))
            except ValueError:
                vals.append(None)
        vals += [None] * (2 - len(vals))
        out.append({'chain': x[0], 'de_novo': vals[0], 'aligned': vals[1]})
    return out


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
        # the same bonded segments in and out, in any order: a chain reordered by CCD2MD is the same protein;
        # segments joined (bonded across missing residues) or split are not
        sa, sb = segments(os.path.join(wd, f'{pid}-prepared.pdb')), segments(final)
        r['segments_in'], r['segments_out'] = sum(sa.values()), sum(sb.values())
        r['sequence_identical'] = sa == sb
        r['chain_order_kept'] = a == b
        names = collections.Counter(l[17:21].strip() for l in open(final) if l.startswith(('ATOM  ', 'HETATM')))
        r['lipid_atoms'] = sum(v for k, v in names.items() if k in LIPIDS)
        r['water_atoms'] = sum(v for k, v in names.items() if k in WATER)
        r['chain_breaks_out'] = chain_breaks(final)
        if not r['sequence_identical']:
            if sorted(a) != sorted(b):
                problems.append('protein sequence differs from input')
            elif r['segments_out'] < r['segments_in']:
                # residues missing from the input must stay a chain break, never be bonded across
                problems.append(f"gap bonded across missing residues ({r['segments_in']} segments in, {r['segments_out']} out)")
            else:
                problems.append(f"segments differ from input ({r['segments_in']} in, {r['segments_out']} out)")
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
        r['bb_rmsd'] = bb_rmsd(q)
    cc = os.path.join(wd, 'crosscheck.json')   # beta-barrels (tools/memprotmd-systems/crosscheck.py)
    if os.path.exists(cc):
        r['crosscheck'] = json.load(open(cc))
        if not r['crosscheck']['ok']:
            problems.append(f"barrel not upright in the membrane ({r['crosscheck']['crossings']} crossings, fewer than {r['crosscheck']['min_crossings']})")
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
