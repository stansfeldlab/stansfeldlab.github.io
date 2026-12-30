#!/usr/bin/env python3
"""Which way up is a new entry's MemPrO pose, and turn it over if it is upside down.

MemPrO centres the membrane on z = 0 and, with -side auto, puts the cytoplasmic side (the periplasm, for an
outer-membrane protein) at -z. That rule is the charge of the loops either side, which is right about two thirds of
the time: measured against UniProt on the published entries, MemPrO's own call was right for 67% of 992 helical
proteins and 50% of 36 beta-barrels (data/orientation.json). The site therefore turns published entries over by
their UniProt topology, and this does the same before the build, so a new entry is built the right way up and needs
no turning over afterwards.

The evidence is the same as the site's (tools/memprotmd-orientation/orient.py), on the coarse-grained pose:

  uniprot   UniProt's topological domains (mempro.uniprot_side), scored against the heights of the residues that
            carry them. Accessions come from the deposited CIF (its _struct_ref records). The call is taken when at
            least MIN_DOMAINS domains were scored, they all agree or all conflict, and either the chains they were
            scored on hold at least MIN_COVERAGE of the residues inside the membrane, or at least
            UNANIMOUS_DOMAINS domains were scored. The coverage rule keeps a small partner subunit from
            deciding for the protein it binds; the second way in is for a large complex, where most chains
            carry no topology annotation at all and coverage stays low however good the evidence is. On the
            79 poses of 2026-12-23, coverage alone left 30 entries to MemPrO: about thirty copies of one
            complex, each scoring 12 domains one way and none the other. 9URA scored 12 the other way from
            its siblings, with MemPrO's own rules agreeing that it was upside down.
  rules     otherwise MemPrO's own decision, which the pose already follows: the pose is kept.

Writes OUT.json: {side_evidence, flip, reason, ...}; with --apply, writes the pose with the protein turned 180
degrees about x where flip is true (as MemPrO's -flip does), leaving the membrane beads where they are. A curved
membrane (MemPrO -c) is turned over with the protein, and --info-out writes its info with the curvatures negated.

Usage: sidedness.py ENTRY.cif ORIENTED.pdb[.gz] INFO.txt OUT.json [--apply ORIENTED_OUT.pdb] [--info-out INFO_OUT.txt]
"""
import argparse
import gzip
import json
import os
import sys

import numpy as np
from mempro import uniprot_side
from mempro.MemPrO import membrane_side
from mempro.topology import AA_RESNAMES as AA

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import curved  # noqa: E402

MIN_DOMAINS = 2
MIN_COVERAGE = 0.5
UNANIMOUS_DOMAINS = 8
LIGAND_DOMAIN = 'Neurotransmitter-gated ion-channel ligand-binding'
LIGAND_RESIDUES = 60   # of it matched, at least, with their median outside the membrane
BREAK = 4.3      # A between neighbouring backbone beads: a new chain or a gap


def read_beads(path):
    """The protein's backbone beads: (residue names, coordinates, chain IDs, residue numbers)."""
    names, xyz, chains, nums = [], [], [], []
    with (gzip.open if path.endswith('.gz') else open)(path, 'rt') as handle:
        for line in handle:
            if line.startswith(('ATOM', 'HETATM')) and line[12:16].strip() == 'BB' and line[17:20] != 'DUM':
                names.append(line[17:20])
                xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                chains.append(line[21])
                nums.append(int(line[22:26]))
    if not xyz:
        raise ValueError(f'{path}: no protein backbone beads')
    return names, np.array(xyz), chains, nums


def half_thickness(info):
    for line in open(info):
        if line.startswith('(Inner) Membrane Thickness'):
            return float(line.split(':')[1].split()[0]) / 2
    raise ValueError(f'{info}: no membrane thickness')


def pieces(xyz):
    """Index ranges of the backbone between gaps: the chains, however they are numbered."""
    out, start = [], 0
    for i in range(1, len(xyz)):
        if np.linalg.norm(xyz[i] - xyz[i - 1]) > BREAK:
            out.append((start, i))
            start = i
    out.append((start, len(xyz)))
    return out


def ligand_domain(chains, records):
    """(residues, median height) of the Cys-loop receptors' ligand-binding domain, over all chains. UniProt names the
    domain even where it gives no topology (Alka, DEG-3/DES-2, RDL, ELIC), and it is always outside the cell."""
    z = [h for c in chains for f in records[c['accession']].get('features', [])
         if f.get('type') == 'Domain' and str(f.get('description', '')).startswith(LIGAND_DOMAIN)
         for p, h in c['depths'].items()
         if (f['location']['start'].get('value') or 0) <= p <= (f['location']['end'].get('value') or 0)]
    return len(z), round(float(np.median(z)), 1) if z else None


def uniprot_call(names, xyz, records, half, heights=None):
    """({accession: ..., domains}, counts): UniProt's topology scored over the chains found in the backbone, as
    orient.py does it. Consecutive pieces matched to the same entry at increasing positions are one chain."""
    heights = xyz[:, 2] if heights is None else heights
    residues = [(AA.get(n, 'X'), round(float(z), 3)) for n, z in zip(names, heights)]
    inside = sum(abs(z) < half for _, z in residues)
    chains = []
    for a, b in pieces(xyz):
        found = {}
        for key, data in records.items():
            depths = uniprot_side.map_depths(residues[a:b], data['sequence']['value'])
            if depths:
                found[key] = depths
        if len(found) != 1:
            continue                     # a short, unmatched or ambiguous piece: no evidence
        key, depths = next(iter(found.items()))
        tm = sum(abs(z) < half for _, z in residues[a:b])
        if chains and chains[-1]['accession'] == key and min(depths) > chains[-1]['last']:
            chains[-1]['depths'].update(depths)
            chains[-1]['tm'] += tm
        else:
            chains.append({'accession': key, 'depths': dict(depths), 'tm': tm})
        chains[-1]['last'] = max(depths)
    out, rows, scored = [], [], 0
    for c in chains:
        r = uniprot_side.score(records[c['accession']], c['depths'])
        rows += r
        if any(x['result'] in ('agree', 'conflict') for x in r):
            scored += c['tm']
        out.append({'accession': c['accession'], 'mapped': len(c['depths']),
                    'domains': [{'label': x['feature'].get('description'), 'expected_sign': x['expected_sign'],
                                 'median_z': x['median_z'], 'result': x['result']} for x in r]})
    counts = {k: sum(x['result'] == k for x in rows) for k in ('agree', 'conflict', 'excluded')}
    counts['membrane_coverage'] = round(scored / inside, 2) if inside else 0.0
    counts['ligand_domain'] = ligand_domain(chains, records)
    return out, counts


def decide(cif, oriented, info):
    names, xyz, chains, nums = read_beads(oriented)
    half = half_thickness(info)
    curvature = curved.curvature(info)
    level = curved.flattened(xyz, curvature)         # heights above a curved membrane as z
    record = {'half_thickness_A': half, 'residues': len(names)}

    records, warnings = {}, []
    try:
        keys = uniprot_side.discover(cif)
    except Exception as error:                              # an unreadable or reference-less CIF
        keys, warnings = [], [f'accessions: {error}']
    for key in keys:
        try:
            records[key] = uniprot_side.fetch(key)
        except Exception as error:                          # network, or an obsolete or merged accession
            warnings.append(f'{key}: {error}')
    scored, counts = ({}, {'agree': 0, 'conflict': 0, 'excluded': 0, 'membrane_coverage': 0.0})
    if records:
        scored, counts = uniprot_call(names, xyz, records, half, level[:, 2])
    record['uniprot'] = {'accessions': sorted(records), 'counts': counts, 'chains': scored, 'warnings': warnings}

    side, reasons, warning = membrane_side(level, ['BB'] * len(names), names, nums, chains, half)
    record['rules'] = {'side': int(side), 'reasons': reasons, 'warning': warning}

    agree, conflict, cover = counts['agree'], counts['conflict'], counts['membrane_coverage']
    total = agree + conflict
    if total >= MIN_DOMAINS and not (agree and conflict) and (cover >= MIN_COVERAGE or total >= UNANIMOUS_DOMAINS):
        flip = bool(conflict)
        how = ('' if cover >= MIN_COVERAGE else
               f', under the usual {MIN_COVERAGE:.0%}, but all {total} domains agree with one another')
        record.update(flip=flip, side_evidence='uniprot',
                      reason=f'UniProt topology: {agree} domain(s) agree with the pose, {conflict} conflict; the '
                             f'scored chains hold {cover:.0%} of the residues within the membrane{how}')
        if side and not warning and (side < 0) != flip:
            record['review'] = "MemPrO's rules decide the other way: " + '; '.join(reasons)
        return record
    n, height = counts.get('ligand_domain', (0, None))
    if n >= LIGAND_RESIDUES and abs(height) > half:         # as orient.py decides it
        record.update(flip=height < 0, side_evidence='uniprot',
                      reason=f'ligand-binding domain of a Cys-loop receptor ({n} residues) at {height} A: it is outside the cell')
        return record
    why = ('UniProt domains disagree' if agree and conflict else
           f'UniProt covers {cover:.0%} of the residues within the membrane' if total >= MIN_DOMAINS else
           'no UniProt topology for these chains')
    record.update(flip=False, side_evidence='rules',
                  reason=f"{why}; MemPrO's own call is kept ({'; '.join(reasons) or warning or 'no decision'})")
    return record


def turn_over(oriented, out, bent=False):
    """The pose with the protein turned 180 degrees about x, as MemPrO's -flip does; the beads of a flat membrane
    stay, and those of a curved one turn with it."""
    with (gzip.open if oriented.endswith('.gz') else open)(oriented, 'rt') as handle, open(out, 'w') as write:
        for line in handle:
            if line.startswith(('ATOM', 'HETATM')) and (bent or line[17:20] != 'DUM'):
                y, z = float(line[38:46]), float(line[46:54])
                line = '%s%8.3f%8.3f%s' % (line[:38], -y, -z, line[54:])
            elif line.startswith('REMARK   MEMPRO CURVATURE X Y'):          # MemPrOD reads it
                x, y = (0.0 - float(v) for v in line.split()[-2:])
                line = 'REMARK   MEMPRO CURVATURE X Y %10.6f %10.6f\n' % (x, y)
            write.write(line)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('cif')
    ap.add_argument('oriented')
    ap.add_argument('info')
    ap.add_argument('out')
    ap.add_argument('--apply', help='write the pose here, turned over if the evidence says so')
    ap.add_argument('--info-out', help="write MemPrO's info here, with the curvatures of a pose turned over negated")
    a = ap.parse_args()
    record = decide(a.cif, a.oriented, a.info)
    json.dump(record, open(a.out, 'w'), indent=1)
    if a.apply:
        if record['flip']:
            turn_over(a.oriented, a.apply, bent=any(curved.curvature(a.info)))
        else:
            with (gzip.open if a.oriented.endswith('.gz') else open)(a.oriented, 'rt') as f, open(a.apply, 'w') as w:
                w.write(f.read())
    if a.info_out:
        text = open(a.info).read()
        with open(a.info_out, 'w') as w:
            w.write(curved.turned_info(text) if record['flip'] else text)
    print(json.dumps({k: record[k] for k in ('flip', 'side_evidence', 'reason')}))


if __name__ == '__main__':
    main()
