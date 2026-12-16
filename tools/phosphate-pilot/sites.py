#!/usr/bin/env python3
"""Predict discrete annular phosphate sites and test them against MemProtMD frames.

Candidates: a 1 A grid on MemPrOD's deformed phosphate surfaces (both leaflets), 4-12 A from the nearest protein
bead. Score: residue-based attraction to the protein's side-chain beads, fixed in advance (not fitted):
Arg/Lys +1.0, Trp/Tyr +0.5, Ser/Thr/Asn/Gln/His +0.3, backbone of the first/last 3 residues of each segment
+0.3, Asp/Glu -0.7, each weighted exp(-d^2 / 2 SIGMA^2) and summed. Sites: greedy picks by score, at least PACK
apart, as many as the annulus area holds at DPPC's area per lipid.
Test: superpose each frame's protein on the oriented protein, take its phosphates 4-12 A from the protein, and
count how many lie within HIT of a predicted site (recall), against the same number of sites picked at random
from the candidates with the same packing (median of NULL draws).

Usage: sites.py ID ORIENTED.pdb DEFORMATIONS_DIR RESULT.json SITES.pdb MD_FRAME.pdb [MD_FRAME.pdb ...]
"""
import json
import os
import sys

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from evaluate import AMINO, SAME, atoms, kabsch, residues  # noqa: E402

INNER, OUTER = 4.0, 12.0   # A, annulus around the protein
SIGMA = 4.0                # A, reach of a residue's attraction
PACK = 8.0                 # A, closest approach of two phosphates
APL = 63.0                 # A^2, DPPC area per lipid (one phosphate per lipid per leaflet)
HIT = 4.0                  # A
NULL = 200
WEIGHT = {'ARG': 1.0, 'LYS': 1.0, 'TRP': 0.5, 'TYR': 0.5, 'SER': 0.3, 'THR': 0.3, 'ASN': 0.3, 'GLN': 0.3,
          'HIS': 0.3, 'ASP': -0.7, 'GLU': -0.7}


def pick(neighbours, order, k):
    """Greedy picks in order, skipping candidates within PACK of one already chosen (neighbours: lists from
    cKDTree.query_ball_point(points, PACK))."""
    blocked = np.zeros(len(neighbours), bool)
    chosen = []
    for i in order:
        if not blocked[i]:
            chosen.append(i)
            blocked[neighbours[i]] = True
            if len(chosen) == k:
                break
    return chosen


def main(pid, oriented, deform, out, sites_pdb, *frames):
    prot = [a for a in atoms(oriented) if a['res'] not in ('DUM', 'PGL')]
    pres = residues(prot)
    ptree = cKDTree(np.array([a['xyz'] for a in prot]))

    # attracting/repelling beads: side chains by residue type, backbone at segment ends
    src, w = [], []
    ends = set()
    for i, r in enumerate(pres):
        bb = [a for a in r if a['name'] == 'BB']
        prev = pres[i - 1][0] if i else None
        if not bb:
            continue
        if prev is None or np.linalg.norm(pres[i - 1][0]['xyz'] - bb[0]['xyz']) > 4.5:
            ends.update(range(i, min(i + 3, len(pres))))
            ends.update(range(max(i - 3, 0), i))
    ends.update(range(max(len(pres) - 3, 0), len(pres)))
    for i, r in enumerate(pres):
        name = SAME.get(r[0]['res'], r[0]['res'])
        side = [a for a in r if a['name'] != 'BB']
        if name in WEIGHT and side:
            src.append(side[-1]['xyz'])
            w.append(WEIGHT[name])
        if i in ends:
            src.append(r[0]['xyz'])
            w.append(0.3)
    src, w = np.array(src), np.array(w)

    dum = np.array([a['xyz'] for a in atoms(deform + '/Deformations.pdb', lambda r: r == 'DUM')])
    mid = dum[:, 2].mean()
    for _ in range(5):
        mid = (np.median(dum[dum[:, 2] > mid, 2]) + np.median(dum[dum[:, 2] <= mid, 2])) / 2
    pmin, pmax = ptree.data.min(0)[:2] - OUTER, ptree.data.max(0)[:2] + OUTER
    gx, gy = np.meshgrid(np.arange(pmin[0], pmax[0], 1.0), np.arange(pmin[1], pmax[1], 1.0))
    grid = np.c_[gx.ravel(), gy.ravel()]
    result = {'id': pid, 'leaflets': {}}
    sites_all, rng = [], np.random.default_rng(0)
    md = []
    bb_pred = np.array([r[0]['xyz'] for r in pres])
    for frame in frames:
        m = atoms(frame)
        mbb = np.array([r[0]['xyz'] for r in residues([a for a in m if SAME.get(a['res'], a['res']) in AMINO])])
        if len(mbb) != len(bb_pred):
            result.setdefault('problems', []).append(f'{frame}: {len(mbb)} residues, prediction {len(bb_pred)}')
            continue
        rot, t = kabsch(mbb, bb_pred)
        md.append(np.array([a['xyz'] for a in m if a['name'] == 'PO4']) @ rot + t)

    for leaf, sel in (('upper', dum[:, 2] > mid), ('lower', dum[:, 2] <= mid)):
        pts = dum[sel]
        z = pts[cKDTree(pts[:, :2]).query(grid)[1], 2]
        cand = np.c_[grid, z]
        d = ptree.query(cand)[0]
        cand = cand[(d >= INNER) & (d <= OUTER)]
        if not len(cand):
            continue
        score = np.zeros(len(cand))
        if len(src):
            near = cKDTree(src).sparse_distance_matrix(cKDTree(cand), 3 * SIGMA, output_type='coo_matrix')
            np.add.at(score, near.col, w[near.row] * np.exp(-near.data ** 2 / (2 * SIGMA ** 2)))
        k = max(1, int(round(len(cand) * 1.0 / APL)))
        neighbours = cKDTree(cand).query_ball_point(cand, PACK - 1e-6)
        chosen = pick(neighbours, np.argsort(-score), k)
        sites = cand[chosen]
        sites_all += [(leaf, s) for s in sites]
        nulls = [cand[pick(neighbours, rng.permutation(len(cand)), len(chosen))] for _ in range(NULL)]
        hits, nhits, n = 0, [0] * NULL, 0
        for po4 in md:
            side = po4[(po4[:, 2] > mid) == (leaf == 'upper')]
            dist = ptree.query(side)[0]
            ann = side[(dist >= INNER) & (dist <= OUTER)]
            n += len(ann)
            if not len(ann):
                continue
            hits += int((cKDTree(sites).query(ann)[0] <= HIT).sum())
            for j, s in enumerate(nulls):
                nhits[j] += int((cKDTree(s).query(ann)[0] <= HIT).sum())
        result['leaflets'][leaf] = {'sites': len(chosen), 'annular_phosphates': n,
                                    'recall': round(hits / n, 3) if n else None,
                                    'random_recall': round(float(np.median(nhits)) / n, 3) if n else None,
                                    'p_random_ge': round(float(np.mean(np.array(nhits) >= hits)), 3) if n else None}
    tot = {k: sum(v[k] for v in result['leaflets'].values()) for k in ('sites', 'annular_phosphates')}
    if tot['annular_phosphates']:
        h = sum((v['recall'] or 0) * v['annular_phosphates'] for v in result['leaflets'].values())
        r = sum((v['random_recall'] or 0) * v['annular_phosphates'] for v in result['leaflets'].values())
        tot.update({'recall': round(h / tot['annular_phosphates'], 3),
                    'random_recall': round(r / tot['annular_phosphates'], 3)})
    result['total'] = tot
    with open(sites_pdb, 'w') as f:
        for i, (leaf, s) in enumerate(sites_all, 1):
            f.write('HETATM%5d  PO4 PHS %s%4d    %8.3f%8.3f%8.3f  1.00  0.00\n'
                    % (i % 100000, 'U' if leaf == 'upper' else 'L', i % 10000, *s))
        f.write('END\n')
    json.dump(result, open(out, 'w'), indent=1)
    print(json.dumps(result))


if __name__ == '__main__':
    main(*sys.argv[1:6], *sys.argv[6:])
