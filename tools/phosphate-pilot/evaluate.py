#!/usr/bin/env python3
"""Compare MemPrO/MemPrOD predictions of the annular phosphates with a MemProtMD simulation.

Prediction (MemPrO frame): the oriented CG protein, MemPrOD's phosphate surfaces (Deformations.pdb, DUM beads,
upper and lower) and MemPrOD's head-group contact score per bead (HeadGroup_contacts.pdb, B-factor).
Simulation: MemProtMD's per-residue contact fractions (by_resid_postprocess.csv; Phosphate bead, leaflets a and
b) and one or more final CG frames (cg.pdb, cg-2.pdb), superposed on the oriented protein by its BB beads.

1. Residues: how well each score ranks the residues by the fraction of frames they touch a phosphate.
   memprod  MemPrOD's head-group contact score (max over the residue's beads)
   deformed distance of the residue's beads to MemPrOD's phosphate surfaces, times bead exposure
   flat     the same with flat surfaces at MemPrO's far-field heights (no deformation)
2. Heights: simulated PO4 beads within ANNULUS of the protein, against MemPrOD's surface at the same x, y
   (deformed) and against flat far-field surfaces (flat). Absolute heights include any error in MemPrO's
   orientation; relative heights (each leaflet's far-field height subtracted, from the simulation and from the
   prediction) isolate the deformation.

Usage: evaluate.py ID ORIENTED.pdb DEFORMATIONS_DIR MD_TABLE.csv RESULT.json MD_FRAME.pdb [MD_FRAME.pdb ...]
"""
import csv
import difflib
import json
import math
import sys

import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import rankdata, spearmanr

ANNULUS = 10.0     # A from any protein bead: the first lipid shell
FAR_FIELD = 25.0   # A from any protein bead: bulk membrane
SIGMA = 5.0        # A; width of the surface-distance score
CONTACT = 0.5      # fraction of frames for a residue to count as a phosphate contact
AMINO = {'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO',
         'SER', 'THR', 'TRP', 'TYR', 'VAL'}
SAME = {'HSD': 'HIS', 'HSE': 'HIS', 'HSP': 'HIS', 'HIE': 'HIS', 'HID': 'HIS', 'CYX': 'CYS'}


def atoms(path, keep=lambda r: True):
    out = []
    for l in open(path):
        if l.startswith(('ATOM', 'HETATM')) and keep(l[17:21].strip()):
            out.append({'name': l[12:16].strip(), 'res': l[17:21].strip(), 'key': (l[21], l[22:27]),
                        'xyz': np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]),
                        'b': float(l[60:66]) if l[60:66].strip() else 0.0})
    return out


def residues(beads):
    """Consecutive beads with the same chain and residue number. Copies of a protein can repeat both (blank
    chain IDs, numbering restarting in each copy), so residues are runs, not keys."""
    out = []
    for a in beads:
        if out and out[-1][0]['key'] == a['key'] and out[-1][0]['res'] == a['res']:
            out[-1].append(a)
        else:
            out.append([a])
    return out


def segment_pairs(names_pr, names_md, rows):
    """Pair table rows with predicted residues by finding each run of consecutive author numbering in the table
    as an exact run of residue names in the prediction (first unused occurrence), whatever the order."""
    segs, start = [], 0
    for j in range(1, len(rows) + 1):
        if j == len(rows) or rows[j]['chainID'] != rows[j - 1]['chainID'] or \
                not (rows[j]['resSeq'].lstrip('-').isdigit() and rows[j - 1]['resSeq'].lstrip('-').isdigit()) or \
                int(rows[j]['resSeq']) != int(rows[j - 1]['resSeq']) + 1:
            segs.append((start, j))
            start = j
    used = np.zeros(len(names_pr), bool)
    pairs = []
    for a, b in sorted(segs, key=lambda x: x[0] - x[1]):   # longest first
        n = b - a
        target = names_md[a:b]
        for i in range(len(names_pr) - n + 1):
            if not used[i:i + n].any() and names_pr[i:i + n] == target:
                used[i:i + n] = True
                pairs += [(i + k, a + k) for k in range(n)]
                break
    return sorted(pairs)


def auroc(score, truth):
    pos, neg = score[truth], score[~truth]
    if len(pos) == 0 or len(neg) == 0:
        return None
    r = rankdata(np.concatenate([pos, neg]))
    return float((r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))


def kabsch(p, q):
    """Rotation r and translation t with p @ r + t ~ q."""
    pc, qc = p.mean(0), q.mean(0)
    u, _, vt = np.linalg.svd((p - pc).T @ (q - qc))
    d = np.sign(np.linalg.det(u @ vt))
    r = u @ np.diag([1, 1, d]) @ vt
    return r, qc - pc @ r


def rmse(a):
    a = np.asarray(a, float)
    return float(np.sqrt(np.mean(a ** 2))) if len(a) else None


def main(pid, oriented, deform, table, out, *frames):
    result = {'id': pid, 'problems': []}
    prot = [a for a in atoms(oriented) if a['res'] not in ('DUM', 'PGL')]
    pres = residues(prot)
    tree = cKDTree(np.array([a['xyz'] for a in prot]))

    # predicted phosphate surfaces, as nearest-neighbour lookups in x, y
    dum = np.array([a['xyz'] for a in atoms(deform + '/Deformations.pdb', lambda r: r == 'DUM')])
    # midplane between the two leaflets (the leaflets need not hold the same number of beads)
    mid = dum[:, 2].mean()
    for _ in range(5):
        mid = (np.median(dum[dum[:, 2] > mid, 2]) + np.median(dum[dum[:, 2] <= mid, 2])) / 2
    surf = {}
    for name, sel in (('upper', dum[:, 2] > mid), ('lower', dum[:, 2] <= mid)):
        pts = dum[sel]
        far = tree.query(pts)[0] > FAR_FIELD
        surf[name] = {'tree': cKDTree(pts[:, :2]), 'z': pts[:, 2],
                      'far': float(np.median(pts[far, 2])) if far.any() else float(np.median(pts[:, 2]))}
    result['predicted_far_field_z'] = {k: round(v['far'], 2) for k, v in surf.items()}

    def surface_z(xy, leaflet):
        return surf[leaflet]['z'][surf[leaflet]['tree'].query(xy)[1]]

    # --- 1. residues
    rows = list(csv.DictReader(open(table)))
    phos = [c for c in rows[0] if 'bead=Phosphate' in c]
    truth = np.array([max(float(r[c] or 0) for c in phos) for r in rows])
    names_md = [SAME.get(r['resName'], r['resName']) for r in rows]
    names_pr = [SAME.get(r[0]['res'], r[0]['res']) for r in pres]
    # MemProtMD's table need not list the residues in ready.pdb's order (6C08): pair them by aligning the two
    # sequences. Identical copies of a chain may pair with each other's rows; their contacts are alike.
    sm = difflib.SequenceMatcher(None, names_pr, names_md, autojunk=False)
    pairs = [(b.a + k, b.b + k) for b in sm.get_matching_blocks() for k in range(b.size)]
    seg_pairs = segment_pairs(names_pr, names_md, rows)
    if len(seg_pairs) > len(pairs):
        pairs = seg_pairs
    if len(pairs) < 0.9 * max(len(names_md), len(names_pr)):
        result['problems'].append(f'residues do not match the simulation ({len(names_pr)} predicted, '
                                  f'{len(names_md)} simulated, {len(pairs)} paired)')
    else:
        if len(pairs) < len(names_md) or len(pairs) < len(names_pr) or any(i != j for i, j in pairs):
            result['residue_pairing'] = {'predicted': len(names_pr), 'simulated': len(names_md), 'paired': len(pairs),
                                         'in_order': sum(i == j for i, j in pairs)}
        hres = residues([a for a in atoms(deform + '/HeadGroup_contacts.pdb') if a['res'] not in ('DUM', 'PGL')])
        if len(hres) != len(pres):
            result['problems'].append(f'HeadGroup_contacts.pdb has {len(hres)} residues, oriented protein {len(pres)}')
        head = [[a['b'] for a in r] for r in hres] if len(hres) == len(pres) else [[0.0]] * len(pres)
        allxyz = np.array([a['xyz'] for a in prot])
        counts = np.array([len(tree.query_ball_point(x, 8.0)) for x in allxyz])
        ref = np.percentile(counts, 95)
        expo = {id(a): max(0.0, 1 - c / ref) for a, c in zip(prot, counts)}
        flat_z = {'upper': surf['upper']['far'], 'lower': surf['lower']['far']}
        s_memprod, s_def, s_flat = [], [], []
        for i, r in enumerate(pres):
            s_memprod.append(max(head[i] or [0.0]))
            best_d, best_f = 0.0, 0.0
            for a in r:
                for leaf in ('upper', 'lower'):
                    dz = a['xyz'][2] - surface_z(a['xyz'][:2], leaf)
                    best_d = max(best_d, math.exp(-dz * dz / (2 * SIGMA ** 2)) * expo[id(a)])
                    dz = a['xyz'][2] - flat_z[leaf]
                    best_f = max(best_f, math.exp(-dz * dz / (2 * SIGMA ** 2)) * expo[id(a)])
            s_def.append(best_d)
            s_flat.append(best_f)
        pi, mj = np.array([i for i, _ in pairs]), np.array([j for _, j in pairs])
        truth = truth[mj]
        s_memprod, s_def, s_flat = (list(np.array(x)[pi]) for x in (s_memprod, s_def, s_flat))
        contact = truth >= CONTACT
        res = {'residues': len(truth), 'contacts': int(contact.sum())}
        for name, s in (('memprod', s_memprod), ('deformed', s_def), ('flat', s_flat)):
            s = np.array(s)
            k = int(contact.sum())
            top = np.argsort(-s)[:k] if k else []
            res[name] = {'spearman': round(float(spearmanr(s, truth)[0]), 3),
                         'auroc': (lambda v: round(v, 3) if v is not None else None)(auroc(s, contact)),
                         'precision_at_k': round(float(contact[top].mean()), 3) if k else None}
        result['residues'] = res

    # --- 2. heights of the simulated phosphates
    bb_pred = np.array([a['xyz'] for a in prot if a['name'] == 'BB'])
    heights = {'abs_deformed': [], 'abs_flat': [], 'rel_deformed': [], 'rel_flat': [], 'n_annular': 0,
               'frames': 0, 'bb_rmsd': [], 'tilt_deg': [], 'far_field_error': []}
    for frame in frames:
        md = atoms(frame)
        # MemProtMD frames name protein beads by Martini bead type (BCQd, BHN0, ...): the backbone is the first
        # bead of each residue
        md_bb = np.array([r[0]['xyz'] for r in residues([a for a in md if SAME.get(a['res'], a['res']) in AMINO])])
        if len(md_bb) != len(bb_pred):
            result['problems'].append(f'{frame}: {len(md_bb)} BB beads, prediction has {len(bb_pred)}')
            continue
        rot, t = kabsch(md_bb, bb_pred)
        heights['bb_rmsd'].append(round(float(np.sqrt(np.mean(np.sum((md_bb @ rot + t - bb_pred) ** 2, 1)))), 2))
        po4 = np.array([a['xyz'] for a in md if a['name'] == 'PO4']) @ rot + t
        dist = tree.query(po4)[0]
        upper = po4[:, 2] > mid
        md_far, ok = {}, True
        for leaf, sel in (('upper', upper), ('lower', ~upper)):
            far = po4[sel & (dist > FAR_FIELD)]
            if len(far) < 10:
                ok = False
                break
            # simulated leaflet plane: z = ax + by + c, from the far-field phosphates
            a_, b_, c_ = np.linalg.lstsq(np.c_[far[:, :2], np.ones(len(far))], far[:, 2], rcond=None)[0]
            md_far[leaf] = (a_, b_, c_)
            heights['tilt_deg'].append(round(math.degrees(math.atan(math.hypot(a_, b_))), 1))
        if not ok:
            result['problems'].append(f'{frame}: too few far-field phosphates')
            continue
        heights['frames'] += 1
        for leaf, sel in (('upper', upper), ('lower', ~upper)):
            a_, b_, c_ = md_far[leaf]
            heights['far_field_error'].append(round(float(c_ - surf[leaf]['far']), 2))
            ann = po4[sel & (dist < ANNULUS)]
            heights['n_annular'] += len(ann)
            if not len(ann):
                continue
            pz = surface_z(ann[:, :2], leaf)
            md_plane = ann[:, 0] * a_ + ann[:, 1] * b_ + c_
            heights['abs_deformed'] += list(ann[:, 2] - pz)
            heights['abs_flat'] += list(ann[:, 2] - surf[leaf]['far'])
            heights['rel_deformed'] += list((ann[:, 2] - md_plane) - (pz - surf[leaf]['far']))
            heights['rel_flat'] += list(ann[:, 2] - md_plane)
    result['heights'] = {k: (round(rmse(v), 2) if isinstance(v, list) and k.startswith(('abs', 'rel')) and v
                             else (None if isinstance(v, list) and k.startswith(('abs', 'rel')) else v))
                         for k, v in heights.items()}
    json.dump(result, open(out, 'w'), indent=1)
    print(json.dumps(result))


if __name__ == '__main__':
    main(*sys.argv[1:6], *sys.argv[6:])
