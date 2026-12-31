#!/usr/bin/env python3
"""Build the slim Mol* files of an entry's systems in the PDB-first layout (tools/memprotmd-layout).

  mempro/web.pdb        the atomistic protein in MemPrO's frame (superposed on MemPrO's oriented coarse-grained
                        backbone, as Mol* draws no cartoon from beads) and the two membrane planes as DUM beads (the
                        two surfaces of a curved membrane, MemPrO -c; four planes for two membranes, -dm)
  memprod/web.pdb       the same protein and MemPrOD's phosphate surfaces (DUM, one residue per bead, chain M);
  memprod/web-deformation.json
                        per bead: the change in local leaflet height from the far field, mapped to 0-1
                        (0.5 = none, 0 = DEFORM_RANGE A thinner, 1 = DEFORM_RANGE A thicker)
  ccd2md/dppc/web.pdb   the CCD2MD system without water and ions (protein and lipids)
  ccd2md/physiological/web.pdb
                        the same for the physiological build (--physiological), with its preset, leaflet
                        compositions, composition source and localisation evidence (--assignment, from
                        physiological.py) and the lipids built in each leaflet in its metadata

Every file is superposed on the MemProtMD snapshot the website shows (CA atoms) and its protein numbered 1..N with
the snapshot's chains, so the snapshot's secondary structure, contacts, experimental overlay and binding sites
apply to every system and the views can be compared in place.

Residues are paired by position when both hold the same residues in the same order and fit well. Otherwise they are
paired by sequence (pair()): the chains of the prepared input, MemPrO's beads, the snapshot and CCD2MD's system are
not always in the same order, and an old snapshot may have chains wrapped across the periodic box. Each bonded
segment is found in the other's sequence, and where a segment occurs more than once (identical chains) the copy
nearest in space is taken; the superposition then leaves out residues more than OUTLIER A away (a wrapped chain),
reported as the core.

Each dataset's metadata.json follows layout.py and adds "viewer" (the file Mol* loads, and its colours). Statuses
are 'staged': the website shows them only in preview. Nothing is uploaded.

Usage: web_views.py ID OUT_ROOT --prepared P.pdb --oriented O.pdb --info info_rank_1.txt --deformations D.pdb
                    --system SYSTEM.pdb --reference web_vis.pdb [--software key=version ...]
                    [--physiological SYSTEM.pdb --assignment physio.json [--physio-software key=version ...]]
"""
import argparse
import hashlib
import json
import os
import re
import sys

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'memprotmd-layout'))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'memprotmd-weekly'))
import layout  # noqa: E402
import curved  # noqa: E402

ONE = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'CYX': 'C', 'GLN': 'Q', 'GLU': 'E', 'GLY': 'G',
       'ILE': 'I', 'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W',
       'TYR': 'Y', 'VAL': 'V'}
POSITION_OK = 2.0    # A: pairing by position is kept when it fits at least this well
BREAK = 4.6          # A: consecutive CA atoms (or BB beads) further apart than this start a new segment
OUTLIER = 4.0        # A: residues further than this from their partner after the fit are left out of it
DEFORM_RANGE = 8.0   # A, the end of the colour scale either way
GRID = 6.0           # A, spacing of the drawn membrane planes
MARGIN = 15.0        # A beyond the protein
HIS = {'HIS', 'HSD', 'HSE', 'HSP', 'HIE', 'HID', 'HIP', 'HISA', 'HISB', 'HISH', 'HISD', 'HISE'}
AMINO = {'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'HSD', 'HSE', 'HSP', 'HIE', 'HID', 'HIP',
         'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL', 'CYX', 'ACE', 'NME'}
SOLVENT = {'SOL', 'HOH', 'WAT', 'TIP3', 'TIP', 'W', 'PW', 'NA', 'CL', 'K', 'CA', 'MG', 'ZN', 'NA+', 'CL-', 'ION', 'SOD',
           'CLA', 'POT', 'CAL'}


def atoms(path):
    for l in open(path):
        if l.startswith(('ATOM  ', 'HETATM')):
            yield l


def xyz(l):
    return np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])


def kabsch(p, q):
    pc, qc = p.mean(0), q.mean(0)
    u, _, vt = np.linalg.svd((p - pc).T @ (q - qc))
    d = np.sign(np.linalg.det(u @ vt))
    r = u @ np.diag([1, 1, d]) @ vt
    return r, qc - pc @ r


def fit(p, q, keep=None):
    """Superpose p on q (on the rows in keep, if given): (r, t, rmsd over all rows, rmsd over keep)."""
    k = slice(None) if keep is None else keep
    r, t = kabsch(p[k], q[k])
    d = np.sqrt(np.sum((p @ r + t - q) ** 2, 1))
    return r, t, float(np.sqrt(np.mean(d ** 2))), float(np.sqrt(np.mean(d[k] ** 2))), d


def robust_fit(p, q):
    """Superpose p on q leaving out pairs more than OUTLIER A apart (refitted until stable). Returns
    (r, t, report): rmsd over all pairs, rmsd and fraction of the core used for the fit."""
    keep = np.ones(len(p), bool)
    for _ in range(10):
        r, t, full, core, d = fit(p, q, keep)
        new = d <= max(OUTLIER, 3 * float(np.median(d)))
        if new.sum() < max(3, len(p) // 4) or (new == keep).all():
            break
        keep = new
    r, t, full, core, d = fit(p, q, keep)
    return r, t, {'rmsd': round(full, 2), 'core_rmsd': round(core, 2), 'core_fraction': round(float(keep.mean()), 3)}


def segments(xyzs, chains):
    out = [[0]]
    for i in range(1, len(xyzs)):
        if chains[i] != chains[i - 1] or np.linalg.norm(xyzs[i] - xyzs[i - 1]) > BREAK:
            out.append([i])
        else:
            out[-1].append(i)
    return out


def pair(a, b, what):
    """Pair residues a with residues b, each (names, xyz, chains) in file order. Returns (order, report):
    order[i] is the index in b of a's residue i. By position where the names agree and it fits within POSITION_OK;
    otherwise by sequence, segment by segment."""
    an, ax, ac = a
    bn, bx, bc = b
    if len(an) != len(bn):
        raise ValueError(f'{what}: {len(an)} residues, against {len(bn)}')
    seq = lambda names: ''.join(ONE.get('HIS' if n in HIS else n, 'X') for n in names)  # noqa: E731
    sa, sb = seq(an), seq(bn)
    if sa == sb:
        r, t, rep_ = robust_fit(ax, bx)
        if rep_['rmsd'] <= POSITION_OK:
            return list(range(len(an))), dict(rep_, pairing='position')
    segs = segments(ax, ac)
    cand = []
    for sg in segs:
        q = ''.join(sa[i] for i in sg)
        cand.append([m.start() for m in re.finditer('(?=' + re.escape(q) + ')', sb)])
        if not cand[-1]:
            raise ValueError(f'{what}: segment {q[:20]}... ({len(q)} residues) is not in the other sequence')
    best = None
    # anchor on a few of the longest, least ambiguous segments in turn: one may be misplaced (wrapped across the box)
    anchors = sorted(range(len(segs)), key=lambda k: (len(cand[k]), -len(segs[k])))[:3]
    for first, c0 in [(f, c) for f in anchors for c in cand[f][:50]]:
        sg = segs[first]
        r, t = kabsch(ax[sg], bx[c0:c0 + len(sg)]) if len(sg) >= 3 else (np.eye(3), np.zeros(3))
        x = ax @ r + t
        start, used = {first: c0}, np.zeros(len(bn), bool)
        used[c0:c0 + len(sg)] = True
        for k in sorted(range(len(segs)), key=lambda k: -len(segs[k])):
            if k in start:
                continue
            n = len(segs[k])
            free = [c for c in cand[k] if not used[c:c + n].any()]
            if not free:
                break
            c = min(free, key=lambda c: float(np.median(np.linalg.norm(x[segs[k]] - bx[c:c + n], axis=1))))
            start[k] = c
            used[c:c + n] = True
        if len(start) != len(segs) or not used.all():
            continue
        order = [start[k] + j for k, sg in enumerate(segs) for j in range(len(sg))]
        idx = [i for sg in segs for i in sg]
        o = [0] * len(an)
        for i, j in zip(idx, order):
            o[i] = j
        _, _, rep_ = robust_fit(ax, bx[o])
        score = (rep_['core_fraction'], -rep_['core_rmsd'])
        if best is None or score > best[0]:
            best = (score, o, rep_)
    if best is None:
        raise ValueError(f'{what}: the {len(segs)} segments could not be paired one to one by sequence')
    return best[1], dict(best[2], pairing='sequence', segments=len(segs))


def line(serial, name, resn, chain, resi, p, b=0.0, het=True):
    return '%-6s%5d %-4s %-4s%s%4d    %8.3f%8.3f%8.3f  1.00%6.2f\n' % (
        'HETATM' if het else 'ATOM', serial % 100000, name if len(name) == 4 else ' ' + name, resn, chain, resi % 10000,
        p[0], p[1], p[2], b)


def protein_in_mempro_frame(prepared, oriented):
    """Atomistic protein lines moved onto MemPrO's frame by superposing CA atoms on the BB beads."""
    lines = list(atoms(prepared))
    ca, key = [], None
    for l in lines:
        if l[12:16].strip() == 'CA' and (l[21], l[22:27]) != key:
            key = (l[21], l[22:27])
            ca.append((l[17:21].strip(), xyz(l), l[21]))
    # MemPrO marks the membrane with DUM beads that are also named BB: protein beads only
    bb = [(l[17:21].strip(), xyz(l), l[21]) for l in atoms(oriented) if l[12:16].strip() == 'BB' and l[17:21].strip() != 'DUM']
    if len(ca) != len(bb):
        raise ValueError(f'{len(ca)} CA atoms in {prepared}, {len(bb)} BB beads in {oriented}')
    a = ([n for n, _, _ in ca], np.array([p for _, p, _ in ca]), [c for _, _, c in ca])
    b = ([n for n, _, _ in bb], np.array([p for _, p, _ in bb]), [c for _, _, c in bb])
    order, how = pair(a, b, 'MemPrO beads')
    r, t, rep_ = robust_fit(a[1], b[1][order])
    rmsd = rep_['rmsd']
    out = []
    for l in lines:
        p = xyz(l) @ r + t
        # blank chain IDs: give the protein chain A, as the website does for the snapshot
        ch = l[21] if l[21].strip() else 'A'
        out.append(l[:21] + ch + l[22:30] + '%8.3f%8.3f%8.3f' % tuple(p) + l[54:])
    return out, rmsd, np.array([xyz(l) for l in out]), how


def residues_ca(lines):
    """CA coordinates and chain ID of each protein residue, in file order."""
    c, ch, _ = residues(lines)
    return c, ch


def residues(lines):
    """(CA coordinates, chain IDs, residue names) of the protein residues, in file order."""
    out, key = [], None
    for l in lines:
        if l[17:21].strip() in AMINO and l[12:16].strip() == 'CA' and (l[21], l[22:27]) != key:
            key = (l[21], l[22:27])
            out.append((xyz(l), l[21], l[17:21].strip()))
    return np.array([c for c, _, _ in out]), [ch for _, ch, _ in out], [n for _, _, n in out]


def moved(lines, r, t):
    return [l[:30] + '%8.3f%8.3f%8.3f' % tuple(xyz(l) @ r + t) + l[54:] for l in lines]


def like_snapshot(lines, chains, order=None):
    """Number the protein residues as the website numbers the snapshot (1..N) and give them the snapshot's chain IDs
    (A where it has none): residue i becomes the snapshot's residue order[i] (by default i). Other residues are left
    as they are."""
    out, key, i = [], None, 0
    for l in lines:
        if l[17:21].strip() in AMINO:
            if (l[21], l[22:27]) != key:
                key = (l[21], l[22:27])
                i += 1
            j = order[i - 1] if order is not None and i <= len(order) else i - 1
            ch = chains[j] if j < len(chains) and chains[j].strip() else 'A'
            l = l[:21] + ch + '%4d ' % ((j + 1) % 10000) + l[27:]
        out.append(l)
    if i != len(chains):
        raise ValueError(f'{i} protein residues, the snapshot has {len(chains)}')
    return out


def snapshot_as_prepared(ref_lines, prepared):
    """The snapshot's protein lines without the residues preparation removed (prepare.json beside the
    prepared input). The snapshot and the MemProtMD ready.pdb kept beside it (ID-ready.pdb) hold the same
    residues in the same order, though not always the same numbering (8DEV: ready.pdb restarts in each
    chain, the snapshot runs 1-3125), so they are paired by position, checking every residue name; a
    snapshot residue is dropped where its ready.pdb residue is not in the prepared input. Returns the lines
    and the dropped residues as the snapshot numbers them."""
    folder = os.path.dirname(prepared)
    rep = os.path.join(folder, 'prepare.json')
    record = json.load(open(rep)) if os.path.exists(rep) else {}
    removed = sum(len(e['sequence'].split()) for e in record.get('entities_removed', [])) + \
        len(record.get('single_residues_removed', []))
    if not removed:
        return ref_lines, []
    ready = [f for f in os.listdir(folder) if f.endswith('-ready.pdb')]
    if len(ready) != 1:
        raise ValueError(f'snapshot: {removed} residues were removed in preparation and there is no ready.pdb '
                         f'in {folder} to match the snapshot against')

    def order(lines):
        out, key = [], None
        for l in lines:
            if l[17:21].strip() in AMINO and l[12:16].strip() == 'CA' and (l[21], l[22:27]) != key:
                key = (l[21], l[22:27])
                out.append((key, 'HIS' if l[17:21].strip() in HIS else l[17:21].strip()))
        return out

    snap, rdy = order(ref_lines), order(list(atoms(os.path.join(folder, ready[0]))))
    if [n for _, n in snap] != [n for _, n in rdy]:
        raise ValueError(f'snapshot: {len(snap)} residues do not pair with the {len(rdy)} of {ready[0]}')
    built = {k for k, _ in order(list(atoms(prepared)))}
    skip = [s_k for (s_k, _), (r_k, _) in zip(snap, rdy) if r_k not in built]
    if len(skip) != removed or len(snap) - len(skip) != len(built):
        raise ValueError(f'snapshot: {len(skip)} residues not in the prepared input, {removed} removed in preparation')
    gone = set(skip)
    return [l for l in ref_lines if (l[21], l[22:27]) not in gone], [f'{c.strip()}{r.strip()}' for c, r in skip]


def onto_snapshot(lines, ref, what):
    """Pair LINES' protein residues with the snapshot's (REF: residues() of it) and superpose on the core of the pairs:
    (r, t, rmsd over all residues, order, report)."""
    ca, chains, names = residues(lines)
    order, how = pair((names, ca, chains), (ref[2], ref[0], ref[1]), what)
    r, t, rep_ = robust_fit(ca, ref[0][order])
    return r, t, rep_['rmsd'], order, dict(how, **rep_)


def box_of(path):
    """The orthorhombic box edges from CRYST1, or None (no CRYST1, or a triclinic box)."""
    for l in open(path):
        if l.startswith('CRYST1'):
            a, b, c, al, be, ga = (float(x) for x in l[6:54].split())
            return np.array([a, b, c]) if max(abs(al - 90), abs(be - 90), abs(ga - 90)) < 0.01 else None
    return None


def unwrap_protein(lines, box):
    """Move each protein segment by whole box edges next to the rest of the protein, as GROMACS writes each chain
    whole but may leave one in the next periodic image. Returns (lines, number of segments moved)."""
    if box is None:
        return lines, 0
    ca, ch, _ = residues(lines)
    if len(ca) < 2:
        return lines, 0
    segs = segments(ca, ch)
    seg_of = [0] * len(ca)          # by residue in file order: chain IDs and numbers can repeat between chains
    for k, sg in enumerate(segs):
        for i in sg:
            seg_of[i] = k
    shift = {}
    # start from the segment with the most neighbours where it is, so that the odd one out is what moves (the lipids
    # stay where they are)
    trees = [cKDTree(ca[sg]) for sg in segs]
    near = [sum(1 for j in range(len(segs)) if j != k and trees[k].query(ca[segs[j]])[0].min() < 8.0)
            for k in range(len(segs))]
    order = sorted(range(len(segs)), key=lambda k: (-near[k], -len(segs[k])))
    placed = ca[segs[order[0]]]
    shift[order[0]] = np.zeros(3)
    images = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]) * box
    rest = order[1:]
    while rest:
        tree = cKDTree(placed)
        best = None
        for k in rest:
            for v in images:
                d = float(tree.query(ca[segs[k]] + v)[0].min())
                if best is None or d < best[0]:
                    best = (d, k, v)
        _, k, v = best
        shift[k] = v
        placed = np.vstack([placed, ca[segs[k]] + v])
        rest.remove(k)
    moved_n = sum(1 for v in shift.values() if v.any())
    if not moved_n:
        return lines, 0
    out, key, i = [], None, -1
    for l in lines:
        if l[17:21].strip() in AMINO:
            if (l[21], l[22:27]) != key:
                key = (l[21], l[22:27])
                i += 1
            k = seg_of[min(i, len(seg_of) - 1)]
            if shift[k].any():
                p = xyz(l) + shift[k]
                l = l[:30] + '%8.3f%8.3f%8.3f' % tuple(p) + l[54:]
        out.append(l)
    return out, moved_n


def ccd2md_view(system, ref):
    """The system without water and ions, superposed on the snapshot: (lines, report, {lipid: atoms},
    {lipid: {'upper': n, 'lower': n}}). Leaflets by each lipid's centre against the lipids' median height along z,
    the membrane normal of the build, before superposition."""
    kept, lipids, removed, centres = [], {}, {}, {}
    for l in atoms(system):
        rn = l[17:21].strip()
        if rn.upper() in SOLVENT:
            removed[rn] = removed.get(rn, 0) + 1
            continue
        kept.append(l)
        if rn not in AMINO:
            lipids[rn] = lipids.get(rn, 0) + 1
            centres.setdefault((rn, l[21], l[22:27]), []).append(xyz(l)[2])
    mid = float(np.median([z for v in centres.values() for z in v])) if centres else 0.0
    leaflets = {}
    for (rn, _, _), zs in centres.items():
        side = 'upper' if np.mean(zs) > mid else 'lower'
        leaflets.setdefault(rn, {'upper': 0, 'lower': 0})[side] += 1
    kept, unwrapped = unwrap_protein(kept, box_of(system))
    r, t, rmsd, order, fitrep = onto_snapshot(kept, ref, 'CCD2MD system')
    if unwrapped:
        fitrep['segments_moved_by_box_edges'] = unwrapped
    kept = like_snapshot(moved(kept, r, t), ref[1], order)
    report = {'ca_rmsd_to_snapshot': rmsd, 'snapshot_fit': fitrep, 'atoms': len(kept), 'removed_atoms': removed,
              'lipid_molecules': leaflets}
    return kept, report, lipids, leaflets


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        f.write(text)


def digest(path):
    raw = open(path, 'rb').read()
    return {'path': None, 'bytes': len(raw), 'sha256': hashlib.sha256(raw).hexdigest()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('id')
    ap.add_argument('out')
    ap.add_argument('--prepared', required=True)
    ap.add_argument('--oriented', required=True)
    ap.add_argument('--info', required=True)
    ap.add_argument('--deformations', required=True)
    ap.add_argument('--system', required=True)
    ap.add_argument('--reference', help="the MemProtMD snapshot the website shows (web_vis.pdb); without one, the "
                                        "prepared protein in MemPrO's frame")
    ap.add_argument('--software', action='append', default=[])
    ap.add_argument('--physiological', help='the CCD2MD system built with the physiological preset')
    ap.add_argument('--assignment', help="physiological.py's output (a list of entries, or one entry)")
    ap.add_argument('--physio-software', action='append', default=[],
                    help='key=version for the physiological build, where it differs from --software')
    a = ap.parse_args()
    if bool(a.physiological) != bool(a.assignment):
        ap.error('--physiological and --assignment go together')
    key = layout.canonical(a.id)
    entry = os.path.join(a.out, 'pdb', key)
    physio = None
    if a.assignment:
        found = json.load(open(a.assignment))
        found = [x for x in (found if isinstance(found, list) else [found]) if x.get('entry') == key]
        if len(found) != 1 or found[0].get('status') != 'assigned':
            raise ValueError(f'{a.assignment}: no assigned physiological preset for {key}')
        physio = found[0]
    software = dict(s.split('=', 1) for s in a.software)
    views, report = build_views(key, entry, a.prepared, a.oriented, a.info, a.deformations, a.system, a.reference,
                                a.physiological, physio)
    docs = layout.documents(key, None)
    for name, viewer in views.items():
        meta = docs[name + '/metadata.json']
        files = []
        for rel in viewer_files(viewer):
            d = digest(os.path.join(entry, name, rel))
            d['path'] = rel
            files.append(d)
        meta.update(status='staged', files=files, viewer=viewer, software=software)
        if name == 'ccd2md/physiological':
            meta['software'] = {**software, **dict(s.split('=', 1) for s in a.physio_software)}
            meta['membrane'] = physio_membrane(physio, report)
        docs['metadata.json']['datasets'][name]['status'] = 'staged'
    # the layout's directories, empty ones included, as layout.py init makes them
    os.makedirs(os.path.join(entry, 'input'), exist_ok=True)
    for name, (_, _, dirs) in layout.DATASETS.items():
        for sub in [''] + dirs:
            os.makedirs(os.path.join(entry, name, sub), exist_ok=True)
    for rel, doc in docs.items():
        write(os.path.join(entry, rel), json.dumps(doc, indent=2) + '\n')
    print(json.dumps(report))


def viewer_files(viewer):
    return [viewer['path']] + ([viewer['colour']] if 'colour' in viewer else [])


def physio_membrane(physio, report):
    return {'preset': physio['preset'], 'leaflets': {'upper': physio['upper'], 'lower': physio['lower']},
            'composition_source': physio['source'], 'localisation_evidence': physio['evidence'],
            'assignment_reason': physio['reason'],
            'built_lipids': report['ccd2md_physiological']['lipid_molecules']}


def build_views(key, entry, prepared, oriented, info, deformations, system, reference, physiological=None,
                physio=None):
    """Write the viewer files of every system under ENTRY (pdb/<key>) and return ({dataset: viewer}, report)."""
    report = {'id': key}

    prot, rmsd, pxyz, report['ca_to_bb_fit'] = protein_in_mempro_frame(prepared, oriented)
    if reference is None:
        # a new entry has no MemProtMD snapshot: the reference is the prepared protein in MemPrO's frame, so the
        # MemPrO fit is the identity and each system is superposed on (and measured against) the protein it was
        # built from
        report['reference'] = 'mempro'
        ref_lines, report['snapshot_residues_not_built'] = prot, []
    else:
        report['reference'] = 'snapshot'
        ref_lines, report['snapshot_residues_not_built'] = snapshot_as_prepared(list(atoms(reference)), prepared)
    ref = residues(ref_lines)
    report['ca_to_bb_rmsd'] = round(rmsd, 2)
    # MemPrO's frame onto the snapshot: the planes and surfaces move with the protein
    r1, t1, report['mempro_ca_rmsd_to_snapshot'], order, report['mempro_snapshot_fit'] = \
        onto_snapshot(prot, ref, 'MemPrO protein')
    prot_ref = ''.join(like_snapshot(moved(prot, r1, t1), ref[1], order))
    normal = np.array([0.0, 0.0, 1.0]) @ r1
    report['mempro_normal_tilt_from_snapshot_z_deg'] = round(float(np.degrees(np.arccos(min(1.0, abs(normal[2]))))), 1)
    lo, hi = pxyz[:, :2].min(0) - MARGIN, pxyz[:, :2].max(0) + MARGIN

    # MemPrO: planes at +-thickness/2 (MemPrO centres the membrane on z = 0), or a curved membrane's two surfaces
    bend = curved.curvature(info)
    m = re.search(r'\(Inner\) Membrane Thickness:\s*([\d.]+)', open(info).read())
    if not m:
        raise ValueError(f'no membrane thickness in {info}')
    half = float(m.group(1)) / 2
    membranes = [(0.0, half)]                             # (centre, half-thickness)
    apart = re.search(r'Iter-Membrane distance[^:]*:\s*([\d.]+)', open(info).read())
    if apart and float(apart.group(1)):                   # MemPrO -dm: the inner membrane below, the outer above
        outer = re.search(r'Outer Membrane Thickness[^:]*:\s*([\d.]+)', open(info).read())
        membranes = [(-float(apart.group(1)) / 2, half), (float(apart.group(1)) / 2, float(outer.group(1)) / 2)]
        report['membranes'] = 2
    gx, gy = np.meshgrid(np.arange(lo[0], hi[0] + 1e-6, GRID), np.arange(lo[1], hi[1] + 1e-6, GRID))
    plane = np.c_[gx.ravel(), gy.ravel()]
    near = cKDTree(pxyz[:, :2]).query(plane)[0] < 2.0     # leave a hole where the protein crosses
    around = any(bend) or len(membranes) > 1
    if around:                                            # only where it crosses this surface, not wherever it is above
        near = np.zeros(len(plane), bool)
        solid = cKDTree(pxyz)
    text, n = prot_ref, 0
    for z, ch in [(c + s * h, ch) for c, h in membranes for s, ch in ((1, 'U'), (-1, 'L'))]:
        sheet = np.c_[plane, curved.surface(plane, z, bend)]
        keep = ~near & np.isfinite(sheet[:, 2])
        if around:
            keep[keep] = solid.query(sheet[keep])[0] > 4.0
        for p in sheet[keep]:
            n += 1
            text += line(n, 'DUM', 'DUM', ch, n, p @ r1 + t1)
    write(os.path.join(entry, 'mempro', 'web.pdb'), text + 'END\n')
    report['mempro_thickness'] = 2 * half

    # MemPrOD: the deformed surfaces, coloured by the change in leaflet height from the far field
    dum = np.array([xyz(l) for l in atoms(deformations) if l[17:21].strip() == 'DUM'])
    rise = curved.height(dum, bend)                       # z in a flat membrane
    if any(bend):
        # a tight curve (21JT: radii of 62 and 93 A) folds the far edge of MemPrOD's grid round behind the membrane, and through
        # its centre: keep what lies near one of the two surfaces, on the side that faces the protein
        real = (np.abs(np.abs(rise) - half) < 15) & (curved.normals(dum, bend)[:, 2] > 0.2)
        dum, rise = dum[real], rise[real]
    dist = cKDTree(pxyz).query(dum)[0]
    changes = np.zeros(len(dum))                          # > 0: thicker
    which = np.argmin([np.abs(rise - c) for c, _ in membranes], axis=0)
    for k in range(len(membranes)):
        own = which == k
        mid = rise[own].mean()
        for _ in range(5):
            mid = (np.median(rise[own & (rise > mid)]) + np.median(rise[own & (rise <= mid)])) / 2
        for way in (1, -1):
            sel = own & ((rise > mid) == (way > 0))
            bulk = sel & (dist > 25)
            changes[sel] = way * (rise[sel] - np.median(rise[bulk if bulk.any() else sel]))
    text, values = prot_ref, []
    for i, (p, change) in enumerate(zip(dum, changes), 1):
        values.append({'auth_asym_id': 'M', 'auth_seq_id': i,
                       'value': round(float(np.clip(0.5 + change / (2 * DEFORM_RANGE), 0, 1)), 3)})
        text += line(i, 'DUM', 'DUM', 'M', i, p @ r1 + t1, change)
    write(os.path.join(entry, 'memprod', 'web.pdb'), text + 'END\n')
    write(os.path.join(entry, 'memprod', 'web-deformation.json'), json.dumps(values))
    report['memprod_surface_beads'] = len(dum)

    # CCD2MD DPPC: everything but water and ions (no system: a physiological one added to a published entry)
    if system:
        kept, report['ccd2md_dppc'], lipids, _ = ccd2md_view(system, ref)
        write(os.path.join(entry, 'ccd2md', 'dppc', 'web.pdb'), ''.join(kept) + 'END\n')

    # CCD2MD physiological: the same, with the assignment that chose its membrane
    if physiological:
        kept, report['ccd2md_physiological'], plipids, built = ccd2md_view(physiological, ref)
        write(os.path.join(entry, 'ccd2md', 'physiological', 'web.pdb'), ''.join(kept) + 'END\n')

    viewers = {'mempro': {'path': 'web.pdb', 'membrane': 'planes'},
               'memprod': {'path': 'web.pdb', 'membrane': 'surfaces', 'colour': 'web-deformation.json',
                           'colour_range_angstrom': DEFORM_RANGE}}
    if system:
        viewers['ccd2md/dppc'] = {'path': 'web.pdb', 'lipids': sorted(lipids)}
    if physiological:
        viewers['ccd2md/physiological'] = {'path': 'web.pdb', 'lipids': sorted(plipids), 'preset': physio['preset']}
    return viewers, report


if __name__ == '__main__':
    main()
