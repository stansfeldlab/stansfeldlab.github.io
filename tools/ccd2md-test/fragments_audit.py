#!/usr/bin/env python3
"""Short protein fragments in a prepared MemProtMD input, and what each is in the deposited entry.

A fragment is a bonded segment (C-N 2.0 A or less between consecutive residues; the chain ID is blank in
ready.pdb) of at most MAXLEN residues. Each fragment residue is placed in the deposited frame with the
superposition of the nearest well-mapped segment (map_author_numbering.py), then matched to the nearest
deposited residue of the same name (atom centroid within 2.0 A; polymer or HETATM); residues the
author map places are taken from it directly (dist 0). The match gives its
entity: type, description and, for a polymer, its sequence length.

Also counts breaks that CG2AT does not see: C-N over 2.0 A but not over 3.5 A (CG2AT read_in splits a
chain only above 3.5 A), with the deposited numbering on each side.

Usage: fragments_audit.py PREPARED.pdb DEPOSITED.cif ID OUT.json [MAXLEN]
"""
import collections
import json
import math
import os
import subprocess
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from map_author_numbering import categories, output_chains  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))


def residues_of(pdb):
    """Ready residues in order: number, name, atoms, N and C coordinates."""
    out, prev = [], None
    for l in open(pdb):
        if l.startswith('ENDMDL'):
            break
        if not l.startswith(('ATOM  ', 'HETATM')):
            continue
        key = (l[21], l[22:27])
        if key != prev:
            out.append({'resid': l[22:26].strip(), 'name': l[17:21].strip(), 'xyz': [], 'N': None, 'C': None, 'CA': None})
            prev = key
        xyz = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
        out[-1]['xyz'].append(xyz)
        a = l[12:16].strip()
        if a in ('N', 'C', 'CA') and out[-1][a] is None:
            out[-1][a] = xyz
    return out


def split(res, cutoff):
    segs, gaps = [[]], []
    for a, b in zip(res, res[1:]):
        segs[-1].append(a)
        d = math.dist(a['C'], b['N']) if a['C'] and b['N'] else None
        if d is None or d > cutoff:
            segs.append([])
            gaps.append(d)
    segs[-1].append(res[-1])
    return segs, gaps


def kabsch(p, q):
    """R, t with p @ R + t ~ q."""
    p, q = np.asarray(p), np.asarray(q)
    pc, qc = p.mean(0), q.mean(0)
    u, _, vt = np.linalg.svd((p - pc).T @ (q - qc))
    d = np.sign(np.linalg.det(u @ vt))
    r = u @ np.diag([1, 1, d]) @ vt
    return r, qc - pc @ r, float(np.sqrt(np.mean(np.sum(((p - pc) @ r + qc - q) ** 2, axis=1))))


def main(pdb, cif, pid, out, maxlen=30):
    maxlen = int(maxlen)
    res = residues_of(pdb)
    cats = categories(cif, ['atom_site', 'entity', 'entity_poly', 'entity_poly_seq'])
    entity = {e['id']: {'type': e.get('type'), 'description': e.get('pdbx_description')} for e in cats['entity']}
    plen = collections.Counter(r['entity_id'] for r in cats['entity_poly_seq'])
    ptype = {e['entity_id']: e.get('type') for e in cats['entity_poly']}
    nstd = {e['entity_id']: e.get('nstd_monomer') for e in cats['entity_poly']}
    dep, model = {}, None                      # deposited residues: key -> info, atoms
    for a in cats['atom_site']:
        model = model or a.get('pdbx_PDB_model_num', '1')
        if a.get('pdbx_PDB_model_num', '1') != model or a['type_symbol'] == 'H':
            continue
        k = (a['label_asym_id'], a['label_seq_id'], a['auth_seq_id'], a['label_comp_id'])
        d = dep.setdefault(k, {'group': a['group_PDB'], 'auth_asym_id': a['auth_asym_id'], 'auth_seq_id': a['auth_seq_id'],
                               'label_asym_id': a['label_asym_id'], 'label_seq_id': a['label_seq_id'],
                               'name': a['label_comp_id'], 'entity': a['label_entity_id'], 'xyz': [], 'CA': None})
        xyz = (float(a['Cartn_x']), float(a['Cartn_y']), float(a['Cartn_z']))
        d['xyz'].append(xyz)
        if a['label_atom_id'] == 'CA' and d['CA'] is None:
            d['CA'] = xyz
    by_label = {(d['label_asym_id'], d['label_seq_id']): d for d in dep.values()}
    cents = [(np.mean(d['xyz'], axis=0), d) for d in dep.values()]

    # map the input to the deposited polymer: one superposition per mapped output chain
    with tempfile.TemporaryDirectory() as t:
        p = subprocess.run([sys.executable, '-I', os.path.join(HERE, 'map_author_numbering.py'), pdb, cif,
                            os.path.join(t, 'm.tsv'), os.path.join(t, 'a.pdb'), os.path.join(t, 'm.json')],
                           capture_output=True, text=True)
        rows = [l.rstrip('\n').split('\t') for l in open(os.path.join(t, 'm.tsv'))][1:] if p.returncode == 0 else []
    by_chain = collections.defaultdict(list)    # output chain -> (ready CA, deposited CA)
    ready_ca = {r['resid']: r['CA'] for r in res}
    mapped_resid = {}
    for row in rows:
        n, resid, label = int(row[0]), row[2], (row[8], row[9])
        mapped_resid[resid] = by_label.get(label)
        if ready_ca.get(resid) and by_label.get(label) and by_label[label]['CA']:
            by_chain[n].append((ready_ca[resid], by_label[label]['CA']))
    fits = []
    for n, pairs in by_chain.items():
        if len(pairs) >= 20:
            r, tr, rmsd = kabsch([a for a, _ in pairs], [b for _, b in pairs])
            if rmsd < 1.0:
                fits.append((np.asarray([a for a, _ in pairs]), r, tr))

    def place(r):
        """Deposited residue matching ready residue r: nearest same-name centroid after the nearest fit."""
        if not fits:
            return None, None
        c = np.mean(r['xyz'], axis=0)
        _, rot, tr = min(fits, key=lambda f: float(np.min(np.linalg.norm(f[0] - c, axis=1))))
        x = c @ rot + tr
        best = min(((float(np.linalg.norm(x - dc)), d) for dc, d in cents if d['name'] == r['name']),
                   default=(None, None), key=lambda z: z[0])
        return best

    segs, gaps = split(res, 2.0)
    frags = []
    for i, s in enumerate(segs):
        if len(s) > maxlen:
            continue
        hits = []
        for r in s:
            if mapped_resid.get(r['resid']):        # placed by the author map (sequence and superposition)
                dist, d = 0.0, mapped_resid[r['resid']]
            else:
                dist, d = place(r)
            if d is None or dist > 2.0:
                hits.append(None)
                continue
            e = d['entity']
            hits.append({'auth': f"{d['auth_asym_id']}{d['auth_seq_id']}", 'group': d['group'], 'entity': e,
                         'entity_type': entity.get(e, {}).get('type'), 'description': entity.get(e, {}).get('description'),
                         'poly_type': ptype.get(e), 'poly_length': plen.get(e), 'nstd_monomer': nstd.get(e),
                         'dist': round(dist, 2)})
        ents = {(h['entity'], h['entity_type'], h['poly_length']) for h in hits if h}
        if not ents or any(h is None for h in hits):
            cls = 'unmatched' if not ents else 'partly matched'
        elif any(t != 'polymer' for _, t, _ in ents):
            cls = 'non-polymer'
        elif all((l or 0) <= 30 for _, _, l in ents):
            cls = 'short polymer entity (<=30)'
        else:
            cls = 'fragment of a longer polymer'
        frags.append({'length': len(s), 'from': s[0]['resid'], 'to': s[-1]['resid'],
                      'sequence': ' '.join(r['name'] for r in s), 'class': cls,
                      'gap_before': None if i == 0 or gaps[i - 1] is None else round(gaps[i - 1], 2),
                      'gap_after': None if i >= len(gaps) or gaps[i] is None else round(gaps[i], 2),
                      'deposited': hits})
    # breaks CG2AT does not see (2.0 < C-N <= 3.5 A), with deposited numbering either side
    quiet = []
    for a, b in zip(res, res[1:]):
        if a['C'] and b['N'] and 2.0 < math.dist(a['C'], b['N']) <= 3.5:
            da, db = mapped_resid.get(a['resid']), mapped_resid.get(b['resid'])
            quiet.append({'after': a['resid'], 'before': b['resid'], 'distance': round(math.dist(a['C'], b['N']), 2),
                          'deposited': [f"{d['auth_asym_id']}{d['auth_seq_id']}" if d else None for d in (da, db)],
                          'label_seq_step': (int(db['label_seq_id']) - int(da['label_seq_id'])
                                             if da and db and da['label_asym_id'] == db['label_asym_id']
                                             and da['label_seq_id'] not in '.?' and db['label_seq_id'] not in '.?' else None)})
    result = {'id': pid, 'residues': len(res), 'segments': len(segs),
              'segment_lengths': [len(s) for s in segs], 'superpositions': len(fits),
              'short_fragments': frags, 'breaks_below_cg2at_split': quiet}
    json.dump(result, open(out, 'w'))


if __name__ == '__main__':
    main(*sys.argv[1:])
