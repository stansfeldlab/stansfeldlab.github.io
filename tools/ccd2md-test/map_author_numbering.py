#!/usr/bin/env python3
"""Map the protein residues of a CCD2MD output back to the deposited (author) numbering.

MemProtMD ready.pdb renumbers residues straight through gaps with blank chain IDs, and CG2AT
numbers each output chain from 0, so the experimental numbering is not in the outputs. Every
output residue comes from one modelled residue of the deposited entry, so each output chain is
matched, by sequence, to a contiguous run of modelled residues of one deposited chain. Identical
chains (homo-oligomers) are told apart by superposing CA atoms; residues are never guessed: an
output chain without an exact match is reported unmapped.

A biological assembly can hold more copies of a chain than the entry deposits (symmetry copies), and
large homo-oligomers have too many joint assignments to try. Then each output chain is matched on its
own: its candidates are ranked by their own CA superposition, each deposited span is given out once
where enough exist, and a chain left over reuses its best span (marked symmetry_copy). Its numbering
is reported only when every equally good candidate numbers it the same way. A chain too short to
superpose (fewer than 3 CA atoms) is placed with the fit of the nearest fitted chain (placed_by_chain).

Writes (nothing in the simulation files is changed):
  MAP.tsv     one row per output residue: output chain/residue, author chain/number/insertion
              code, label_asym_id/label_seq_id and residue names
  AUTHOR.pdb  the final PDB with author chain IDs, numbers and insertion codes on protein residues
  MAP.json    summary: chains, CA RMSD after superposition, and what lies in each gap

Usage: map_author_numbering.py FINAL.pdb DEPOSITED.cif MAP.tsv AUTHOR.pdb MAP.json
"""
import itertools
import json
import math
import sys

import numpy as np

STANDARD = {'ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS',
            'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL'}
# force-field names used in outputs, and common modified residues, to their standard residue
ALIASES = {'HSD': 'HIS', 'HSE': 'HIS', 'HSP': 'HIS', 'HID': 'HIS', 'HIE': 'HIS', 'HIP': 'HIS',
           'CYX': 'CYS', 'CYM': 'CYS', 'ASH': 'ASP', 'GLH': 'GLU', 'LYN': 'LYS', 'MSE': 'MET'}
MAX_ASSIGNMENTS = 20000
TIE = 0.05  # A; assignments this close to the best fit are equally good (identical copies)
# a chain too short to superpose is placed when its CA atoms land within NEIGHBOUR_MAX of one candidate and
# every other candidate (but identical copies, within TIE) is at least NEIGHBOUR_MARGIN further. Such a piece is
# unbonded and can shift during the build (calibration: 0.7-1.4 A for 4-5 residues, 2.3-3.4 A for 2)
NEIGHBOUR_MAX = 5.0  # A
NEIGHBOUR_MARGIN = 5.0  # A


class Quoted(str):
    """A quoted or ;-delimited mmCIF value: never a tag or keyword, whatever it reads."""


def tokens(text):
    """mmCIF tokens: quoted strings end at a quote followed by whitespace; ;-delimited text fields."""
    lines, i = text.splitlines(), 0
    while i < len(lines):
        line = lines[i]
        if line.startswith(';'):
            buf = [line[1:]]
            i += 1
            while i < len(lines) and not lines[i].startswith(';'):
                buf.append(lines[i])
                i += 1
            yield Quoted('\n'.join(buf))
            i += 1
            continue
        j, n = 0, len(line)
        while j < n:
            c = line[j]
            if c.isspace():
                j += 1
            elif c == '#':
                break
            elif c in '\'"':
                k = j + 1
                while k < n and not (line[k] == c and (k + 1 == n or line[k + 1].isspace())):
                    k += 1
                yield Quoted(line[j + 1:k])
                j = k + 1
            else:
                k = j
                while k < n and not line[k].isspace():
                    k += 1
                yield line[j:k]
                j = k
        i += 1


def is_tag(t):
    return t.startswith('_') and not isinstance(t, Quoted)


def is_keyword(t):
    return not isinstance(t, Quoted) and (t == 'loop_' or t.startswith('data_'))


def categories(path, wanted):
    """{category: list of row dicts} for the wanted categories (loops and single-row items)."""
    out, toks = {w: [] for w in wanted}, list(tokens(open(path).read()))
    i = 0
    while i < len(toks):
        t = toks[i]
        if t == 'loop_' and not isinstance(t, Quoted):
            names, i = [], i + 1
            while i < len(toks) and is_tag(toks[i]):
                names.append(toks[i])
                i += 1
            values = []
            while i < len(toks) and not is_tag(toks[i]) and not is_keyword(toks[i]):
                values.append(toks[i])
                i += 1
            cat = names[0].split('.')[0][1:] if names else ''
            if cat in out:
                keys = [n.split('.', 1)[1] for n in names]
                out[cat] += [dict(zip(keys, values[k:k + len(keys)])) for k in range(0, len(values), len(keys))]
        elif is_tag(t) and '.' in t:
            cat, key = t[1:].split('.', 1)
            if cat in out and i + 1 < len(toks):
                if not out[cat]:
                    out[cat].append({})
                out[cat][0][key] = toks[i + 1]
            i += 2
        else:
            i += 1
    return out


def standard(name, parents):
    name = ALIASES.get(name, name)
    return parents.get(name, name)


def deposited_chains(cif):
    """{auth_asym_id: [residue dict, ...]} of modelled polymer residues, first model and altloc."""
    cats = categories(cif, ['atom_site', 'pdbx_struct_mod_residue'])
    parents = {r['label_comp_id']: r['parent_comp_id'] for r in cats['pdbx_struct_mod_residue']
               if r.get('parent_comp_id', '?') not in '?.'}
    chains, seen, model = {}, set(), None
    for a in cats['atom_site']:
        model = model or a.get('pdbx_PDB_model_num', '1')
        if a.get('pdbx_PDB_model_num', '1') != model or a.get('label_seq_id', '.') in '.?':
            continue
        name = standard(a['label_comp_id'], parents)
        if name not in STANDARD:
            continue
        key = (a['auth_asym_id'], a['label_seq_id'])
        if key not in seen:
            if any(r['label_seq_id'] == a['label_seq_id'] for r in chains.get(a['auth_asym_id'], [])[-1:]):
                continue  # microheterogeneity: keep the first residue at this position
            seen.add(key)
            icode = a.get('pdbx_PDB_ins_code', '?')
            chains.setdefault(a['auth_asym_id'], []).append({
                'auth_asym_id': a['auth_asym_id'], 'auth_seq_id': a['auth_seq_id'],
                'ins_code': '' if icode in '?.' else icode, 'label_asym_id': a['label_asym_id'],
                'label_seq_id': a['label_seq_id'], 'resname': a['label_comp_id'], 'std': name, 'ca': None})
        res = chains[a['auth_asym_id']][-1]
        if a['label_atom_id'] == 'CA' and res['ca'] is None and res['label_seq_id'] == a['label_seq_id']:
            res['ca'] = (float(a['Cartn_x']), float(a['Cartn_y']), float(a['Cartn_z']))
    return chains


def output_chains(pdb):
    """Protein chains of the final PDB, split where the chain ID changes or a C-N distance shows no bond."""
    chains, prev_c, prev_key = [], None, None
    for idx, l in enumerate(open(pdb)):
        if not l.startswith(('ATOM  ', 'HETATM')):
            continue
        name = standard(l[17:21].strip(), {})
        if name not in STANDARD:
            continue
        key = (l[21], l[22:27])
        atom, xyz = l[12:16].strip(), (float(l[30:38]), float(l[38:46]), float(l[46:54]))
        if key != prev_key:
            new = not chains or l[21] != chains[-1][-1]['chain']
            if atom == 'N' and prev_c is not None and math.dist(prev_c, xyz) > 2.0:
                new = True
            if new:
                chains.append([])
            chains[-1].append({'chain': l[21], 'resid': l[22:26].strip(), 'icode': l[26].strip(),
                               'resname': l[17:21].strip(), 'std': name, 'ca': None, 'lines': []})
            prev_key = key
        res = chains[-1][-1]
        res['lines'].append(idx)
        if atom == 'CA' and res['ca'] is None:
            res['ca'] = xyz
        if atom == 'C':
            prev_c = xyz
    return chains


def kabsch_fit(p, q):
    """Rotation and translation taking points p onto q (p @ rot + t)."""
    p, q = np.asarray(p), np.asarray(q)
    pc, qc = p.mean(axis=0), q.mean(axis=0)
    u, _, vt = np.linalg.svd((p - pc).T @ (q - qc))
    d = np.sign(np.linalg.det(u @ vt))
    rot = u @ np.diag([1, 1, d]) @ vt
    return rot, qc - pc @ rot


def ca_pairs(ch, dep, cand):
    p, q = [], []
    for k, r in enumerate(ch):
        d = dep[cand[0]][cand[1] + k]
        if r['ca'] is not None and d['ca'] is not None:
            p.append(r['ca'])
            q.append(d['ca'])
    return p, q


def kabsch_rmsd(p, q):
    p, q = np.asarray(p) - np.mean(p, axis=0), np.asarray(q) - np.mean(q, axis=0)
    u, _, vt = np.linalg.svd(p.T @ q)
    d = np.sign(np.linalg.det(u @ vt))
    rot = u @ np.diag([1, 1, d]) @ vt
    return float(np.sqrt(np.mean(np.sum((p @ rot - q) ** 2, axis=1))))


def match_each(out, dep, candidates):
    """Match each output chain on its own (see the module notes). None if no chain has a candidate."""
    if not any(candidates):
        return None
    fits = []
    for n, (ch, cands) in enumerate(zip(out, candidates)):
        for cand in cands:
            p, q = ca_pairs(ch, dep, cand)
            if len(p) >= 3:                          # too few CA atoms to fit: not a match, never guessed
                fits.append((kabsch_rmsd(p, q), n, cand))
    fits.sort(key=lambda f: (f[0], f[1], f[2]))
    result = [{'pick': None, 'rmsd': float('inf'), 'alts': [], 'reused': False, 'placed_by': None} for _ in out]
    taken = set()
    for rmsd, n, cand in fits:                       # each span once while enough remain
        if result[n]['pick'] is None and cand not in taken:
            result[n].update(pick=cand, rmsd=rmsd)
            taken.add(cand)
    for rmsd, n, cand in fits:                       # chains left over: symmetry copies reuse their best span
        if result[n]['pick'] is None:
            result[n].update(pick=cand, rmsd=rmsd, reused=True)
    for n, r in enumerate(result):
        if r['pick'] is None:
            continue
        best_own = min(f[0] for f in fits if f[1] == n)
        r['alts'] = sorted({f[2] for f in fits if f[1] == n and f[2] != r['pick'] and f[0] - best_own <= TIE})
    # chains too short to superpose (fewer than 3 CA atoms): placed with the fit of the nearest fitted chain
    # when exactly one candidate (or identical copies of it) lands close (see NEIGHBOUR_MAX); never guessed
    fitted = [n for n, r in enumerate(result) if r['pick'] is not None]
    for n, (ch, cands) in enumerate(zip(out, candidates)):
        if result[n]['pick'] is not None or not cands or not fitted:
            continue
        own = [r['ca'] for r in ch if r['ca'] is not None]
        if not own:
            continue
        near = min(fitted, key=lambda m: min(math.dist(a, r['ca']) for a in own for r in out[m] if r['ca'] is not None))
        rot, t = kabsch_fit(*ca_pairs(out[near], dep, result[near]['pick']))
        placed = []
        for cand in cands:
            p, q = ca_pairs(ch, dep, cand)
            if p:
                dev = float(np.sqrt(np.mean(np.sum((np.asarray(p) @ rot + t - np.asarray(q)) ** 2, axis=1))))
                placed.append((dev, cand))
        if not placed:
            continue
        dev, cand = min(placed)
        same = {c for d, c in placed if c != cand and d - dev <= TIE}
        clear = all(d - dev >= NEIGHBOUR_MARGIN for d, c in placed if c != cand and c not in same)
        if dev <= NEIGHBOUR_MAX and clear:
            result[n].update(pick=cand, rmsd=dev, placed_by=near, alts=sorted(same))
    return result


def main(final, cif, tsv, author_pdb, summary):
    dep = deposited_chains(cif)
    out = output_chains(final)
    candidates = []
    for ch in out:
        seq, found = [r['std'] for r in ch], []
        for cid, residues in dep.items():
            dseq = [r['std'] for r in residues]
            for s in range(len(dseq) - len(seq) + 1):
                if dseq[s:s + len(seq)] == seq:
                    found.append((cid, s))
        candidates.append(found)

    best, tried, scores = None, 0, []
    options = [c or [None] for c in candidates]
    for combo in itertools.product(*options):
        tried += 1
        if tried > MAX_ASSIGNMENTS:
            break
        used, ok = set(), True
        for ch, pick in zip(out, combo):
            if pick is None:
                continue
            span = {(pick[0], pick[1] + k) for k in range(len(ch))}
            if used & span:
                ok = False
                break
            used |= span
        if not ok:
            continue
        p, q = [], []
        for ch, pick in zip(out, combo):
            if pick is None:
                continue
            for k, r in enumerate(ch):
                d = dep[pick[0]][pick[1] + k]
                if r['ca'] is not None and d['ca'] is not None:
                    p.append(r['ca'])
                    q.append(d['ca'])
        rmsd = kabsch_rmsd(p, q) if len(p) >= 3 else float('inf')
        scores.append((rmsd, combo))
        if best is None or rmsd < best[0]:
            best = (rmsd, combo)

    per_chain = None
    if best is None or tried > MAX_ASSIGNMENTS:
        per_chain = match_each(out, dep, candidates)
    if per_chain:
        combo = [p['pick'] for p in per_chain]
        ties = None
    else:
        combo = best[1] if best else [None] * len(out)
        ties = [c for r, c in scores if best and r - best[0] <= TIE]
    rows, report, lines = [], [], open(final).read().splitlines()
    for n, (ch, pick) in enumerate(zip(out, combo)):
        entry = {'output_chain': n, 'residues': len(ch), 'candidates': len(candidates[n])}
        if pick is None:
            entry['mapped'] = False
            report.append(entry)
            continue
        residues = dep[pick[0]][pick[1]:pick[1] + len(ch)]
        for r, d in zip(ch, residues):
            rows.append([n, r['chain'].strip(), r['resid'], r['icode'], r['resname'], d['auth_asym_id'],
                         d['auth_seq_id'], d['ins_code'], d['label_asym_id'], d['label_seq_id'], d['resname']])
            for i in r['lines']:
                l = lines[i].ljust(80)
                num = int(d['auth_seq_id'])
                lines[i] = l[:21] + d['auth_asym_id'][:1] + '%4d' % num + (d['ins_code'][:1] or ' ') + l[27:]
        first, last = residues[0], residues[-1]
        # an output chain that fits several deposited copies equally well: same numbering, chain ID undecidable
        if per_chain:
            alts = per_chain[n]['alts']
            if per_chain[n]['reused']:
                entry['symmetry_copy'] = True
            entry['ca_rmsd'] = round(per_chain[n]['rmsd'], 3)
            if per_chain[n]['placed_by'] is not None:
                # ca_rmsd is then how far its CA atoms lie from the deposited ones in the neighbour's frame
                entry['placed_by_chain'] = per_chain[n]['placed_by']
        else:
            alts = sorted({c[n] for c in ties if c[n] is not None and c[n] != pick})
        numbering = [(d['auth_seq_id'], d['ins_code']) for d in residues]
        same = all([(d['auth_seq_id'], d['ins_code']) for d in dep[a[0]][a[1]:a[1] + len(ch)]] == numbering for a in alts)
        if alts:
            entry['equivalent_copies'] = [a[0] for a in alts]
            entry['equivalent_numbering'] = same
        entry.update({'mapped': same, 'auth_asym_id': pick[0],
                      'from': first['auth_seq_id'] + first['ins_code'], 'to': last['auth_seq_id'] + last['ins_code'],
                      'label_seq_from': int(first['label_seq_id']), 'label_seq_to': int(last['label_seq_id'])})
        report.append(entry)

    # what lies between consecutive output chains of the same deposited chain
    gaps = []
    mapped = sorted([e for e in report if 'auth_asym_id' in e], key=lambda e: (e['auth_asym_id'], e['label_seq_from']))
    for a, b in zip(mapped, mapped[1:]):
        if a['auth_asym_id'] != b['auth_asym_id']:
            continue
        lo, hi = a['label_seq_to'], b['label_seq_from']
        modelled = [r for r in dep[a['auth_asym_id']] if lo < int(r['label_seq_id']) < hi]
        gaps.append({'auth_asym_id': a['auth_asym_id'], 'after': a['to'], 'before': b['from'],
                     'missing_positions': hi - lo - 1,
                     'modelled_but_not_simulated': ['%s%s %s' % (r['auth_seq_id'], r['ins_code'], r['resname']) for r in modelled],
                     'not_modelled_in_entry': hi - lo - 1 - len(modelled)})

    with open(tsv, 'w') as f:
        f.write('output_chain\toutput_chain_id\toutput_resid\toutput_icode\toutput_resname\tauth_asym_id\t'
                'auth_seq_id\tpdbx_PDB_ins_code\tlabel_asym_id\tlabel_seq_id\tdeposited_resname\n')
        for r in rows:
            f.write('\t'.join(str(x) for x in r) + '\n')
    open(author_pdb, 'w').write('\n'.join(lines) + '\n')
    scores.sort(key=lambda x: x[0])
    if per_chain:
        fitted = [p['rmsd'] for p in per_chain if p['pick'] is not None]
        best = (max(fitted), None) if fitted else None
        scores = []
    result = {'chains': report, 'gaps': gaps, 'ca_rmsd_after_superposition': round(best[0], 3) if best else None,
              'next_best_assignment_rmsd': round(scores[1][0], 3) if len(scores) > 1 else None,
              'residues_mapped': len(rows), 'residues_out': sum(len(c) for c in out),
              'ambiguous_chains': sum(len(c) > 1 for c in candidates), 'assignments_tried': tried,
              'matched': 'per chain' if per_chain else 'jointly',
              'symmetry_copies': sum(bool(e.get('symmetry_copy')) for e in report),
              'all_mapped': all(e['mapped'] for e in report) and (bool(per_chain) or tried <= MAX_ASSIGNMENTS)}
    json.dump(result, open(summary, 'w'), indent=1)
    print(json.dumps(result))


if __name__ == '__main__':
    main(*sys.argv[1:6])
