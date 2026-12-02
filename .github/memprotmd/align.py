#!/usr/bin/env python3
"""Structures of the same protein, aligned on its UniProt sequence, and of the same Pfam family, aligned on the
family's profile HMM, with their per-residue contacts.

For every UniProt grouping (two or more entries), each entry's membrane-simulation chain that best matches the UniProt
sequence is aligned to it (local alignment, BLOSUM62), and its residues are placed in UniProt numbering. For every Pfam
family (two or more entries), each entry's best-scoring domain (above the family's gathering threshold) is placed on the
profile's match states with pyhmmer (HMMER's hmmsearch); insertions relative to the profile are left out. Writes
memprotmd/data/align/<UniProt accession>.json and memprotmd/data/pfam/<Pfam accession>.json:

  {"acc", "title", "start": first UniProt (or profile) position shown, "seq": UniProt sequence (or profile consensus) from there,
   "rows": [{"id": entry, "ch": chain, "aa": residues, "ss": H/E/C, "m": {measure: levels}, "num": [[column, resSeq], ...]}]}

Every string has one character per column, "-" where the chain has no residue. Contacts are the share of the
simulation in contact, in 21 levels, "A" (0) to "U" (100%). "num" gives the chain's own residue number at the start of
each run of consecutive numbering. Called from residues.py, which supplies each entry's residues.
"""
import json
import os
import re
import time
import urllib.request

AA1 = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
       'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
       'HSD': 'H', 'HSE': 'H', 'HSP': 'H', 'HID': 'H', 'HIE': 'H', 'HIP': 'H', 'CYX': 'C', 'MSE': 'M'}
MEAS = ['lipids', 'tail', 'head', 'solvent', 'upper', 'lower']
UNIPROT = 'https://rest.uniprot.org/uniprotkb/accessions?accessions=%s&format=fasta'
VERSION = 2
PFAM_HMM = 'https://www.ebi.ac.uk/interpro/api/entry/pfam/%s?annotation=hmm'


def level(v):
    v = 0.0 if v is None or v != v else max(0.0, min(1.0, float(v)))
    return chr(65 + int(round(v * 20)))


def measures(r):
    lip = max(r.get('leaflet_a') or 0, r.get('leaflet_b') or 0, r.get('flip') or 0, r.get('head') or 0, r.get('tail') or 0)
    return {'lipids': lip, 'tail': r.get('tail'), 'head': r.get('head'), 'solvent': r.get('solvent'),
            'upper': r.get('leaflet_a'), 'lower': r.get('leaflet_b')}


def parse_fasta(text):
    out, acc, buf = {}, None, []
    for line in text.splitlines():
        if line.startswith('>'):
            if acc:
                out[acc] = ''.join(buf)
            m = re.match(r'>\w+\|([^|]+)\|', line)
            acc, buf = (m.group(1) if m else None), []
        elif acc:
            buf.append(line.strip())
    if acc:
        out[acc] = ''.join(buf)
    return out


def sequences(accs, path, ua):
    """UniProt sequences, kept in a cache file between runs."""
    try:
        seqs = json.load(open(path))
    except (OSError, ValueError):
        seqs = {}
    todo = [a for a in accs if a not in seqs]
    for i in range(0, len(todo), 90):
        batch = todo[i:i + 90]
        for t in range(3):
            try:
                with urllib.request.urlopen(urllib.request.Request(UNIPROT % ','.join(batch), headers=ua), timeout=60) as r:
                    got = parse_fasta(r.read().decode('utf-8', 'replace'))
                break
            except Exception as e:   # noqa: BLE001
                got = None
                print('UniProt lookup failed, retrying:', e)
                time.sleep(5 * (t + 1))
        if got is None:
            continue
        for a in batch:
            seqs[a] = got.get(a, '')   # '' marks an accession UniProt no longer has, so it is not asked for again
    json.dump(seqs, open(path, 'w'))
    return seqs


def aligner():
    from Bio import Align
    from Bio.Align import substitution_matrices
    al = Align.PairwiseAligner()
    al.mode = 'local'
    al.substitution_matrix = substitution_matrices.load('BLOSUM62')
    al.open_gap_score = -10
    al.extend_gap_score = -0.5
    return al


def place(al, ref, rows):
    """Map one chain's residues onto the UniProt sequence: {UniProt index: row}, and the number identical."""
    q = ''.join(AA1.get(r['resName'], 'X') for r in rows)
    if len(q) < 10:
        return {}, 0
    try:
        a = al.align(ref, q)[0]
    except (IndexError, ValueError, OverflowError):
        return {}, 0
    pos, same = {}, 0
    for (t0, t1), (q0, q1) in zip(*a.aligned):
        t0, t1, q0 = int(t0), int(t1), int(q0)
        for k in range(t1 - t0):
            pos[t0 + k] = rows[q0 + k]
            same += ref[t0 + k] == q[q0 + k]
    return pos, same


def build(site, groups, residues_of, cache_dir, ua):
    """groups: [(accession, title, [entry ids])]; residues_of(entry) -> list of residue dicts (as residues.py writes)."""
    out_dir = os.path.join(site, 'data', 'align')
    os.makedirs(out_dir, exist_ok=True)
    seqs = sequences(sorted({g[0] for g in groups}), os.path.join(cache_dir, 'uniprot.json'), ua)
    al = aligner()
    keep, written = set(), 0
    for acc, title, members in groups:
        ref = seqs.get(acc) or ''
        if len(ref) < 10:
            continue
        found = []
        for pid in members:
            chains = chains_of(residues_of(pid) or [])
            best = None
            for ch, rows in chains.items():
                pos, same = place(al, ref, rows)
                if same >= 20 and same >= 0.5 * len(pos) and (not best or same > best[2]):
                    best = (ch, pos, same)
            if best:
                found.append((pid, best[0], best[1]))
        if len(found) < 2:
            continue
        path = os.path.join(out_dir, acc + '.json')
        write(path, acc, title, ref, found, 'uniprot')
        keep.add(path)
        written += 1
    for fn in os.listdir(out_dir):
        if os.path.join(out_dir, fn) not in keep:
            os.remove(os.path.join(out_dir, fn))
    print('Alignments: %d proteins' % written, flush=True)
    return written


def write(path, acc, title, ref, found, kind):
    """found: [(entry, chain, {reference index: residue row})]. Rows sorted by sequence, so the same protein sits together."""
    c0 = min(min(p) for _, _, p in found)
    c1 = max(max(p) for _, _, p in found)
    rows = []
    for pid, ch, pos in found:
        aa, ss, m, num, prev = [], [], {k: [] for k in MEAS}, [], None
        for c in range(c0, c1 + 1):
            r = pos.get(c)
            if not r:
                aa.append('-'); ss.append('-')
                for k in MEAS:
                    m[k].append('-')
                prev = None
                continue
            aa.append(AA1.get(r['resName'], 'X'))
            d = r.get('dssp') or ''
            ss.append('H' if d in ('H', 'G', 'I') else 'E' if d in ('E', 'B') else 'C')
            v = measures(r)
            for k in MEAS:
                m[k].append(level(v[k]))
            n = int(r.get('resSeq') or 0)
            if prev is None or n != prev + 1:
                num.append([c - c0, n])
            prev = n
        rows.append({'id': pid, 'ch': ch, 'aa': ''.join(aa), 'ss': ''.join(ss), 'm': {k: ''.join(v) for k, v in m.items()}, 'num': num})
    if kind == 'pfam':
        rows.sort(key=lambda r: (r['aa'].strip('-'), r['id']))
    else:
        rows.sort(key=lambda r: (-sum(1 for x in r['aa'] if x != '-'), r['id']))
    with open(path, 'w') as fh:
        json.dump({'acc': acc, 'title': title, 'kind': kind, 'start': c0 + 1, 'seq': ref[c0:c1 + 1], 'rows': rows}, fh, separators=(',', ':'))


def chains_of(res):
    chains = {}
    for r in res:
        if int(r.get('instance') or 1) == 1:
            chains.setdefault(r.get('chain') or '', []).append(r)
    return chains


def hmm_files(accs, folder, ua):
    """Each family's profile HMM from InterPro, kept between runs."""
    import gzip
    from concurrent.futures import ThreadPoolExecutor
    os.makedirs(folder, exist_ok=True)

    def get(a):
        path = os.path.join(folder, a + '.hmm')
        if os.path.exists(path):
            return a, path
        for t in range(3):
            try:
                with urllib.request.urlopen(urllib.request.Request(PFAM_HMM % a, headers=ua), timeout=60) as r:
                    data = r.read()
                if data[:2] == b'\x1f\x8b':
                    data = gzip.decompress(data)
                if not data.startswith(b'HMMER3'):
                    return a, None
                with open(path, 'wb') as fh:
                    fh.write(data)
                return a, path
            except Exception as e:   # noqa: BLE001
                print('Pfam HMM %s: %s' % (a, e))
                time.sleep(3 * (t + 1))
        return a, None
    with ThreadPoolExecutor(4) as ex:
        return dict(ex.map(get, accs))


def build_pfam(site, groups, residues_of, cache_dir, ua):
    """groups: [(Pfam accession, title, [entry ids])]."""
    import pyhmmer
    from pyhmmer.easel import Alphabet, TextSequence, DigitalSequenceBlock
    abc = Alphabet.amino()
    out_dir = os.path.join(site, 'data', 'pfam')
    os.makedirs(out_dir, exist_ok=True)
    groups = [g for g in groups if len(g[2]) >= 2]
    files = hmm_files(sorted({g[0] for g in groups}), os.path.join(cache_dir, 'pfam_hmm'), ua)
    keep, written = set(), 0
    for acc, title, members in groups:
        if not files.get(acc):
            continue
        try:
            with pyhmmer.plan7.HMMFile(files[acc]) as fh:
                hmm = fh.read()
        except Exception as e:   # noqa: BLE001
            print('Pfam HMM %s unreadable: %s' % (acc, e))
            continue
        seqs, rows_of = [], {}
        for pid in members:
            for ch, rows in chains_of(residues_of(pid) or []).items():
                q = ''.join(AA1.get(r['resName'], 'X') for r in rows)
                if len(q) < 10:
                    continue
                name = '%s|%s' % (pid, ch)
                rows_of[name] = rows
                seqs.append(TextSequence(name=name.encode(), sequence=q).digitize(abc))
        if not seqs:
            continue
        best = {}
        cut = 'gathering' if hmm.cutoffs.gathering_available() else None
        for hits in pyhmmer.hmmsearch([hmm], DigitalSequenceBlock(abc, seqs), bit_cutoffs=cut, E=1e-3 if not cut else 10.0):
            for hit in hits.included:
                name = hit.name.decode() if isinstance(hit.name, bytes) else hit.name
                pid, ch = name.split('|', 1)
                for dom in hit.domains.included:
                    if pid not in best or dom.score > best[pid][0]:
                        best[pid] = (dom.score, ch, dom.alignment)
        found = []
        for pid, (score, ch, ali) in best.items():
            rows, pos, k, t = rows_of[pid + '|' + ch], {}, ali.hmm_from - 1, ali.target_from - 1
            for hc, tc in zip(ali.hmm_sequence, ali.target_sequence):
                if hc == '.':          # an insertion relative to the profile: not a column
                    t += 1
                    continue
                if tc != '-':
                    pos[k] = rows[t]
                    t += 1
                k += 1
            if len(pos) >= 10:
                found.append((pid, ch, pos))
        if len(found) < 2:
            continue
        cons = (hmm.consensus or '').upper()
        if len(cons) < hmm.M:
            cons = cons + 'X' * (hmm.M - len(cons))
        path = os.path.join(out_dir, acc + '.json')
        write(path, acc, title, cons, found, 'pfam')
        keep.add(path)
        written += 1
    for fn in os.listdir(out_dir):
        if os.path.join(out_dir, fn) not in keep:
            os.remove(os.path.join(out_dir, fn))
    print('Pfam alignments: %d families' % written, flush=True)
    return written
