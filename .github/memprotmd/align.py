#!/usr/bin/env python3
"""Structures of the same protein, aligned on its UniProt sequence, and of the same Pfam family, aligned on the
family's profile HMM, with their per-residue contacts.

For every UniProt grouping (two or more entries), each entry's membrane-simulation chain that best matches the UniProt
sequence is aligned to it (local alignment, BLOSUM62), and its residues are placed in UniProt numbering. For every Pfam
family (two or more entries), each entry's best-scoring domain (above the family's gathering threshold) is placed on the
profile's match states with pyhmmer (HMMER's hmmsearch); insertions relative to the profile are left out. Writes
memprotmd/data/align/<UniProt accession>.json and memprotmd/data/pfam/<Pfam accession>.json:

  {"acc", "title", "kind": "uniprot" or "pfam", "start": first UniProt (or profile) position shown,
   "seq": UniProt sequence (or profile consensus) from there,
   "rows": [{"id": entry, "ch": chain, "aa": residues, "ss": H/E/C, "m": {measure: levels}, "num": [[column, resSeq], ...],
             "z": depths, "el": [[first column, last column, label, kind], ...]}]}

"z" gives each residue's depth from the bilayer centre next to the protein, one character a column (see depth()).

"el" lists the chain's membrane elements, found as on the chain's page (app.js tmSpans): TM helices (kind "T", labelled
TM1, TM2, ...), half helices ("h", HH1, ...) and TM strands ("B", β1, ...).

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
VERSION = 6   # 6: a chain's first copy, whatever its number; 5: per-residue depth ("z") for consensus snake plots
PFAM_HMM = 'https://www.ebi.ac.uk/interpro/api/entry/pfam/%s?annotation=hmm'


def level(v):
    v = 0.0 if v is None or v != v else max(0.0, min(1.0, float(v)))
    return chr(65 + int(round(v * 20)))


def depth(z, am=0.0):
    """Depth from the bilayer centre next to the protein, to the nearest Å, as one character: '0' is -39 Å, 'W' (87)
    is 0 and '~' is +39 (clipped); '?' where unknown. Lets the site draw a consensus snake plot from a family."""
    try:
        v = float(z) - am
    except (TypeError, ValueError):
        return '?'
    if v != v:
        return '?'
    return chr(48 + 39 + max(-39, min(39, int(round(v)))))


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


def build(site, groups, residues_of, cache_dir, ua, thick=None):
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
                    best = (ch, pos, same, rows)
            if best:
                found.append((pid, best[0], best[1], best[3]))
        if len(found) < 2:
            continue
        path = os.path.join(out_dir, acc + '.json')
        write(path, acc, title, ref, found, 'uniprot', thick)
        keep.add(path)
        written += 1
    for fn in os.listdir(out_dir):
        if os.path.join(out_dir, fn) not in keep:
            os.remove(os.path.join(out_dir, fn))
    print('Alignments: %d proteins' % written, flush=True)
    return written


def write(path, acc, title, ref, found, kind, thick=None):
    """found: [(entry, chain, {reference index: residue row}, the chain's rows)]; thick(entry) gives its bilayer thinning.
    Rows sorted by sequence for families, so the same protein sits together."""
    c0 = min(min(f[2]) for f in found)
    c1 = max(max(f[2]) for f in found)
    rows = []
    for pid, ch, pos, chain_rows in found:
        aa, ss, m, num, prev, zz = [], [], {k: [] for k in MEAS}, [], None, []
        at = {id(r): i for i, r in enumerate(chain_rows)}
        th = (thick(pid) if thick else None) or {}
        spans = tm_spans(chain_rows, th)
        am = float(th['annular_mid']) - float(th['bulk_mid']) if th.get('annular_mid') is not None and th.get('bulk_mid') is not None else 0.0
        for c in range(c0, c1 + 1):
            r = pos.get(c)
            if not r:
                aa.append('-'); ss.append('-'); zz.append('-')
                for k in MEAS:
                    m[k].append('-')
                prev = None
                continue
            aa.append(AA1.get(r['resName'], 'X'))
            zz.append(depth(r.get('z'), am))
            d = r.get('dssp') or ''
            ss.append('H' if d in ('H', 'G', 'I') else 'E' if d in ('E', 'B') else 'C')
            v = measures(r)
            for k in MEAS:
                m[k].append(level(v[k]))
            n = int(r.get('resSeq') or 0)
            if prev is None or n != prev + 1:
                num.append([c - c0, n])
            prev = n
        el = []
        for a, b, lab, kd in spans:
            cols = [c - c0 for c, r in pos.items() if a <= at.get(id(r), -1) <= b]
            if cols:
                el.append([min(cols), max(cols), lab, kd])
        rows.append({'id': pid, 'ch': ch, 'aa': ''.join(aa), 'ss': ''.join(ss), 'm': {k: ''.join(v) for k, v in m.items()}, 'num': num, 'el': el,
                     'z': ''.join(zz)})
    if kind == 'pfam':
        rows.sort(key=lambda r: (r['aa'].strip('-'), r['id']))
    else:
        rows.sort(key=lambda r: (-sum(1 for x in r['aa'] if x != '-'), r['id']))
    with open(path, 'w') as fh:
        json.dump({'acc': acc, 'title': title, 'kind': kind, 'start': c0 + 1, 'seq': ref[c0:c1 + 1], 'rows': rows}, fh, separators=(',', ':'))


def chains_of(res):
    """Each chain's residues, from its first copy in the simulation (not always numbered 1: 3M9I's chain A is copy 5)"""
    first = {}
    for r in res:
        c, i = r.get('chain') or '', int(r.get('instance') or 1)
        first[c] = min(i, first.get(c, i))
    chains = {}
    for r in res:
        c = r.get('chain') or ''
        if int(r.get('instance') or 1) == first[c]:
            chains.setdefault(c, []).append(r)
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
        if os.path.exists(path + '.gone'):
            return a, None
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
                if getattr(e, 'code', None) in (404, 410):    # retired from Pfam: remember, so it is not asked for again
                    open(path + '.gone', 'w').close()
                    return a, None
                print('Pfam HMM %s: %s' % (a, e))
                time.sleep(3 * (t + 1))
        return a, None
    with ThreadPoolExecutor(4) as ex:
        return dict(ex.map(get, accs))


def build_pfam(site, groups, residues_of, cache_dir, ua, thick=None):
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
                found.append((pid, ch, pos, rows))
        if len(found) < 2:
            continue
        cons = (hmm.consensus or '').upper()
        if len(cons) < hmm.M:
            cons = cons + 'X' * (hmm.M - len(cons))
        path = os.path.join(out_dir, acc + '.json')
        write(path, acc, title, cons, found, 'pfam', thick)
        keep.add(path)
        written += 1
    for fn in os.listdir(out_dir):
        if os.path.join(out_dir, fn) not in keep:
            os.remove(os.path.join(out_dir, fn))
    print('Pfam alignments: %d families' % written, flush=True)
    return written


def is_helix(d):
    return d in ('H', 'G', 'I')


def is_strand(d):
    return d in ('E', 'B')


def tm_spans(rows, th):
    """The chain's membrane elements, as app.js tmSpans finds them: [(first row, last row, label, kind)]."""
    th = th or {}
    am = float(th['annular_mid']) - float(th['bulk_mid']) if th.get('annular_mid') is not None and th.get('bulk_mid') is not None else 0.0
    ah = float(th['annular_thickness']) / 2 if th.get('annular_thickness') else 20.0

    def Z(i):
        z = rows[i].get('z')
        return float('nan') if z is None else float(z) - am
    runs, cur = [], None
    for i, r in enumerate(rows):
        d = r.get('dssp') or ''
        k = 'H' if is_helix(d) else 'E' if is_strand(d) else ''
        if k and cur and cur[0] == k and i == cur[2] + 1:
            cur[2] = i
        elif k:
            cur = [k, i, i]
            runs.append(cur)
        else:
            cur = None

    def direction(s):
        d = Z(s[2]) - Z(s[1])
        return 0 if not (abs(d) >= 2) else (1 if d > 0 else -1)
    for i in range(len(runs) - 1, 0, -1):
        p, q = runs[i - 1], runs[i]
        dp, dq, za, zb = direction(p), direction(q), abs(Z(p[2])), abs(Z(q[1]))
        gap = q[1] - p[2] - 1
        ok = (za < ah + 6 and zb < ah + 6) if gap <= 3 else (gap <= 5 and za < 12 and zb < 12)
        if p[0] == q[0] and ok and (not dp or not dq or dp == dq):
            p[2] = q[2]
            runs.pop(i)
    out = []
    for k, a0, b0 in runs:
        n = b0 - a0 + 1
        if n < (7 if k == 'H' else 5):
            continue
        zs = [Z(j) for j in range(a0, b0 + 1) if Z(j) == Z(j)]
        if not zs:
            continue
        lo, hi = min(zs), max(zs)
        a, b = a0, b0
        while a < b and not (abs(Z(a)) <= ah + 8):
            a += 1
        while b > a and not (abs(Z(b)) <= ah + 8):
            b -= 1
        half = False
        if k == 'H':
            core = min(abs(lo), abs(hi)) <= 6 or lo * hi < 0
            sunk = max(abs(Z(a)), abs(Z(b))) <= ah + 8
            if lo <= -6 and hi >= 6 and hi - lo >= 18:
                half = False
            elif core and hi - lo >= 15:
                half = False
            elif core and max(abs(lo), abs(hi)) >= 8 and hi - lo >= 8 and sunk:
                half = True
            else:
                continue
        elif lo > 4 or hi < -4 or hi - lo < 12:
            continue
        out.append([k, a, b, half])
    if not any(t[0] == 'H' and not t[3] for t in out):
        out = [t for t in out if not t[3]]
    nt = nh = 0
    res = []
    for k, a, b, half in out:
        if half:
            nh += 1
            res.append((a, b, 'HH%d' % nh, 'h'))
        else:
            nt += 1
            res.append((a, b, ('TM%d' if k == 'H' else '\u03b2%d') % nt, 'T' if k == 'H' else 'B'))
    return res


def write_seqs(site, pids, residues_of):
    """data/seqs.json, for searching by sequence on the site: every distinct sequence of a simulated chain, and where
    it occurs. {"s": [sequence, ...], "w": ["pdb_00001k4c A,B,C,D;pdb_00001bl8 A,B,C,D", ...] (one string per sequence)}"""
    where = {}
    for p in pids:
        chains = chains_of(residues_of(p) or [])
        for ch in sorted(chains):
            q = ''.join(AA1.get(r['resName'], 'X') for r in chains[ch])
            if len(q) >= 10:
                where.setdefault(q, {}).setdefault(p, []).append(ch)
    seqs = sorted(where, key=lambda q: -len(where[q]))
    out = {'s': seqs, 'w': [';'.join('%s %s' % (p, ','.join(chs)) for p, chs in sorted(where[q].items())) for q in seqs]}
    with open(os.path.join(site, 'data', 'seqs.json'), 'w') as fh:
        json.dump(out, fh, separators=(',', ':'))
    print('Sequences: %d distinct, from %d entries' % (len(seqs), len(pids)), flush=True)
    return len(seqs)
