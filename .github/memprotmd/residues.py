#!/usr/bin/env python3
"""Per-residue data across every MemProtMD simulation.

Reads each simulation's files/contacts/by_resid_postprocess.csv from file storage and writes:

  memprotmd/data/residues/all.json             the Statistics page's tables and depth profiles, for all entries
  memprotmd/data/residues/<db>/<group>.json   the same for every group with at least MIN_GROUP entries
  memprotmd/data/align/<accession>.json        each protein's structures aligned on its UniProt sequence (align.py)
  memprotmd/data/pfam/<accession>.json         each Pfam family's structures aligned on the family's profile (align.py)
  memprotmd/data/seqs.json                     every distinct simulated chain sequence, for sequence search (align.py)
  <out>/memprotmd-residues.parquet             one row per residue of every entry, for analysis elsewhere
  .github/memprotmd/residues_state.json       which simulations went in, so a rebuild only runs when needed

Each JSON file holds contact tables (overview, detail) and depth profiles (bins, groups), drawn by the Statistics
page and the group pages.

Contacts: each amino acid's mean contact is averaged over its residues in each simulation, then over the structures of
each protein (its set of UniProt accessions), then over proteins, so neither large structures nor much-studied
proteins outweigh the rest. Scores put glycine at 0 and the amino acid with most contact in each row
at 100.

Depth profiles: only entries whose cytoplasmic side UniProt topology decides (data/orientation.json, "side"), turned
so that side is negative (the periplasmic side, for outer-membrane proteins). A residue's depth is its place between
the head-group surfaces beside it (leaflet_lower and leaflet_upper in the contacts file), so it follows the membrane
where that bends or thins round the protein, scaled to Å by the median half-thickness. Each residue counts by its
surface exposure (surface, 0-1), so buried residues, which do not meet the membrane, count for little. Profiles are
normalised per entry, and each protein (its set of UniProt accessions) counts once, however many structures it has.

Each entry read is kept in OUT/cache (restored between runs by the workflow), so a run stopped by --minutes
carries on where it left off: it then writes OUT/partial instead of the outputs, and the workflow starts itself again.

  python residues.py SITE OUT [--force] [--limit=N] [--minutes=M]
"""
import collections
import csv
import io
import json
import math
import os
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import update as U  # noqa: E402  (shares the download helper, base address and file naming)
import align as A  # noqa: E402  (structures of one protein aligned on its UniProt sequence)

MIN_GROUP = 5
AAS = ['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL']
ALIAS = {'HSD': 'HIS', 'HSE': 'HIS', 'HSP': 'HIS', 'HID': 'HIS', 'HIE': 'HIS', 'HIP': 'HIS', 'CYX': 'CYS', 'MSE': 'MET'}
AAI = {a: i for i, a in enumerate(AAS)}
# the measures summed per amino acid: the overview rows, then the detail rows
OVER = ['Solvent', 'Head', 'Tail']
DETAIL = ['Chloride', 'Sodium', 'Water', 'Choline', 'Phosphate', 'Glycerol', 'Tail 1', 'Tail 2', 'Tail 3', 'Tail 4']
MEAS = OVER + DETAIL
DBINS = [(-50.0 + 2 * i, -48.0 + 2 * i) for i in range(50)]
MIN_SPAN = 10.0   # Å between the head-group surfaces beside a residue, below which its depth is not used
CACHE = 2         # version of the cached entries: older ones lack the columns the depth profiles need
# the Statistics page's amino acid groups for the depth profiles
HGROUPS = [('Negatively charged amino acids', ['ASP', 'GLU']), ('Positively charged amino acids', ['ARG', 'LYS']),
           ('Hydrophylic polar amino acids', ['ASN', 'GLN', 'HIS']), ('Not sure why these group together', ['GLY', 'PRO', 'SER', 'THR']),
           ('Aromatic amino acids', ['TRP', 'TYR']), ('Mildly hydrophobic amino acids', ['ALA', 'MET']),
           ('Hydrophobic amino acids with low molecular weights', ['CYS', 'VAL']), ('Hydrophobic amino acids', ['ILE', 'LEU', 'PHE'])]
NUM = ['z', 'rel_z_annular', 'head', 'tail', 'solvent', 'leaflet_a', 'leaflet_b', 'flip', 'water', 'ions',
       'choline', 'phosphate', 'glycerol', 'tail_1', 'tail_2', 'tail_3', 'tail_4', 'leaflet_upper', 'leaflet_lower', 'surface']


def columns(head):
    """Which CSV columns feed each measure (lipid columns matched by bead, whatever the lipid)."""
    def bead(b):
        return [h for h in head if h.startswith('leaflet=') and h.endswith(';bead=' + b) and not h.startswith('leaflet=sol')]
    c = {'Solvent': ['group=Solvent'], 'Head': ['group=Head'], 'Tail': ['group=Tail'],
         'Chloride': [h for h in head if h.endswith('bead=Chloride')], 'Sodium': [h for h in head if h.endswith('bead=Sodium')],
         'Water': [h for h in head if h.endswith('bead=Water')]}
    for b in ('Choline', 'Phosphate', 'Glycerol', 'Tail_1', 'Tail_2', 'Tail_3', 'Tail_4'):
        c[b.replace('_', ' ')] = bead(b)
    return {k: [h for h in v if h in head] for k, v in c.items()}


def f(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else 0.0
    except (TypeError, ValueError):
        return 0.0


def g(x):
    """A number, or None where the file has none (a missing surface height is not zero)."""
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def fetch(url, tries=3):
    """Like update.get, but with a short timeout, so one slow file cannot hold up the run."""
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=U.UA), timeout=30) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
        except Exception:
            pass
        time.sleep(2 * (i + 1))
    return None


FOLDER = {}   # entry ID -> its folder on file storage, where that still uses the four-character code


def read_entry(pid):
    """One simulation's residues: (per-amino-acid sums, rows for the parquet file), or None if it has no file."""
    raw = fetch(U.DATA + 'simulations/%s_default_dppc/files/contacts/by_resid_postprocess.csv' % FOLDER.get(pid, pid))
    if not raw:
        return None
    rd = csv.DictReader(io.StringIO(raw.decode('utf-8', 'replace')))
    head = rd.fieldnames or []
    if 'resName' not in head or 'z' not in head:
        return None
    cols = columns(head)
    sums = [[0.0] * (len(MEAS) + 1) for _ in AAS]   # per amino acid: the measures, then the residue count
    rows = []
    for r in rd:
        aa = ALIAS.get(r.get('resName'), r.get('resName'))
        v = {m: sum(f(r.get(h)) for h in cols[m]) for m in MEAS}
        z = f(r.get('z'))
        if aa in AAI:
            k = AAI[aa]
            for j, m in enumerate(MEAS):
                sums[k][j] += v[m]
            sums[k][-1] += 1
        rows.append({'pdb': pid, 'chain': r.get('chainID') or '', 'instance': int(f(r.get('chainInstance')) or 1),
                     'resSeq': int(f(r.get('resSeq'))), 'iCode': r.get('iCode') or '', 'resName': r.get('resName') or '',
                     'dssp': r.get('DSSP') or '', 'z': z, 'rel_z_annular': f(r.get('rel_z_annular')),
                     'head': v['Head'], 'tail': v['Tail'], 'solvent': v['Solvent'], 'leaflet_a': f(r.get('leaflet=a')),
                     'leaflet_b': f(r.get('leaflet=b')), 'flip': f(r.get('leaflet=flip')), 'water': v['Water'],
                     'ions': v['Chloride'] + v['Sodium'], 'choline': v['Choline'], 'phosphate': v['Phosphate'],
                     'glycerol': v['Glycerol'], 'tail_1': v['Tail 1'], 'tail_2': v['Tail 2'], 'tail_3': v['Tail 3'], 'tail_4': v['Tail 4'],
                     'leaflet_upper': g(r.get('leaflet_upper')), 'leaflet_lower': g(r.get('leaflet_lower')), 'surface': g(r.get('surface'))})
    return sums, rows


def summary(mean, n, depth):
    """Contact tables from per-amino-acid means and residue counts, with the depth profiles (or none)."""
    have = [a for a in AAS if n[AAI[a]] > 0]
    if 'GLY' not in have or len(have) < 5:
        return None

    def table(labels, order):
        m = {a: [mean[AAI[a]][MEAS.index(x)] for x in labels] for a in have}
        cols = sorted(have, key=lambda a: m[a][labels.index(order)])
        rows = []
        for j, lab in enumerate(labels):
            gl, top = m['GLY'][j], max(m[a][j] for a in have)
            # v: the score (glycine 0, most contact 100); raw: the mean share of the simulation in contact, per residue of that amino acid
            rows.append({'label': lab, 'v': [0 if top == gl else math.floor(100 * (m[a][j] - gl) / (top - gl) + 0.5) for a in cols],
                         'raw': [round(m[a][j], 4) for a in cols]})
        return {'cols': cols, 'rows': rows, 'n': [int(n[AAI[a]]) for a in cols]}   # n: residues of each amino acid, for shares of contact
    out = {'overview': table(OVER, 'Tail'), 'detail': table(DETAIL, 'Tail 2'), 'residues': int(sum(n))}
    out.update(depth or {'bins': [list(b) for b in DBINS], 'groups': []})
    return out


def depth_rows(path, sign):
    """Per residue of one entry: (amino acid, depth from -1 at the inner head-group surface to +1 at the outer,
    half-thickness of the membrane beside it, surface exposure). sign -1 turns an entry whose cytoplasm is at +z."""
    import pyarrow.parquet as pq
    t = pq.read_table(path, columns=['resName', 'z', 'leaflet_upper', 'leaflet_lower', 'surface']).to_pydict()
    out = []
    for aa, z, up, lo, sf in zip(t['resName'], t['z'], t['leaflet_upper'], t['leaflet_lower'], t['surface']):
        aa = ALIAS.get(aa, aa)
        if aa not in AAI or None in (z, up, lo, sf) or up - lo < MIN_SPAN:
            continue
        half = (up - lo) / 2
        out.append((AAI[aa], sign * (z - (up + lo) / 2) / half, half, sf))
    return out


def depth_profiles(entries, cache, side):
    """Each oriented entry's surface-weighted depth histogram per amino acid, in Å by the median half-thickness:
    ({entry: {amino acid index: (histogram, weight)}}, median half-thickness)."""
    todo = [(p, os.path.join(cache, p + '.parquet')) for p in entries if side.get(p) in ('+', '-')]
    todo = [(p, f) for p, f in todo if os.path.exists(f)]
    halves = collections.Counter()   # half-thicknesses in 0.05 Å steps, for the median
    for p, f in todo:
        for _, _, half, _ in depth_rows(f, 1):
            halves[round(half * 20)] += 1
    if not halves:
        return {}, None
    mid, run, H = sum(halves.values()) / 2, 0, None
    for k in sorted(halves):
        run += halves[k]
        if run >= mid:
            H = k / 20
            break
    lo, w = DBINS[0][0], DBINS[0][1] - DBINS[0][0]
    prof = {}
    for p, f in todo:
        h = {}
        for a, u, _, sf in depth_rows(f, -1 if side[p] == '+' else 1):
            i = int((u * H - lo) // w)
            if 0 <= i < len(DBINS) and sf > 0:
                hh = h.setdefault(a, [[0.0] * len(DBINS), 0.0])
                hh[0][i] += sf
                hh[1] += sf
        if h:
            prof[p] = h
    return prof, H


def depth_summary(members, prof, H, key):
    """The depth profiles of a set of entries. Each entry's profile is normalised per amino acid; the structures of
    one protein (its set of UniProt accessions) are averaged into that protein's profile; the profiles of the
    proteins are then averaged, so every protein counts once whatever its number of structures."""
    ms = [p for p in members if p in prof]
    if len(ms) < MIN_GROUP or not H:
        return None
    by = collections.defaultdict(list)
    for p in ms:
        by[key.get(p, p)].append(p)
    P = [[0.0] * len(DBINS) for _ in AAS]   # sum over proteins of each protein's mean profile
    W = [0] * len(AAS)                      # proteins with that amino acid
    C = [0.0] * len(AAS)                    # surface-weighted residues
    for ents in by.values():
        for a in range(len(AAS)):
            hs = [prof[p][a] for p in ents if a in prof[p]]
            if not hs:
                continue
            for h, c in hs:
                for i, v in enumerate(h):
                    P[a][i] += v / c / len(hs)
                C[a] += c
            W[a] += 1
    groups = []
    for desc, aas in HGROUPS:
        aas = [x for x in aas if W[AAI[x]] > 0]
        if aas:   # counts: surface-weighted residues
            groups.append({'desc': desc, 'counts': {x: int(round(C[AAI[x]])) for x in aas},
                           'h': {x: [round(v / W[AAI[x]], 6) for v in P[AAI[x]]] for x in aas}})
    return {'bins': [list(b) for b in DBINS], 'groups': groups, 'phos': round(H, 1),
            'depth': {'entries': len(ms), 'proteins': len(by)}}


def main(site, out, force=False, limit=None, minutes=None):
    idx = json.load(open(os.path.join(site, 'data', 'index.json')))
    pids = sorted(r[0] for r in idx['pdb'])[:limit] if limit else sorted(r[0] for r in idx['pdb'])
    FOLDER.update({U.site_id(c): c for c in (idx.get('shortFiles') or '').split()})
    here = os.path.dirname(os.path.abspath(__file__))
    state_path = os.path.join(here, 'residues_state.json')
    state = U.load(state_path, {})
    stamp = {}
    for p in pids:
        e = U.load(os.path.join(site, 'data', 'entries', p + '.json'), {}) or {}
        stamp[p] = str(((e.get('sim') or {}).get('sim_complete_time')) or '')
    if not force and state.get('sims') == stamp and state.get('align') == A.VERSION and state.get('cache') == CACHE and os.path.exists(os.path.join(site, 'data', 'seqs.json')):
        print('Residues: no simulation has changed since the last build; nothing to do')
        return False
    import pyarrow as pa
    import pyarrow.parquet as pq
    schema = pa.schema([('pdb', pa.string()), ('chain', pa.string()), ('instance', pa.int16()), ('resSeq', pa.int32()), ('iCode', pa.string()),
                        ('resName', pa.string()), ('dssp', pa.string())] + [(c, pa.float32()) for c in NUM])
    cache = os.path.join(out, 'cache')
    os.makedirs(cache, exist_ok=True)
    for fn in ('partial', 'changed'):
        if os.path.exists(os.path.join(out, fn)):
            os.remove(os.path.join(out, fn))

    def cached(p):
        c = U.load(os.path.join(cache, p + '.json'), None)
        return c if c and c.get('stamp') == stamp[p] and c.get('v') == CACHE else None
    todo = [p for p in pids if not cached(p)]
    print('Residues: %d of %d entries to read (the rest are cached)' % (len(todo), len(pids)), flush=True)
    deadline = time.time() + minutes * 60 if minutes else None

    def work(p):
        if deadline and time.time() > deadline:
            return p, 'late'
        return p, read_entry(p)
    late = 0
    with ThreadPoolExecutor(8) as ex:
        for i, (p, res) in enumerate(ex.map(work, todo)):
            if res == 'late':
                late += 1
                continue
            if res is not None and res[1]:
                pq.write_table(pa.Table.from_pylist(res[1], schema=schema), os.path.join(cache, p + '.parquet'))
            U.dump(os.path.join(cache, p + '.json'), {'stamp': stamp[p], 'v': CACHE, 'sums': res and res[0]})
            if i % 500 == 0:
                print('Residues: %d of %d read' % (i, len(todo)), flush=True)
    if late:
        open(os.path.join(out, 'partial'), 'w').write(str(late))
        print('Residues: stopped at the time limit with %d entries still to read; the next run carries on' % late)
        return False
    per = {}
    missing = []
    pq_path = os.path.join(out, 'memprotmd-residues.parquet')
    writer = pq.ParquetWriter(pq_path, schema, compression='zstd')
    for p in pids:
        c = cached(p)
        if not c or not c.get('sums'):
            missing.append(p)
            continue
        per[p] = c['sums']
        if os.path.exists(os.path.join(cache, p + '.parquet')):
            writer.write_table(pq.read_table(os.path.join(cache, p + '.parquet')))
    writer.close()
    print('Residues: %d entries read, %d without a contacts file; parquet %.0f MB' % (len(per), len(missing), os.path.getsize(pq_path) / 1e6))

    def add(members):
        """Per amino acid: the mean contact of each entry's residues, averaged over the structures of each protein
        (its set of UniProt accessions), then over proteins; with the residue count and the number of entries."""
        by = collections.defaultdict(list)
        for p in members:
            if p in per:
                by[key.get(p, p)].append(per[p])
        M = [[0.0] * len(MEAS) for _ in AAS]   # sum over proteins of each protein's mean
        E = [0] * len(AAS)                      # proteins with that amino acid
        N = [0] * len(AAS)                      # residues
        for ents in by.values():
            for a in range(len(AAS)):
                rows = [e[a] for e in ents if e[a][-1]]
                if not rows:
                    continue
                E[a] += 1
                for row in rows:
                    N[a] += row[-1]
                    for j in range(len(MEAS)):
                        M[a][j] += row[j] / row[-1] / len(rows)
        return [[x / E[a] if E[a] else 0.0 for x in M[a]] for a in range(len(AAS))], N, sum(len(v) for v in by.values())

    # depth profiles: entries whose cytoplasmic side UniProt decides; a protein is its set of UniProt accessions
    side = (U.load(os.path.join(site, 'data', 'orientation.json'), {}) or {}).get('side') or {}
    accs = collections.defaultdict(set)
    for c in idx['cols'].get('UniProt', []):
        if c[0] != 'UniProt':
            for p in c[5].split():
                accs[p].add(c[0])
    key = {p: ' '.join(sorted(a)) for p, a in accs.items()}
    prof, H = depth_profiles(sorted(per), cache, side)
    print('Residues: depth profiles from %d oriented entries, median half-thickness %s Å' % (len(prof), H and round(H, 2)))
    base = os.path.join(site, 'data', 'residues')
    keep = set()
    S, n, k = add(per)
    top = summary(S, n, depth_summary(per, prof, H, key))
    top['entries'] = k
    U.dump(os.path.join(base, 'all.json'), top)
    keep.add(os.path.join(base, 'all.json'))
    written = 0
    for db, rows in idx['cols'].items():
        for c in rows:
            members = c[5].split()
            if len(members) < MIN_GROUP:
                continue
            S, n, k = add(members)
            if k < MIN_GROUP:
                continue
            sm = summary(S, n, depth_summary(members, prof, H, key))
            if not sm:
                continue
            sm['entries'] = k
            path = os.path.join(base, db, U.enc(c[0]) + '.json')
            U.dump(path, sm)
            keep.add(path)
            written += 1
    for root, _, files in os.walk(base):   # groups that dropped below the threshold or were removed
        for fn in files:
            if os.path.join(root, fn) not in keep:
                os.remove(os.path.join(root, fn))
    # each protein's structures aligned on its UniProt sequence
    prot = [(c[0], c[1], c[5].split()) for c in idx['cols'].get('UniProt', []) if c[0] != 'UniProt']

    def residues_of(p):
        f = os.path.join(cache, p + '.parquet')
        return pq.read_table(f).to_pylist() if os.path.exists(f) else []
    def thick(p):
        e = U.load(os.path.join(site, 'data', 'entries', p + '.json'), {}) or {}
        return (e.get('sim') or {}).get('thinning')
    aligned = A.build(site, prot, residues_of, cache, U.UA, thick)
    # and each Pfam family's structures on the family's profile
    fams = [(c[0], c[1], c[5].split()) for c in idx['cols'].get('Pfam', []) if c[0] != 'Pfam']
    families = A.build_pfam(site, fams, residues_of, cache, U.UA, thick)
    A.write_seqs(site, sorted(per), residues_of)
    U.dump(state_path, {'sims': stamp, 'entries': len(per), 'groups': written, 'missing': missing, 'align': A.VERSION, 'cache': CACHE, 'aligned': aligned, 'families': families})
    open(os.path.join(out, 'changed'), 'w').write('yes')
    print('Residues: summaries for all entries and %d groups' % written)
    return True


if __name__ == '__main__':
    a = [x for x in sys.argv[1:] if not x.startswith('--')]
    lim = next((int(x.split('=')[1]) for x in sys.argv[1:] if x.startswith('--limit=')), None)
    mins = next((float(x.split('=')[1]) for x in sys.argv[1:] if x.startswith('--minutes=')), None)
    main(a[0], a[1], force='--force' in sys.argv, limit=lim, minutes=mins)
