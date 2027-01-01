#!/usr/bin/env python3
"""Plug or pore? for every entry (lumen.py), and the permeation path guided by it (pore.py).

Each entry is read from one structure with its lipids: the last frame of its MemProtMD simulation (structures/web_vis.pdb), or
its CCD2MD DPPC system where there is no simulation, or where the protein crosses two membranes, which the simulations do
not have. The same is done for all of them. Entries built in a curved membrane are left out, as lumens are looked for along
a flat one.

The models have no cofactors, and the space a chlorophyll or a haem leaves looks like a lumen. So the deposited structure
(biological assembly 1) is laid on the model by its longest matching chain, and its pigments, haems, retinals, flavins and
iron-sulphur clusters are put back as solid (COFACTOR). An entry that has any of them and cannot be laid on its model is
left out. Lipids and detergents resolved inside a lumen, other ligands there, and waters and ions in its middle, are listed
with it, and do not change its verdict.

  memprotmd/data/lumens/<entry>.json   lumens, a list for each membrane; the permeation path; what was read
  memprotmd/data/lumens/index.json     what each entry was made from
  memprotmd/data/lumens/filters.json   entries with a plug, and by permeation path, for the search page

An entry is made again when its simulation, its build or VERSION changes.

  python memplug.py SITE OUT [--minutes=M] [--only=pdb_00005era,...] [--force]

Stopped by --minutes it writes OUT/partial, and the workflow starts itself again.
"""
import collections
import difflib
import gzip
import json
import os
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import connected  # noqa: E402
import lumen  # noqa: E402
import snapshot as S  # noqa: E402
from residues import fetch  # noqa: E402

VERSION = 9      # 9: a space is drawn as one way up it (lumen.py); 8: the structure says whether the pore is between the subunits or in each; 7: steep paths (pore.py), and words in a title no longer move them; 6: plug or pore from the connected way through (connected.py), without names; 5: each lumen's shape, to draw; 4: whether a pore would dry out (dewet.py), and more channels known; 3: how greasy a path's wall is; 2: a channel's path keeps to its pore
SIM = 'memprotmd/dppc/structures/web_vis.pdb'
CIF = 'https://files.rcsb.org/download/%s.cif.gz'
WATER = 1.4      # Å, its radius
REACH = 2.5, 40.0        # Å: how far a missing start can go for each residue of it, and at most
FIT = 3.0        # Å: median distance of the model's CA atoms from the deposited assembly's, laid on it
COVER = 0.8      # of a model's residues must have the deposited protein within 6 Å, or some copies would lack their cofactors
# by the names the PDB gives them; the quinones that move in and out of the membrane are not among them
COFACTOR = re.compile(r'chlorophyll|chlorin\b|pheophytin|\bheme\b|\bhaem\b|porphyrin|bilin\b|caroten|xanthin|lutein|lycopene|spheroiden|spirillox|rhodopin|'
                      r'retinal\b|plastoquinone|phylloquinone|\bflavin|riboflavin|cobalamin|iron.sulfur|fe\d?[-/]s\d? ', re.I)
CODES = set('CLA CL0 CL7 CHL BCL BCB BPH BPB PHO F6C G9R KC1 KC2 HEM HEC HEA HEB HAS HEO HDD SF4 FES F3S FAD FMN RBF RET LYR BCR LUT XAT NEX SPO SPN NS5 CRT LYC PID '
            'DD6 A86 UIX IHT ECH PQN PL9 CNC B12 COH'.split())
# lipids whose tails are branched, or often cut short in the model
GREASY = re.compile(r'ubiquinone|menaquinone|rhodoquinone|cardiolipin|phosphatidyl|glycero-3-phospho|sphingo|ceramide', re.I)
STEROL = set('CLR Y01 CHD ERG LAN CLL AJP'.split())
WATERS = {'HOH', 'DOD'}
ION = set('K NA CA CL MG BR RB CS TL BA SR LI IOD ZN MN CD NO3 F'.split())
# from the solution or the crystal, or sugars on the protein's outside: not worth naming
EXTRA = set('UNX UNL GOL EDO PEG PG4 PGE P6G 1PE 2PE PE8 12P 15P PG0 SO4 PO4 ACT NAG BMA MAN FUC MES TRS EPE CIT FLC MPD DMS TLA HED BTB'.split())


def read(text):
    """(protein [(name, [(atom, xyz)])], the chain each residue is given, lipids [(molecule, 'tail', atom, xyz)], phosphorus heights, whether each faces up,
    each lipid's residue name and number), heavy atoms."""
    prot, named, mols, called, last = [], [], [], [], None
    for l in text.splitlines():
        if l[:6] not in ('ATOM  ', 'HETATM'):
            continue
        atom, res = l[12:16].strip(), l[17:20].strip()
        if (l[76:78].strip() or atom.lstrip('0123456789')[:1]).upper() == 'H' or atom.lstrip('0123456789')[:1] == 'H':
            continue
        try:
            x = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
        except ValueError:
            continue
        key = l[17:27]
        if res in S.ONE:
            if key != last or atom == 'N':
                prot.append((res, []))
                named.append(l[21])
            prot[-1][1].append((atom, x))
        else:
            if key != last:
                mols.append([])
                called.append((l[17:21].strip(), l[22:26].strip()))
            mols[-1].append((atom, x))
        last = key
    lip, heads, up, tags = [], [], [], []
    for m, tag in zip(mols, called):
        p = [x for a, x in m if a.lstrip('0123456789')[:1] == 'P']
        if len(m) < 20 or not p:
            continue
        lip += [(len(heads), 'tail', a.lstrip('0123456789'), x) for a, x in m]
        heads.append(p[0][2])
        tags.append(tag)
        up.append(p[0][2] > np.mean([x[2] for _, x in m]))
    return prot, named, lip, np.array(heads), np.array(up, bool), tags


def bilayers(heads, up, double):
    """[(centre, half its thickness)]"""
    if min(up.sum(), (~up).sum()) < 10:
        raise ValueError('no bilayer')
    parts = [np.ones(len(heads), bool)]
    if double:
        top = np.zeros(len(heads), bool)
        for way in (True, False):
            z = np.sort(heads[up == way])
            k = int(np.argmax(np.diff(z)))
            if z[k + 1] - z[k] < 15:
                raise ValueError('the two membranes are not apart')
            top |= (up == way) & (heads > (z[k] + z[k + 1]) / 2)
        parts = [~top, top]
    out = []
    for p in parts:
        hi, lo = np.median(heads[p & up]), np.median(heads[p & ~up])
        if not 25 < hi - lo < 55:
            raise ValueError('bilayer thickness %.1f Å' % (hi - lo))
        out.append((float(hi + lo) / 2, float(hi - lo) / 2))
    return out


def tail(heavy):
    """The longest open run of plain carbons, an acyl or alkyl chain: not one in a ring, as in sugars and most drugs."""
    if len(heavy) < 6:
        return 0
    x = np.array([p for _, p in heavy])
    d = np.linalg.norm(x[:, None] - x[None], axis=2)
    near = (d < 1.75) & (d > 0.8)
    carbon = np.array([e == 'C' for e, _ in heavy])
    # take off loose ends until none is left: what stays is rings and what joins them
    left = near.copy()
    while True:
        ends = np.flatnonzero(left.sum(1) == 1)
        if not len(ends):
            break
        left[ends] = left[:, ends] = False
    plain = carbon & (near.sum(1) <= 2) & ~(near & ~carbon).any(1) & (left.sum(1) == 0)
    best = 0
    for start in np.flatnonzero(plain):
        seen, at = {start}, start
        while True:
            step = [k for k in np.flatnonzero(near[at] & plain) if k not in seen]
            if not step:
                break
            at = step[0]
            seen.add(at)
        best = max(best, len(seen))
    return best

def deposited(raw):
    """Assembly 1 of a deposited structure: ([(chain, names, numbers, CA)], cofactor atoms [(element, xyz)], [(name, positions)] of
    lipids, of ligands, and of each water and ion)"""
    import gemmi
    block = gemmi.cif.read_string(gzip.decompress(raw).decode('utf-8', 'replace') if raw[:2] == b'\x1f\x8b' else raw.decode('utf-8', 'replace')).sole_block()
    said = {r.str(0): r.str(1) for r in block.find('_chem_comp.', ['id', 'name'])}
    st = gemmi.make_structure_from_block(block)
    st.setup_entities()
    if st.assemblies:
        if sum(len(g.operators) for g in st.assemblies[0].generators) > 60:
            raise ValueError('a very large assembly')
        st.transform_to_assembly(st.assemblies[0].name, gemmi.HowToNameCopiedChain.Dup)
    chains, solid, lipids, ligands, wet = [], [], [], [], []
    for ch in st[0]:
        names, nums, ca = [], [], []
        for r in ch:
            heavy = [(a.element.name, a.pos.tolist()) for a in r if a.element.name not in ('H', 'D')]
            name = r.name
            if r.entity_type == gemmi.EntityType.Polymer:
                at = next((a.pos.tolist() for a in r if a.name == 'CA'), None)
                if at:
                    names.append(name)
                    nums.append(str(r.seqid).strip())
                    ca.append(at)
                if name in CODES:                 # lysine with its retinal
                    solid += heavy
            elif name in WATERS or name in ION:
                wet += [('water' if name in WATERS else name, np.array([x])) for _, x in heavy[:1]]
            elif name in EXTRA or not heavy:
                if name == 'UNL' and len(heavy) > 5:
                    lipids.append((name, np.array([x for _, x in heavy])))
            elif name in CODES or COFACTOR.search(said.get(name, '')):
                solid += heavy
            elif name in STEROL or GREASY.search(said.get(name, '')) or tail(heavy) >= 5:
                lipids.append((name, np.array([x for _, x in heavy])))
            elif len(heavy) > 7:
                ligands.append((name, np.array([x for _, x in heavy])))
        if len(ca) > 20:
            chains.append((ch.name, names, nums, np.array(ca)))
    return chains, solid, lipids, ligands, wet


def lay(chains, sets):
    """(distance, turn, shift, how much of the model is covered) that lays the deposited chains on the model's (SETS:
    [(names, CA)]), or None. The model may hold only some of the assembly's copies, so it is the model that must be covered."""
    names, xyz = max(sets, key=lambda s: len(s[0]))
    model, every, best = np.concatenate([x for _, x in sets]), np.concatenate([c[3] for c in chains]), None
    tree = cKDTree(every)
    for _, theirs, _, ca in chains:
        blocks = difflib.SequenceMatcher(None, theirs, names, autojunk=False).get_matching_blocks()
        pairs = [(b.a + i, b.b + i) for b in blocks if b.size >= 4 for i in range(b.size)]
        if len(pairs) < min(30, 0.5 * len(names)):
            continue
        q, t = lumen.onto(ca[[i for i, _ in pairs]], xyz[[i for _, i in pairs]])
        far = tree.query((model - t) @ q)[0]
        d = float(np.median(far))
        if best is None or d < best[0]:
            best = (d, q, t, float((far < 6).mean()))
    return best if best and best[0] <= FIT else None


def make(text, cif, double=False, channel=False, way=True, needs=False):
    """An entry's record. NEEDS: it has cofactors, so it cannot do without the deposited structure."""
    prot, named, lip, heads, up, tags = read(text)
    if len(prot) < 20 or not len(heads):
        raise ValueError('no protein or no lipids')
    where = [i for i, (_, a) in enumerate(prot) if 'CA' in dict(a)]
    ca = np.array([dict(prot[i][1])['CA'] for i in where])
    names = [lumen.SCALE['same'].get(prot[i][0], prot[i][0]) for i in where]
    # many simulations' files name no chains: copies are then told apart by a gap, or by the sequence starting again
    groups = lumen.units(names, ca, [named[i] for i in where])
    sets = [([names[i] for i in u], ca[u]) for u in groups]
    unit = np.full(len(prot), -1)
    for n, u in enumerate(groups):
        unit[[where[i] for i in u]] = n
    num, solid, resolved, ligands, wet, fitted = [''] * len(prot), [], [], [], [], False
    if cif:
        try:
            chains, solid, resolved, ligands, wet = deposited(cif)
            laid = lay(chains, sets) if chains and sets else None
        except (ValueError, RuntimeError, IndexError):
            laid = None
        if laid and needs and laid[3] < COVER:
            laid = None
        if laid:
            _, q, t, _ = laid
            fitted = True
            theirs = np.concatenate([c[3] for c in chains]) @ q.T + t
            label = [v for c in chains for v in c[2]]
            d, k = cKDTree(theirs).query(ca)
            for i, a, b in zip(where, d, k):
                if a < 4:
                    num[i] = label[b]
            solid = [(e, tuple(q @ np.array(x) + t)) for e, x in solid]
            resolved, ligands, wet = ([(n, x @ q.T + t) for n, x in s] for s in (resolved, ligands, wet))
    if not fitted:
        if needs:
            raise ValueError('its cofactors could not be put back')
        solid, resolved, ligands, wet = [], [], [], []
    cid = [str(u) for u in unit]
    kind, same = {}, {'-1': '-1'}
    for n, (q, _) in enumerate(sets):
        same[str(n)] = kind.setdefault(tuple(q), str(n))
    out, ways, channels = {'lumens': [], 'through': []}, [], []
    for mid, half in bilayers(heads, up, double):
        z = lambda x: (x[0], x[1], x[2] - mid)      # noqa: E731
        near = [(e, z(x)) for e, x in solid if abs(x[2] - mid) < half + 5]
        shift = lambda s: [(n, x - [0, 0, mid]) for n, x in s]      # noqa: E731
        found, held, plugs = lumen.judge([(r, [(a, z(x)) for a, x in at]) for r, at in prot], [(n, p, a, z(x)) for n, p, a, x in lip], half, cid,
                                         near, shift(resolved), shift(ligands), shift(wet))
        # the way through the protein's own middle is a pore or a plug from end to end (connected.py), and so is every space on it
        main = connected.through(prot, cid, mid, half)
        on = {f['kin'] for f in found if main and f['is'] != 'narrow' and connected.joined(f['way'], main['way'], main['reach'])}
        # greasy from end to end, but is there room for a lipid? A shut pore can be as greasy and hold none
        sizes = {k: [float(np.median([f[v] for f in found if f['kin'] == k])) for v in ('r', 'core')] for k in on}
        packed = bool(main) and main['by'] == 'ring'
        wide = {k: packed or r >= lumen.PLUG and lumen.chance(r, core) >= lumen.SURE for k, (r, core) in sizes.items()}
        tm = {str(n) for n, (_, x) in enumerate(sets) if (x[:, 2] < mid - 8).any() and (x[:, 2] > mid + 8).any()}
        if channel == 'subunit' and max((connected.crossings(x[:, 2] - mid) for n, (_, x) in enumerate(sets) if str(n) in tm), default=0) < 4:
            channel = True                 # too few helices or strands in any chain for a pore of its own
        # where the subunits turn about an axis the structure says whether the pore is between them or in each, and not the name
        place = main and main['place']
        if channel and place:
            said = 'subunit' if channel == 'subunit' else 'middle'
            if said != place:
                out['said'] = said
            channel = 'subunit' if place == 'subunit' else True
        begins = first_modelled(cid, num, same, tm)
        if begins and any(f['is'] != 'narrow' for f in found):
            out['begins'] = begins[0]
        # greasy, but without the part of each subunit that may line it: no telling
        unsure = bool(begins and main and main['place'] == 'middle' and main['is'] == 'plug' and missing(begins, prot, main['way'], mid, half))
        plugged = packed or bool(main) and main['is'] == 'plug' and any(wide.values())
        for f in found:
            if f['kin'] in on:
                f['on'] = True
                f['what'] = 'pore' if main['is'] == 'pore' else ('unsure' if unsure else 'plug') if wide[f['kin']] else ''
            elif packed:
                f['what'] = ''             # gaps between the ring and what is beside it
        # a name says that a shut path is worth showing and, where there is no axis, whether to look in each subunit
        known = 'subunit' if channel == 'subunit' else True if main and main['is'] == 'pore' else bool(channel) and not plugged
        # the lipids inside them, to pick out in 3D; large files number their lipids round again, and then they cannot be
        inside = [tags[m] for f in found if f['is'] != 'narrow' for m in f['held']]
        out.setdefault('inside', []).extend([n, int(i)] for n, i in inside if tags.count((n, i)) == 1 and i.isdigit())
        if way:
            blocks = [a for a in lip if a[0] not in held] + [(-1, 'tail', 'C', (x, y, h + mid)) for x, y, h in plugs] + [(-1, 'tail', e, x) for e, x in solid]
            if plugged:                        # its other paths, such as those up each subunit, do not run through the plug
                blocks += [(-1, 'tail', 'C', (p[0], p[1], p[2] + mid)) for f in found if f.get('what') == 'plug' for p in f['way']]
            w = None if plugged and not known and place != 'subunit' else S.way_through(prot, blocks, mid, cid, num, same, tm, known)
            if w and not known and (polar(w, prot, mid, half) or 0) < connected.POLAR:
                w = None                       # greasy from end to end: nothing permeates it
            if w and not channel and w['min'] < WATER:
                w, known = None, False         # too narrow for water, and nothing says that it opens
            if w and (not main or place == 'subunit'):
                if known == 'subunit' and place:   # the other subunits' are where this one comes to, turned about the axis
                    w['turn'] = [main['n'], *(round(float(v), 1) for v in main['axis'][:2])]
                at = np.array([x[:3] for x in w['way']]) - (0, 0, mid)
                with_it = {f['kin'] for f in found if f['is'] != 'narrow' and f['kin'] not in on and connected.joined(f['way'], at)}
                for f in found:                # a pore is never joined to a plug
                    if f['kin'] in with_it:
                        f['what'] = 'pore' if known else ''
            ways.append(w)
            channels.append(bool(known and w))
        # what is off the way through is judged by itself
        out['lumens'].append(lumen.together(found))
        out['through'].append(main and {**{k: main[k] for k in ('is', 'polar', 'by', 'place') if main[k] is not None}, 'at': np.median(main['way'][:, :2], axis=0).round(1).tolist()})
        for f in out['lumens'][-1]:
            f.update({'ways': [[[*w[:2], round(w[2] + float(mid), 2), *w[3:]] for w in way] for way in f['ways']]} if 'ways' in f else {})
    out['channel'] = any(channels)
    if ways and all(ways):
        out['pore'] = min(ways, key=lambda w: w['min'])
        if double:
            out['pore'] = dict(out['pore'], way=[x for w in ways for x in w['way']], both=True)
    if solid:
        out['cofactors'] = True
    out['fitted'] = fitted
    return out


def polar(w, prot, mid, half):
    """How polar the most polar stretch of a measured path is."""
    xyz, element = connected.atoms(prot, mid)
    way = np.array(w['way'])
    return connected.polar(way[:, :3] - (0, 0, mid), way[:, 3], xyz, element, half)


def first_modelled(cid, num, same, tm):
    """The residue a ring of five or more alike subunits starts at, where that is 11 to 60, and where in the list those residues
    are: what comes before can line it."""
    start = {}
    for i, (c, n) in enumerate(zip(cid, num)):
        if c in tm and re.fullmatch(r'\d+', n):
            start.setdefault(c, (int(n), i))
    kinds = collections.defaultdict(list)
    for c, v in start.items():
        kinds[same[c]].append(v)
    kinds = [v for v in kinds.values() if len(v) >= 5]
    first = min(kinds, key=min, default=None)         # a chain in pieces starts with its first
    return (min(first)[0], [i for _, i in first]) if first and 10 < min(first)[0] <= 60 else None


def missing(begins, prot, way, mid, half):
    """Do the subunits start at the membrane and near enough to the way through for what is missing to line it?"""
    at = np.array([dict(prot[i][1])['CA'] for i in begins[1]]) - (0, 0, mid)
    near = way[np.abs(way[None, :, 2] - at[:, None, 2]).argmin(1)]
    return bool(np.median(np.hypot(*(at - near)[:, :2].T)) < min(REACH[0] * (begins[0] - 1), REACH[1]) and np.median(np.abs(at[:, 2])) < half + 8)


def cofactors(site, pid):
    try:
        ref = json.load(open(os.path.join(site, 'data', 'entries', pid + '.json')))['ref']
    except (OSError, KeyError, ValueError):
        return False
    return any(str(l.get('ligand_id')).upper() in CODES or COFACTOR.search(l.get('description') or '') for l in ref.get('ligands') or [])


def work(args):
    pid, source, path, (way, channel), needs, until = args
    if time.time() > until:
        return pid, None, 'later'
    try:
        double = False
        if source == 'sim':
            text = S.get(S.BUCKET + pid + '/' + SIM)
        else:
            meta = json.loads(S.get(S.BUCKET + pid + '/' + S.BUILT + '/metadata.json') or b'{}')
            if meta.get('status') != 'validated':
                return pid, None, 'no CCD2MD system'
            if any((meta.get('membrane') or {}).get('curvature') or ()):
                return pid, 'curved', None
            double = S.shape(meta) == 'double'
            text = S.get(S.BUCKET + pid + '/' + S.BUILT + '/' + ((meta.get('viewer') or {}).get('path') or ''))
        if not text:
            return pid, None, 'no structure yet'
        code = pid[-4:] if pid.startswith('pdb_0000') else pid
        cif = fetch(CIF % code)
        if needs and not cif:
            return pid, None, 'no deposited structure yet'
        out = make(text.decode('utf-8', 'replace'), cif, double, channel, way, needs)
        out['from'] = source
        with open(path, 'w') as f:
            json.dump(out, f, separators=(',', ':'))
        return pid, 'made', None
    except Exception as e:                    # one bad file must not stop the run
        return pid, None, '%s: %s' % (type(e).__name__, str(e)[:120])


def main(site, build, minutes=150.0, only=None, force=False):
    began = time.time()
    data = json.load(open(os.path.join(site, 'data', 'index.json')))
    pending, entries = set(data.get('pending') or []), [r[0] for r in data['pdb']]
    base = os.path.join(site, 'data', 'lumens')
    index = os.path.join(base, 'index.json')
    os.makedirs(base, exist_ok=True)
    os.makedirs(build, exist_ok=True)
    old = json.load(open(index))['made'] if os.path.exists(index) else {}
    read_json = lambda p, k: json.load(open(p)).get(k) or {} if os.path.exists(p) else {}      # noqa: E731
    builds = read_json(os.path.join(site, 'data', 'snapshot', 'index.json'), 'entries')
    double = set(read_json(os.path.join(site, 'data', 'snapshot', 'filters.json'), 'shape').get('double') or [])
    sims = read_json(os.path.join(HERE, 'residues_state.json'), 'sims')
    want = {p: ('%d|ccd2md|%s' % (VERSION, builds.get(p, '').split('|')[-1]) if p in pending or p in double else '%d|sim|%s' % (VERSION, sims.get(p, ''))) for p in entries}
    todo = [p for p in entries if (not only or p in only) and (force or old.get(p, '').rstrip('!') != want[p]) and not (p in pending and p not in builds)]
    # what people look for first: proteins in two membranes, then the newest
    todo.sort(key=lambda p: p not in double)
    made, why, late = {p: r for p, r in old.items() if p in want}, collections.Counter(), 0
    until = began + 60 * minutes
    with ProcessPoolExecutor(4) as ex:
        jobs = [(p, want[p].split('|')[1], os.path.join(base, p + '.json'), S.path_rules(site, p), cofactors(site, p), until) for p in todo]
        for p, done, note in ex.map(work, jobs, chunksize=2):
            if note == 'later':
                late += 1
                continue
            if note and note.startswith('no '):
                made.pop(p, None)                                      # not there, or not answering: looked for again next time
            else:
                made[p] = want[p] + ('' if done == 'made' else '!')   # !: tried, and nothing to show until something changes
            if done != 'made' and os.path.exists(os.path.join(base, p + '.json')):
                os.remove(os.path.join(base, p + '.json'))
            if note:
                why[note] += 1
                print('  not made: %s  %s' % (p, note))
    plugs, dry, paths = [], [], {'wide': [], 'narrow': [], 'closed': []}
    for name in sorted(os.listdir(base)):
        p = name[:-5]
        if not name.startswith('pdb_'):
            continue
        if p not in made:
            os.remove(os.path.join(base, name))
            continue
        d = json.load(open(os.path.join(base, name)))
        if any(v.get('what') == 'plug' for part in d['lumens'] for v in part):
            plugs.append(p)
        if d.get('pore'):
            if (d['pore'].get('dewet') or {}).get('dry'):
                dry.append(p)
            paths['closed' if d['pore'].get('closed') else 'narrow' if d['pore']['min'] < 1.4 else 'wide'].append(p)
    new = json.dumps({'version': VERSION, 'made': dict(sorted(made.items()))}, separators=(',', ':'))
    with open(os.path.join(base, 'filters.json'), 'w') as f:
        json.dump({'plug': plugs, 'dry': dry, 'pore': paths}, f, separators=(',', ':'))
    import pairs
    if pairs.main(site) or (todo and len(todo) > late):
        open(os.path.join(build, 'changed'), 'w').close()
    with open(index, 'w') as f:
        f.write(new)
    if late:
        open(os.path.join(build, 'partial'), 'w').close()
    print('Plug or pore: %d entries looked at, %d without a result, %d left for the next run; %d of %d done' % (len(todo) - late, sum(why.values()), late, len(made), len(entries)))
    return 0


if __name__ == '__main__':
    a = [x for x in sys.argv[1:] if not x.startswith('--')]
    opt = dict(x[2:].split('=', 1) if '=' in x else (x[2:], '1') for x in sys.argv[1:] if x.startswith('--'))
    sys.exit(main(a[0], a[1], float(opt.get('minutes', 150)), set(opt['only'].split(',')) if 'only' in opt else None, 'force' in opt))
