#!/usr/bin/env python3
"""Topology, snake plots and top views for entries with no MemProtMD simulation yet, from their CCD2MD DPPC system.

The site draws those plots from a per-residue table of secondary structure, position and lipid contact. An entry
waiting for its simulation (index.json "pending") has no such table, so this makes a stand-in from the one frame of
its built system (ccd2md/dppc in the bucket, the file the 3D view shows, so heights and which way up agree with it):

  memprotmd/data/snapshot/<entry>.json   per chain: residue names and numbers, DSSP, CA position (z from the bilayer
                                         centre) and closeness to lipid and water; the bilayer's thickness
  memprotmd/data/snapshot/index.json     the entries that have one, with the build each came from

Closeness to lipid is 1 within 4 Å of a lipid's heavy atoms, 0 beyond 8 Å and linear between; to water, 1 within 3 Å
and 0 beyond 6 Å, from the full system (structure.pdb), as the 3D view's file has no water. Both are averaged over
chains with the same sequence. It is not a share of simulation time, and the lipids have hardly relaxed, so the site labels it as the
starting snapshot, and the Statistics page and alignments do not read these files.

Checked on 56 entries that also have a 1 µs simulation (26 December 2026): 770 of the 775 membrane-spanning segments
found, residue depths within 2.5 Å (median), 86% agreement on which residues in the membrane face lipid, and 81% on
which residues face solvent (77% of those in the membrane; about 65% would agree by chance).

To keep the files small, a chain's columns are packed (app.js snapData unpacks them): "res" one-letter names; "num"
runs of residue numbers, "31:78,79A"; "xyz" two characters a value (see pack()); closeness one letter a residue, "A" (0)
to "U" (1) in 21 levels. "order" lists the system's residues in file order as [chain, first residue, count, copy], which
is how the 3D view's files number them.

In a curved membrane (metadata.json membrane.curvature) heights are measured along its normal, in MemPrO's frame, which is
that of the 3D view's file for these entries; no permeation path is looked for.

With two membranes (metadata.json membrane.membranes) each chain's heights are from the centre of the membrane it sits in.
Where the same protein is in both (a gap junction), the copies in the upper one are turned over, so that the gap is up in
every chain; no permeation path is looked for.

An entry's file is made again when its build changes, and removed once its simulation is on the site.

  python snapshot.py SITE [--only=pdb_000022re,...] [--force]
"""
import collections
import csv
import difflib
import gzip
import io
import json
import os
import re
import sys
import tempfile
import time
import urllib.error
import urllib.request
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from align import tm_spans  # noqa: E402  (the site's own rules for membrane elements)
from residues import fetch  # noqa: E402
import pore  # noqa: E402
import lumen  # noqa: E402
import dewet  # noqa: E402
sys.path.insert(0, os.path.join(HERE, '..', '..', 'tools', 'memprotmd-weekly'))
import curved  # noqa: E402

VERSION = 3   # 3: channels whose permeation path is shut; 2: placement and permeation path
BUCKET = 'https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/'
BUILT = 'ccd2md/dppc'
ONE = dict(ALA='A', ARG='R', ASN='N', ASP='D', CYS='C', GLN='Q', GLU='E', GLY='G', HIS='H', ILE='I', LEU='L', LYS='K', MET='M', PHE='F',
           PRO='P', SER='S', THR='T', TRP='W', TYR='Y', VAL='V', HSD='H', HSE='H', HSP='H', CYX='C', MSE='M')
# pigments: the built systems leave cofactors out, and the space these fill would look like a pore
PIGMENTS = set('CLA CL0 CL7 CHL BCL BCB BPH BPB PHO BCR KC1 KC2 F6C G9R'.split())
WAY = 1.15                 # Å: narrower than this, a permeation path is shut, and shown only for a channel
DIGITS = ''.join(chr(c) for c in range(35, 127) if c != 92)     # 91 characters that JSON leaves alone
HEAD = set('N C11 C12 C13 C14 C15 P O11 O12 O13 O14'.split())
GLYCEROL = set('C1 C2 C3 O21 O22 O31 O32 C21 C31'.split())
LIPID, WATER = (4.0, 8.0), (3.0, 6.0)       # Å: full closeness within the first, none beyond the second
SAME = 0.95                # of residues shared, for two chains to count as copies


def read_system(text):
    """(residues, lipids): [(name, [(atom, xyz)])] and [(lipid, part, atom, xyz)], heavy atoms only."""
    prot, lip, cur, last, n = [], [], None, None, -1
    for l in text.splitlines():
        if not l.startswith('ATOM'):
            continue
        res, atom = l[17:21].strip(), l[12:16].strip()
        if atom.lstrip('0123456789')[:1] == 'H':
            continue
        xyz = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
        if res in ONE:
            key = (l[21:27], res)
            if key != cur or atom == 'N':     # the backbone N opens every residue
                prot.append((res, []))
                cur = key
            prot[-1][1].append((atom, xyz))
        elif res == 'DPPC':
            if l[21:27] != last or atom == 'N':
                n, last = n + 1, l[21:27]
            lip.append((n, 'head' if atom in HEAD else 'glycerol' if atom in GLYCEROL else 'tail', atom, xyz))
    return prot, lip


def bilayer(lip, beside=None):
    """Centre and phosphate-to-phosphate thickness, and which lipids are in the upper leaflet. BESIDE limits the first two
    to these lipid atoms' lipids: away from the protein a curved membrane levels out, and has other heights."""
    owner = np.array([a[0] for a in lip])
    z = np.array([a[3][2] for a in lip])
    n = owner.max() + 1
    tail = np.array([a[1] == 'tail' for a in lip])
    mean = np.bincount(owner[tail], z[tail], n) / np.maximum(1, np.bincount(owner[tail], minlength=n))
    p = np.full(n, np.nan)
    for i, _, atom, xyz in lip:
        if atom == 'P':
            p[i] = xyz[2]
    if np.isnan(p).any():
        raise ValueError('a lipid has no phosphorus')
    up = p > mean
    use = np.ones(n, bool) if beside is None else np.isin(np.arange(n), owner[beside])
    if min((up & use).sum(), (~up & use).sum()) < 5:
        raise ValueError('too few lipids beside the protein')
    hi, lo = float(np.median(p[up & use])), float(np.median(p[~up & use]))
    if not 25 < hi - lo < 55:
        raise ValueError('bilayer thickness %.1f Å' % (hi - lo))
    return (hi + lo) / 2, hi - lo, up[owner]


def near(prot, xyz, limits, box=None):
    """Each residue's closeness (0 to 1) to a set of atoms, from its nearest heavy atom."""
    from scipy.spatial import cKDTree
    full, none = limits
    atoms = np.array([x for _, at in prot for _, x in at])
    owner = np.array([i for i, (_, at) in enumerate(prot) for _ in at])
    if box is not None:
        atoms, xyz = np.mod(atoms, box), np.mod(xyz, box)
    d, _ = cKDTree(xyz, boxsize=box).query(atoms, distance_upper_bound=none)
    best = np.full(len(prot), none)
    np.minimum.at(best, owner, np.minimum(d, none))
    return np.clip((none - best) / (none - full), 0, 1)


def lipids_near(prot, lip, upper):
    xyz = np.array([a[3] for a in lip])
    part = np.array([a[1] for a in lip])
    return {k: near(prot, xyz[m], LIPID) for k, m in (('lipids', part != ''), ('tail', part == 'tail'), ('head', part == 'head'),
                                                     ('upper', upper), ('lower', ~upper))}


def water_near(full, names):
    """Closeness to water in the full system, whose residues must be those of the 3D view's file."""
    prot, _ = read_system(full)
    if [p[0] for p in prot] != names:
        raise ValueError('the full system lists other residues')
    box = next(np.array([float(l[a:a + 9]) for a in (6, 15, 24)]) for l in full.splitlines() if l.startswith('CRYST1'))
    water = np.array([(float(l[30:38]), float(l[38:46]), float(l[46:54])) for l in full.splitlines()
                      if l[17:20] == 'SOL' and l[12:16].strip().startswith('O')])
    if not len(water):
        raise ValueError('no water in the full system')
    return near(prot, water, WATER, box)


def pack(values):
    """Å to the nearest 0.1 as two characters each, from -414.0; the last pair stands for a missing value."""
    out = []
    for v in values:
        n = 91 * 91 - 1 if v is None else int(round(v * 10)) + 4140
        if not 0 <= n < 91 * 91 or (v is not None and n == 91 * 91 - 1):
            raise ValueError('a coordinate is out of range: %s' % v)
        out.append(DIGITS[n // 91] + DIGITS[n % 91])
    return ''.join(out)


def runs(nums):
    out = []
    for n in nums:
        if out and n.lstrip('-').isdigit() and out[-1][1] is not None and int(n) == out[-1][1] + 1:
            out[-1][1] = int(n)
        else:
            out.append([n, int(n) if n.lstrip('-').isdigit() else None])
    return ','.join(a if b is None or str(b) == a else '%s:%d' % (a, b) for a, b in out)


def dssp(prot, chain):
    import mdtraj
    with tempfile.TemporaryDirectory() as tmp:
        path, n, prev = os.path.join(tmp, 'p.pdb'), 0, None
        with open(path, 'w') as f:
            for i, (res, at) in enumerate(prot):
                if prev is not None and chain[i] != prev:
                    f.write('TER\n')
                prev = chain[i]
                for a, x in at:
                    n += 1
                    f.write('ATOM  %5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f  1.00  0.00           %s\n' % (
                        n % 100000, ' ' + a if len(a) < 4 else a, res[:3], chr(65 + chain[i] % 26), i % 10000, *x, a[0]))
            f.write('END\n')
        s = mdtraj.compute_dssp(mdtraj.load(path, standard_names=False), simplified=False)[0]
    if len(s) != len(prot):
        raise ValueError('DSSP gave %d residues for %d' % (len(s), len(prot)))
    return [c if len(c) == 1 else ' ' for c in s]


def copies(first):
    """Chains with the same sequence and numbering: {chain: the first such chain}."""
    out = {}
    for c, keys in first.items():
        out[c] = next((o for o in dict.fromkeys(out.values())
                       if len(keys & first[o]) >= SAME * max(len(keys), len(first[o]))), c)
    return out


def laid_flat(prot, lip, bend):
    """The system with its curved membrane laid flat: each z becomes the height above the midplane."""
    flat = lambda x: (x[0], x[1], float(curved.height(np.array(x), bend)))
    return [(r, [(a, flat(x)) for a, x in at]) for r, at in prot], [(n, k, a, flat(x)) for n, k, a, x in lip]


def by_protein(prot, lip, far=15.0):
    """Which lipid atoms are within FAR A of the protein."""
    from scipy.spatial import cKDTree
    atoms = np.array([x for _, at in prot for a, x in at if a == 'CA'])
    return cKDTree(atoms).query(np.array([a[3] for a in lip]), distance_upper_bound=far)[0] < far


def z_of(owner, z, part):
    """Each lipid's mean z over PART of its atoms."""
    n = owner.max() + 1
    return np.bincount(owner[part], z[part], n) / np.maximum(1, np.bincount(owner[part], minlength=n))


def two_bilayers(prot, lip, cid, same):
    """(each residue's bilayer centre, whether its chain is turned over, mean thickness, lipid atoms facing up)"""
    owner, z = np.array([a[0] for a in lip]), np.array([a[3][2] for a in lip])
    mean = np.bincount(owner, z) / np.maximum(1, np.bincount(owner))
    tail = np.array([a[1] == 'tail' for a in lip])
    faces = z_of(owner, z, ~tail) > z_of(owner, z, tail)          # head above tail
    # the leaflets that face up are far apart, one to a membrane, as are those that face down, even where the membranes
    # touch (the junctional aquaporins)
    top = np.zeros(len(mean), bool)
    for way in (True, False):
        order = np.sort(mean[faces == way])
        k = int(np.argmax(np.diff(order))) if len(order) > 1 else 0
        if len(order) < 2 or order[k + 1] - order[k] < 15:
            raise ValueError('the two membranes are not apart')
        top |= (faces == way) & (mean > (order[k] + order[k + 1]) / 2)
    high = top[owner]
    upper, mids, thick = np.zeros(len(lip), bool), [], []
    for side in (False, True):
        part = [a for a, h in zip(lip, high) if h == side]
        number = {o: i for i, o in enumerate(dict.fromkeys(a[0] for a in part))}
        mid, t, up = bilayer([(number[a[0]],) + a[1:] for a in part])
        upper[high == side] = up
        mids.append(mid)
        thick.append(t)
    ca = np.array([dict(at).get('CA', (np.nan,) * 3)[2] for _, at in prot])
    # a chain copy (one name can cover several, in both membranes) is a run of residues in the file
    copy, begun = [], set()
    for i, c in enumerate(cid):
        if not i or c != cid[i - 1] or np.linalg.norm(np.subtract(prot[i][1][0][1], prot[i - 1][1][0][1])) > 40:
            begun.add(i)
        copy.append(len(begun))
    copy, where = np.array(copy), {}
    for n in np.unique(copy):
        h = ca[copy == n]
        inside = [int(np.sum(np.abs(h - m) < 15)) for m in mids]
        where[n] = int(np.argmax(inside)) if max(inside) else int(np.nanargmin([np.nanmedian(np.abs(h - m)) for m in mids]))
    side = np.array([where[n] for n in copy])
    found = collections.defaultdict(set)
    for c, s, h in zip(cid, side, ca):
        if abs(h - mids[s]) < 15:
            found[same[c]].add(s)
    both = {c for c, s in found.items() if len(s) == 2}
    turned = np.array([s == 1 and same[c] in both for c, s in zip(cid, side)])
    if both:
        upper[high] = ~upper[high]
    return np.array(mids)[side], turned, float(np.mean(thick)), upper


def table(system, author_map, full, way=True, channel=False, bend=(0.0, 0.0), double=False):
    """The file for one entry, from its system as shown (PDB), build/author-map.tsv and the full system (PDB)."""
    prot, lip = read_system(system)
    names = list(csv.DictReader(io.StringIO(author_map), delimiter='\t'))
    if not prot or not lip:
        raise ValueError('no protein or no DPPC')
    if len(prot) != len(names):
        raise ValueError('%d residues, %d in the author map' % (len(prot), len(names)))
    shape, way = (prot, lip), way and not any(bend)
    if any(bend):
        prot, lip = laid_flat(prot, lip, bend)
    chain = [int(m['output_chain']) for m in names]
    cid = [m['auth_asym_id'] or '?' for m in names]
    num = [m['auth_seq_id'] + (m['pdbx_PDB_ins_code'] or '').strip('?. ') for m in names]
    first = collections.defaultdict(set)
    for c, k, (res, _) in zip(cid, num, prot):
        first[c].add((k, res))
    same, total = copies(first), collections.defaultdict(list)
    turned = np.zeros(len(prot), bool)
    if double:
        way = False
        mids, turned, thick, upper = two_bilayers(prot, lip, cid, same)
    else:
        mid, thick, upper = bilayer(lip, by_protein(*shape) if any(bend) else None)
        mids = np.full(len(prot), mid)
    ss, close = dssp(shape[0], chain), lipids_near(*shape, upper)      # as built, curved or not
    close['solvent'] = water_near(full, [p[0] for p in prot])
    for i, (c, k) in enumerate(zip(cid, num)):
        total[same[c], k].append(i)
    th = {'bulk_mid': 0, 'annular_mid': 0, 'bulk_thickness': round(thick, 1), 'annular_thickness': round(thick, 1), 'snapshot': True}
    chains, place, order = [], {}, []
    names = list(dict.fromkeys(cid))
    centre = np.mean([x for _, at in prot for a, x in at if a == 'CA'], axis=0)
    for n, c in enumerate(names):
        at = []
        for i in range(len(prot)):
            if cid[i] == c and (n, num[i]) not in place:       # symmetry copies share a chain's name: the first is drawn
                place[n, num[i]] = len(at)
                at.append(i)
        ca = [None if p is None else (p[0] - centre[0], (p[1] - centre[1]) * (-1 if turned[i] else 1),
                                      (p[2] - mids[i]) * (-1 if turned[i] else 1)) for i in at for p in [dict(prot[i][1]).get('CA')]]
        rows = [{'dssp': ss[i], 'z': None if p is None else p[2]} for i, p in zip(at, ca)]
        kinds = [s[3] for s in tm_spans(rows, th)]       # T helix, h half helix, B strand
        helices, strands = kinds.count('T'), kinds.count('B')
        o = {'id': c, 'copies': round(cid.count(c) / len(at)), 'tm_alpha': helices, 'tm_beta': strands,
             'res': ''.join(ONE[prot[i][0]] for i in at), 'num': runs([num[i] for i in at]), 'ss': ''.join(ss[i] for i in at),
             'xyz': pack([None if p is None else v for p in ca for v in ((None,) * 3 if p is None else p)])}
        level = {}
        for k, v in close.items():
            level[k] = [int(round(20 * float(np.mean(v[total[same[c], num[i]]])))) for i in at]
            o[k] = ''.join(chr(65 + x) for x in level[k])
        o['type'] = ('membrane spanning' if helices + strands else 'membrane embedded' if kinds
                     else 'touching' if max(level['lipids']) > 10 else 'no membrane')
        chains.append(o)
    copy, prev = collections.Counter(), None
    for i, (c, k) in enumerate(zip(cid, num)):
        n = names.index(c)
        j = place[n, k]
        copy[n, k] += 1
        if prev == (n, j - 1, copy[n, k]):
            order[-1][2] += 1
        else:
            order.append([n, j, 1, copy[n, k]])
        prev = (n, j, copy[n, k])
    out = {'v': VERSION, 'th': th, 'chains': chains, 'order': order}
    if way:
        found = way_through(prot, lip, mid, cid, num, same, {c['id'] for c in chains if c['tm_alpha'] + c['tm_beta']}, channel)
        if found:
            out['pore'] = found
    return out


def way_through(prot, lip, mid, cid, num, same, tm, channel, plugs=()):
    """The permeation path (pore.py): its radius at each height, its narrowest point and the residues that line it
    there. For any protein when water could nearly pass; for a channel (is_channel) also when it is shut. A selectivity
    filter can be narrower than water even when the channel is open, so it is reported apart and does not decide
    whether the channel is shut."""
    at = np.array([(x[0], x[1], x[2] - mid) for _, a in prot for _, x in a])
    owner = np.array([i for i, (_, a) in enumerate(prot) for _ in a])
    parts = (at, [n.lstrip('0123456789')[0] for _, a in prot for n, _ in a],
             np.array([(x[0], x[1], x[2] - mid) for *_, x in lip]), [a[2][0] for a in lip], 19.0)
    if channel:
        # the gates of some channels are at the membrane's edge or just past it (KcsA's is), so go on a little
        w = channel_way(prot, (*parts[:4], 26.0), owner, mid, cid, same, tm, channel, plugs) or channel_way(prot, parts, owner, mid, cid, same, tm, channel, plugs)
    else:
        w = pore.widest(*parts)
    if not w:
        return None
    way, room = np.array(w['path']), np.array(w['room'])
    out, use = {}, np.ones(len(way), bool)
    if channel:
        z = filter_heights(prot, mid, cid)
        inside = np.zeros(len(way), bool) if z is None else (way[:, 2] > z[0] - 1.5) & (way[:, 2] < z[1] + 1.5)
        if inside.any() and not inside.all():
            k = int(np.argmin(np.where(inside, room, np.inf)))
            out['filter'] = {'min': round(max(0.0, float(room[k])), 2), 'at': round(float(way[k, 2]), 1)}
            use = ~inside
    k = int(np.argmin(np.where(use, room, np.inf)))
    least = float(room[k])
    if least < WAY:
        if not channel:
            return None
        out['closed'] = True
    d, wall = np.linalg.norm(at - way[k], axis=1), lining(way, room, prot, mid)
    # for the 3D view: spheres along the way, about 1 Å apart, in the frame of the system's own file
    beads = [0]
    for i in range(1, len(way)):
        if i == len(way) - 1 or np.linalg.norm(way[i] - way[beads[-1]]) >= 1:
            beads.append(i)
    beside = {}
    for i in np.argsort(d)[:200]:
        if d[i] < max(0, least) + 3.0:
            beside.setdefault((prot[owner[i]][0], num[owner[i]]), 1)
    out.update({'min': round(max(0.0, least), 2), 'at': round(float(way[k, 2]), 1), 'z0': w['z'][0], 'dz': round(w['z'][1] - w['z'][0], 3),
                'r': [None if v is None else round(max(0.0, v), 1) for v in w['r']],
                'way': [[round(float(v), 1) for v in (way[i][0], way[i][1], way[i][2] + mid, max(0, room[i]))] for i in beads],
                'line': ['%s %s' % (a.capitalize(), n) for a, n in list(beside)[:8]]})
    if channel:                    # would it dry out, wide enough or not
        z = filter_heights(prot, mid, cid)
        res = []
        for i, (r, a) in enumerate(prot):
            x = [v for n, v in a if n.lstrip('0123456789')[:1] != 'H']
            if 'CA' in dict(a) and abs(dict(a)['CA'][2] - mid) < 32:
                res.append((i, lumen.SCALE['same'].get(r, r), np.subtract(dict(a)['CA'], (0, 0, mid)), np.mean(x, axis=0) - (0, 0, mid)))
        dry = dewet.predict(way, room, [r[1:] for r in res], z and (z[0] - 1.5, z[1] + 1.5))
        if dry:
            at_ = [res[i][0] for i in dry['at']]
            out['dewet'] = {'score': dry['score'], 'dry': bool(dry['dry']), 'n': dry['n'], 'line': list(dict.fromkeys('%s %s' % (prot[i][0].capitalize(), num[i]) for i in at_))[:12],
                            'at': None if not at_ else round(float(np.mean([dict(prot[i][1])['CA'][2] - mid for i in at_])), 1)}
    if wall is not None:           # by height, as 'r', and for each sphere of the 3D view
        out['wall'] = [round(float(wall[np.abs(way[:, 2] - z).argmin()]), 2) for z in w['z']]
        for b, i in zip(out['way'], beads):
            b.append(round(float(wall[i]), 2))
    return out


def ring(prot, mid, cid, same, tm):
    """The middle of a ring of three or more subunits in the membrane: copies of one chain, or else all of its three
    to seven membrane-spanning chains. None for anything else."""
    unit, k, prev = [], -1, None          # one number per chain copy, as copies can share a name
    for i, (_, a) in enumerate(prot):
        n = dict(a).get('N')
        k += cid[i] != prev or (n is not None and i > 0 and dict(prot[i - 1][1]).get('C') is not None and
                                np.linalg.norm(np.subtract(n, dict(prot[i - 1][1])['C'])) > 40)
        prev = cid[i]
        unit.append(k)
    where = collections.defaultdict(list)
    for i, (_, a) in enumerate(prot):
        ca = dict(a).get('CA')
        if ca is not None and abs(ca[2] - mid) < 15 and cid[i] in tm:
            where[same[cid[i]], cid[i], unit[i]].append(ca[:2])
    centre = {}
    for (s, c, _), v in where.items():
        centre.setdefault((s, c), []).append(np.mean(v, axis=0))
    groups = collections.defaultdict(list)
    for (s, c), v in centre.items():
        groups[s] += v
    best = max(groups.values(), key=len, default=[])
    every = [x for v in groups.values() for x in v]
    use = best if len(best) >= 3 else every if 3 <= len(every) <= 7 else None
    return None if use is None else np.mean(use, axis=0)


FACING = 2.5               # Å from the path's surface that a residue lining it can be
ALONG = 3.0                # Å: how far along the path the lining is averaged


def lining(way, room, prot, mid):
    """How greasy the wall is at each point of a path, on MemProtMD's own scale (lumen.py: the log of each amino acid's
    contact with lipid tails over solvent in the simulations, glycine 0). As in CHAP (Klesse et al., 2019), the residues that
    count are those beside the path whose side chain points at it, averaged along the path."""
    along = np.r_[0, np.cumsum(np.linalg.norm(np.diff(way, axis=0), axis=1))]
    at, score = [], []
    for r, a in prot:
        d = {n: np.array((x[0], x[1], x[2] - mid)) for n, x in a if n.lstrip('0123456789')[:1] != 'H'}
        if 'CA' not in d or np.linalg.norm(way - d['CA'], axis=1).min() > room.max() + 14:
            continue
        side = [x for n, x in d.items() if n not in ('N', 'CA', 'C', 'O', 'OXT', 'OT1', 'OT2')]
        tip = np.mean(side, axis=0) if side else d['CA']
        far = np.linalg.norm(np.array(list(d.values()))[:, None] - way[None], axis=2)
        k = int(np.linalg.norm(way - tip, axis=1).argmin())
        if (far - room).min() - 1.7 > FACING or (side and np.linalg.norm(way[k] - tip) > np.linalg.norm(way - d['CA'], axis=1).min()):
            continue
        at.append(along[k])
        score.append(lumen.SCALE['single'][lumen.SCALE['same'].get(r, r)])
    if len(at) < 4:
        return None
    w = np.exp(-0.5 * ((along[:, None] - np.array(at)[None]) / ALONG) ** 2) + 1e-9
    return w @ np.array(score) / w.sum(1)


def symmetry(prot, mid, cid, tm):
    """The axis the membrane-spanning chains turn about, (x, y, dx, dy) with z from the bilayer's centre, and how many
    chains there are; or None. Each is laid on the first: the turn that does it gives the axis, lean included."""
    unit = collections.defaultdict(lambda: ([], []))
    for i, (r, a) in enumerate(prot):
        if 'CA' in dict(a) and cid[i] in tm:
            x = np.subtract(dict(a)['CA'], (0, 0, mid))
            if abs(x[2]) < 25:
                unit[cid[i]][0].append(r)
                unit[cid[i]][1].append(x)
    units = [(q, np.array(x)) for q, x in unit.values() if len(q) > 15]
    if len(units) < 2:
        return None
    kin = []
    for q, x in units:                # the largest set of chains alike in sequence
        k = [(np.array(p[1])[[b.b + n for b in m for n in range(b.size)]], x[[b.a + n for b in m for n in range(b.size)]])
             for p in units for m in [[b for b in difflib.SequenceMatcher(None, q, p[0], autojunk=False).get_matching_blocks() if b.size > 3]]
             if sum(b.size for b in m) > 0.5 * min(len(q), len(p[0]))]
        kin = max(kin, k, key=len)
    n, lines = len(kin), []
    for theirs, mine in kin:
        a, b = mine.mean(0), theirs.mean(0)
        u, _, v = np.linalg.svd((mine - a).T @ (theirs - b))
        q = v.T @ np.diag([1, 1, np.sign(np.linalg.det(v.T @ u.T))]) @ u.T
        t = b - q @ a
        turn = np.degrees(np.arccos(np.clip((np.trace(q) - 1) / 2, -1, 1)))
        if turn < 25:
            continue
        w, V = np.linalg.eig(q)
        d = np.real(V[:, np.argmin(np.abs(w - 1))])
        d /= np.linalg.norm(d)
        # upright, a turn that n copies could make, with no slide along it
        if abs(d[2]) < 0.85 or abs(turn * n / 360 - round(turn * n / 360)) > 0.15 * n / 2 or abs(t @ d) > 4:
            continue
        p = np.linalg.lstsq(np.eye(3) - q, t, rcond=None)[0]
        d = d / d[2]
        lines.append([*(p[:2] - d[:2] * p[2]), d[0], d[1]])
    return (tuple(np.median(lines, axis=0)), n) if lines else None


def nearest_way(parts, axis, reaches, gain, lowest=pore.LOWEST):
    """The path closest to the axis: one further off only where it is wider by GAIN at its narrowest."""
    best = None
    for reach in reaches:
        w = pore.widest(*parts, axis=axis, reach=reach, lowest=lowest)
        if w and (best is None or w['min'] > best['min'] + gain):
            best = w
    return best


def channel_way(prot, parts, owner, mid, cid, same, tm, channel, plugs):
    """The path through a channel. The widest way across is often not the pore but a gap beside it: behind a selectivity
    filter, through a voltage sensor or between subunits. So the pore's place is settled first. It is on the axis the
    subunits turn about (symmetry), or in the middle of a potassium filter or ring of subunits that are not alike. In
    families whose subunits each have a pore (SUBUNIT), or with a plug in the middle, it is in the middle of a subunit."""
    each = channel == 'subunit'
    if not each:
        turn, hit = symmetry(prot, mid, cid, tm), filter_places(prot, mid, cid)
        axis, reaches = turn[0] if turn else None, (3.0, 6.0) if turn and turn[1] > 2 else (4.0, 8.0)
        if axis is None and len(hit) >= 4 and np.ptp(np.array(hit)[:, :2], axis=0).max() < 25:
            axis, reaches = tuple(np.mean(hit, axis=0)[:2]), (4.0, 8.0)
        if axis is None:
            # nothing to go by but the subunits' middle: the widest way across stands where it is straight and near that
            axis, reaches = ring(prot, mid, cid, same, tm), (5.0, 8.0)
            w = pore.widest(*parts)
            middle = np.array([dict(a)['CA'][:2] for i, (_, a) in enumerate(prot) if cid[i] in tm and 'CA' in dict(a) and abs(dict(a)['CA'][2] - mid) < 15])
            line = w and np.array(w['path'])[:, :2]
            if axis is None or (w and np.ptp(line, axis=0).max() < 10 and np.hypot(*(np.median(line, axis=0) - np.median(middle, axis=0))) < 12):
                return w
        if axis is not None:
            if not any(np.hypot(*np.subtract(p, axis[:2])) < 8 for p in plugs):
                # lipid on the axis is there because the system was built with it: the protein alone says how wide the pore is
                return nearest_way((*parts[:2], np.zeros((0, 3)), [], parts[4]), axis, reaches, 0.5, -1.7)
            each = True
    if each:                          # the chain with most of its residues in the membrane
        ca = [(cid[i], np.subtract(dict(a)['CA'], (0, 0, mid))) for i, (_, a) in enumerate(prot) if 'CA' in dict(a)]
        inside = collections.Counter(c for c, x in ca if abs(x[2]) < 15 and c in tm)
        if inside:
            c = inside.most_common(1)[0][0]
            axis = np.mean([x[:2] for d, x in ca if d == c and abs(x[2]) < 15], axis=0)
            near = np.linalg.norm(parts[0][:, :2] - axis, axis=1) < 40
            return nearest_way((parts[0][near], [e for e, n in zip(parts[1], near) if n], parts[2], parts[3], parts[4]), axis, (5.0, 8.0, 12.0), 0.3)
    return pore.widest(*parts)


FILTER = '[TCS][VITLM]G[YFL]G|[QR]QG[CA]D'


def filter_places(prot, mid, cid):
    """Where the middle residue of each potassium channel or glutamate receptor filter is."""
    return [np.subtract(dict(prot[m.start() + 2][1])['CA'], (0, 0, mid)) for m in re.finditer(FILTER, ''.join(ONE[a] for a, _ in prot))
            if cid[m.start()] == cid[m.end() - 1] and 'CA' in dict(prot[m.start() + 2][1]) and abs(dict(prot[m.start() + 2][1])['CA'][2] - mid) < 22]


def filter_heights(prot, mid, cid):
    """The heights spanned by the selectivity filter of a potassium channel or an ionotropic glutamate receptor, from
    its signature sequence; else None."""
    z = []
    for m in re.finditer(FILTER, ''.join(ONE[a] for a, _ in prot)):
        if cid[m.start()] == cid[m.end() - 1]:
            z += [dict(prot[i][1])['CA'][2] - mid for i in range(m.start(), m.end()) if 'CA' in dict(prot[i][1])]
    z = [v for v in z if abs(v) < 22]
    return (min(z), max(z)) if z else None


CHANNEL = re.compile(r'\bchannels?\b|aquaporin|aquaglyceroporin|\w*porin\b|connexin|innexin|pannexin|calcium homeostasis modulator|ryanodine receptor|'
                     r'acetylcholine receptor subunit|\bnachr\b|gamma-aminobutyric acid (type a )?receptor|gaba\(?a\)?r?\b|glycine receptor|glutamate receptor|'
                     r'\bp2x|purinoceptor|bestrophin|otopetrin|piezo|mechanosensitive|volume-regulated|\bryr\d|\btrp([acmvp]|ml)|\b(glic|elic|glucl|glyr)\b|\bglu[ank]\d|'
                     r'\bnmda|\bampa(r| receptor)|nicotinic|acetylcholine receptor pore|5-ht3|\bslo\d|\bnav(\d|ab|ms|ae|rh|pas)|\bcav\d|\bkv\d|\bkir\d|\bk2p|\bkcs?a\b|'
                     r'\bmsc[lskm]\b|\bpkd2|polycystin|influenza a m2|\bm2 (tm domain|proton|protein)|\bcftr\b|cystic fibrosis transmembrane|calcium uniporter|\bhcn\d|\beag\d|\basic\d', re.I)
NOT_CHANNEL = re.compile(r'metabotropic|muscarinic|channel(ing|ling)|atpase|\bg[ -]protein(?![ -](gated|activated))', re.I)


# families whose subunits each have a pore of their own
SUBUNIT = re.compile(r'aquaporin|aquaglyceroporin|porin\b|\baqp|ammoni|\bamt|rhesus|urea|formate|nitrite|\bclc|chloride channel protein|slac\d|slah\d|\btric\b|trimeric intracellular|'
                     r'fluoride|\bfluc\b|otopetrin|\botop|tmem16|anoctamin|osca|tmem63|voltage.depend[ae]nt anion|\bvdac|proton channel|hydrogen channel|\bhv1', re.I)


def is_channel(ref):
    """Whether the entry's title or its membrane chains' names say it is a channel: 'subunit' where each subunit has a pore."""
    chains = {c.get('chainID') for c in ref.get('sim_chains_meta') or []}
    names = [e.get('description') or '' for e in ref.get('entities') or [] if not chains or chains & set(str(e.get('chains') or '').split(','))]
    said = ' | '.join([ref.get('title') or '', ref.get('subtitle') or ''] + [n for n in names if isinstance(n, str)])
    text = ' | '.join([said] + [k for k in ref.get('keywords') or [] if isinstance(k, str)])
    if not CHANNEL.search(text) or NOT_CHANNEL.search(said):
        return False
    return 'subunit' if SUBUNIT.search(text) else True


def placement(info, pose, deformed):
    """How the entry sits: MemPrO's energy per residue in the membrane, the tilt of its helices, and MemPrOD's
    predicted thickness beside it."""
    o = {}
    m = re.search(r'Potential Energy \(rel\): (-?[\d.]+)', info or '')
    if m:
        o['energy'] = round(float(m[1]), 1)
    if pose.get('membrane_residues'):
        o['residues'] = pose['membrane_residues']
    if (pose.get('helices') or 0) >= 2 and pose.get('helix_tilt_deg') is not None:
        o['tilt'] = pose['helix_tilt_deg']
    if deformed:
        bead, ca = [], []
        for l in deformed.splitlines():
            if l.startswith(('ATOM', 'HETATM')):
                if l[17:20] == 'DUM':
                    bead.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
                elif l[12:16].strip() in ('CA', 'BB'):
                    ca.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
        bead, ca = np.array(bead), np.array(ca)
        if len(bead) > 50 and len(ca):
            from scipy.spatial import cKDTree
            mid = (np.percentile(bead[:, 2], 95) + np.percentile(bead[:, 2], 5)) / 2
            inside = ca[np.abs(ca[:, 2] - mid) < 20]
            up = bead[:, 2] > mid
            if len(inside):
                d, _ = cKDTree(inside[:, :2]).query(bead[:, :2])
                ring = (d > 2) & (d < 5)
                if (ring & up).sum() > 5 and (ring & ~up).sum() > 5:
                    o['beside'] = round(float(np.median(bead[ring & up, 2]) - np.median(bead[ring & ~up, 2])), 1)
    return o

def get(url):
    raw = fetch(url)
    return gzip.decompress(raw) if raw and raw[:2] == b'\x1f\x8b' else raw


def work(args):
    pid, have, path, (way, channel) = args
    base = BUCKET + pid + '/' + BUILT + '/'
    try:
        meta = json.loads(get(base + 'metadata.json') or b'{}')
        if meta.get('status') != 'validated':
            return pid, None, 'no validated CCD2MD DPPC system'
        view = (meta.get('viewer') or {}).get('path')
        run = '%s|%s' % (VERSION, next((f['sha256'][:16] for f in meta.get('files', []) if f['path'] == view), (meta.get('build') or {}).get('run')))
        if run == have:
            return pid, run, 'same'
        double = (meta.get('membrane') or {}).get('membranes') == 2
        bend = tuple((meta.get('membrane') or {}).get('curvature') or (0.0, 0.0))
        system, names, full = (get(base + f) for f in (view, 'build/author-map.tsv', meta.get('coordinate_target') or 'structure.pdb'))
        if not system or not names or not full:
            return pid, None, 'a file is missing'
        out = table(system.decode('utf-8', 'replace'), names.decode(), full.decode('utf-8', 'replace'), way, channel, bend, double)
        text = lambda f: (get(BUCKET + pid + '/' + f) or b'').decode('utf-8', 'replace')
        out['place'] = placement(text('mempro/info_rank_1.txt'), json.loads(text(BUILT + '/build/posecheck.json') or '{}'), '' if any(bend) or double else text('memprod/web.pdb'))
        out['entry'] = pid
        if shape(meta):
            out['shape'] = shape(meta)
        with open(path, 'w') as f:
            json.dump(out, f, separators=(',', ':'))
        return pid, run, None
    except Exception as e:                    # one bad file must not stop the run
        return pid, None, '%s: %s' % (type(e).__name__, str(e)[:120])


def path_rules(site, pid):
    """Whether to look for a permeation path (not where pigments are left out), and whether the entry is a channel."""
    try:
        ref = json.load(open(os.path.join(site, 'data', 'entries', pid + '.json')))['ref']
    except (OSError, KeyError, ValueError):
        return True, False
    return not PIGMENTS & {str(l.get('ligand_id')).upper() for l in ref.get('ligands') or []}, is_channel(ref)


def bucket_json(name):
    """A JSON file of the bucket: {} when there is none, None if the bucket did not answer."""
    for wait in (1, 4, 10):
        try:
            with urllib.request.urlopen(BUCKET + name, timeout=30) as f:
                raw = f.read()
                return json.loads(gzip.decompress(raw) if raw[:2] == b'\x1f\x8b' else raw)
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                return {}
        except (OSError, ValueError):
            pass
        time.sleep(wait)
    return None


def shape(meta):
    """'double' for a system built in two membranes, 'curved' for one in a curved membrane, '' for a flat one."""
    membrane = meta.get('membrane') or {}
    return 'double' if membrane.get('membranes') == 2 else 'curved' if any(membrane.get('curvature') or ()) else ''


def built(pid, simulated=False):
    """(whether the entry has a CCD2MD system, the membrane of its physiological one: its preset, or '', and the shape of the
    membrane of its DPPC one, which is read here only for a simulated entry: the others have it in their snapshot table)."""
    sets = {k for k, d in ((bucket_json(pid + '/metadata.json') or {}).get('datasets') or {}).items() if d.get('status') == 'validated'}
    lipids = ''
    if 'ccd2md/physiological' in sets:
        lipids = ((bucket_json(pid + '/ccd2md/physiological/metadata.json') or {}).get('membrane') or {}).get('preset') or ''
    form = shape(bucket_json(pid + '/' + BUILT + '/metadata.json') or {}) if simulated and BUILT in sets else ''
    return any(k.startswith('ccd2md/') for k in sets), lipids, form


def write_filters(site, base, pending, new):
    """filters.json, for the search page: simulated entries that also have a CCD2MD system, entries with a system in
    physiological lipids by membrane, the permeation paths, and entries built in a curved membrane or in two."""
    path, old = os.path.join(base, 'filters.json'), {}
    if os.path.exists(path):
        old = json.load(open(path))
    ids, waiting = [r[0] for r in json.load(open(os.path.join(site, 'data', 'index.json')))['pdb']], set(pending)
    both = set(old.get('both') or []) & (set(ids) - waiting)
    lipids = {p: m for m, ps in (old.get('lipids') or {}).items() for p in ps if p in set(ids)}
    shapes = {'curved': [], 'double': []}
    ask = [p for p in ids if p not in lipids or p not in waiting]
    with ThreadPoolExecutor(12) as ex:
        for p, (yes, membrane, form) in zip(ask, ex.map(built, ask, [p not in waiting for p in ask])):
            if form:
                shapes[form].append(p)
            if yes and p not in waiting:
                both.add(p)
            if membrane:
                lipids[p] = membrane
    by_membrane = {m: sorted(p for p in lipids if lipids[p] == m) for m in sorted(set(lipids.values()))}
    pore = {'wide': [], 'narrow': [], 'closed': []}
    for p in sorted(new):
        try:
            t = json.load(open(os.path.join(base, p + '.json')))
        except (OSError, ValueError):
            continue
        if t.get('shape') in shapes:
            shapes[t['shape']].append(p)
        o = t.get('pore')
        if o:
            pore['closed' if o.get('closed') else 'wide' if o['min'] >= 1.4 else 'narrow'].append(p)
    with open(path, 'w') as f:
        json.dump({'both': sorted(both), 'lipids': by_membrane, 'pore': pore, 'shape': {k: sorted(v) for k, v in shapes.items()}}, f, separators=(',', ':'))
    print('Search filters: %d simulated entries also have a CCD2MD system; physiological lipids: %s; permeation paths: %s; membranes: %s'
          % (len(both), *(', '.join('%d %s' % (len(v), k) for k, v in d.items()) or 'none' for d in (by_membrane, pore, shapes))))
    return shapes


# what lies above, between and below the two membranes, for each kind in memprotmd-systems/lists/double.tsv; MemPrO puts the
# outer membrane on top
SIDES = {'gap junction': ('Cytoplasm', 'Extracellular', 'Cytoplasm'), 'junctional aquaporin': ('Cytoplasm', 'Extracellular', 'Cytoplasm'),
         'TolC efflux pump': ('Extracellular', 'Periplasm', 'Cytoplasm'), 'TOC-TIC supercomplex': ('Cytoplasm', 'Intermembrane space', 'Stroma')}
DOUBLE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools', 'memprotmd-systems', 'lists', 'double.tsv')


def sides():
    """{entry: the names of the three sides} of the entries in two membranes."""
    with open(DOUBLE) as f:
        rows = [l.rstrip('\n').split('\t') for l in f if l.strip() and l[0] != '#'][1:]
    return {'pdb_0000' + r[0]: list(SIDES[r[2]]) for r in rows if r[2] in SIDES}


def drawn(pid):
    """Whether the picture of the entry's CCD2MD system is in the bucket (memprotmd-thumbnail.yml draws it)."""
    ask = urllib.request.Request(BUCKET[:BUCKET.index('/pdb/') + 1] + 'databases/PDB/thumbs/%s-ccd2md-molstar.jpg' % pid, method='HEAD')
    try:
        with urllib.request.urlopen(ask, timeout=30):
            return True
    except OSError:
        return False


def write_pictures(base, pending, shapes, exists):
    """ccd2md-pictures.json: the entries the site shows by a picture of their CCD2MD system, those in two membranes (simulated
    or not: a simulation has one) and those without a simulation in a curved one. Lists those whose picture is drawn, each with
    the names of the three sides of its two membranes ([] if not known), and writes the others to missing-pictures.txt for
    the workflow to queue."""
    names = sides()
    want = sorted(set(shapes['double']) | (set(shapes['curved']) & set(pending)))
    with ThreadPoolExecutor(12) as ex:
        have = dict(zip(want, ex.map(exists, want)))
    with open(os.path.join(base, 'ccd2md-pictures.json'), 'w') as f:
        json.dump({p: names.get(p, []) for p in want if have[p]}, f, separators=(',', ':'))
    with open('missing-pictures.txt', 'w') as f:
        f.writelines('ccd2md:%s\n' % p for p in want if not have[p])
    print('Pictures of CCD2MD systems: %d of %d drawn' % (sum(have.values()), len(want)))


def main(site, only=None, force=False):
    pending = json.load(open(os.path.join(site, 'data', 'index.json'))).get('pending') or []
    base = os.path.join(site, 'data', 'snapshot')
    os.makedirs(base, exist_ok=True)
    index = os.path.join(base, 'index.json')
    old = json.load(open(index))['entries'] if os.path.exists(index) else {}
    todo = [p for p in pending if not only or p in only]
    new, made, why = {p: r for p, r in old.items() if p in pending}, 0, {}
    with ProcessPoolExecutor(4) as ex:
        for p, run, note in ex.map(work, [(p, None if force else old.get(p), os.path.join(base, p + '.json'), path_rules(site, p)) for p in todo], chunksize=2):
            if run:
                new[p] = run
                made += note is None
            else:
                why[p] = note
    for name in os.listdir(base):             # its simulation has arrived, or it was taken off the site
        if name.startswith('pdb_') and name[:-5] not in new:
            os.remove(os.path.join(base, name))
    with open(index, 'w') as f:
        json.dump({'version': VERSION, 'entries': dict(sorted(new.items()))}, f, separators=(',', ':'))
    write_pictures(base, pending, write_filters(site, base, pending, new), drawn)
    print('Snapshot tables: %d made, %d in all, of %d entries without a simulation' % (made, len(new), len(pending)))
    for p, n in why.items():
        print('  not made: %s  %s' % (p, n))
    return 0 if len(why) <= max(5, len(todo) // 10) else 1


if __name__ == '__main__':
    a = [x for x in sys.argv[1:] if not x.startswith('--')]
    opt = dict(x[2:].split('=', 1) if '=' in x else (x[2:], '1') for x in sys.argv[1:] if x.startswith('--'))
    sys.exit(main(a[0], set(opt['only'].split(',')) if 'only' in opt else None, 'force' in opt))
