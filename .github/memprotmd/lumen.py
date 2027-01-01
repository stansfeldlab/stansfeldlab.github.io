"""MemPlug: every lumen that crosses the membrane inside a protein, and whether it would hold lipid (a plug) or water (a pore).

Finding them. On a grid across the bilayer's core, the space that protein surrounds in the plane of the membrane and that a
small sphere fits in is split into separate lumens, and those that run most of the way across are kept. Each kind of
subunit is also searched through its middle on MemPore's grid (pore.py), for necks the first grid is too coarse for, and
what one subunit has is looked for at the same place in its copies.

Judging them. The lining is what is met first looking outwards from the lumen's middle at each height. It is scored with
lipid_scale.json, taken from MemProtMD's own simulations: for each amino acid the log of its contact with lipid tails over
its contact with solvent, glycine being 0, over all depths ("single") and by depth in the membrane ("depth"). A plug is
greasy through the middle and has no polar ring, which a pore needs to hold water:

  single   core mean >= 0.85 and no ring (three heights, 4.5 Å) below -0.7
  depth    core mean >= 0.80 and no ring in the core below 0: none that suits water better than glycine does at its depth

Both say so: Plug. One does: Ask (undecided). Neither: Pore, a lumen lined to suit water, which may still be shut.

Checked on entries of proteins not used in setting the rules (31 December 2026): 281 kinds of lumen wide enough for lipid,
in 429 entries, gave 43 plugs, 31 undecided and 207 pores. The deposited structure has lipid or detergent inside 19 of the
plugs (44%) and 44 of the pores (21%), and water or an ion in the middle of 6 (14%) and 35 (17%). Known mistakes: LRRC8 and pannexin, often modelled without the N-termini that line
them, and side openings in HCN3, TREK-1 and TRAAK, are called plugs.
"""
import difflib
import json
import os

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

import pore

STEP = 1.0                   # Å, grid in the plane
RISE = 1.5                   # Å, between heights
ROOM = (0.8, 0.5, 0.3)       # Å: spheres that must fit, the widest lumens first
SPAN = 0.75                  # of the core's heights a lumen must cross, and a copy of one
COPY_SPAN = 0.6
AROUND = 72                  # directions looked in
WIDE = 2.6                   # Å, mean radius: room for lipid
NARROW = (1.5, 0.7)          # Å, mean and least radius of a narrow way through; less is a gap in the packing
PLUG = 3.5                   # Å, mean radius a lipid plug needs
LIKELY = 0.4                 # from this chance of lipid a space by itself is a plug: most of those that show anything show lipid
SURE = 0.6                   # lipid was seen in 80% of the lumens given more than this
HALF = 17.8                  # Å, half-thickness the depths of lipid_scale.json are for
SCALE = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'lipid_scale.json')))


def units(names, ca, chain):
    """Each copy of each chain: [indices]. Copies can share a chain's name, and follow on from one another in the file."""
    runs, prev = [], None
    for i, c in enumerate(chain):
        if c != prev or np.linalg.norm(ca[i] - ca[i - 1]) > 40:
            runs.append([])
        runs[-1].append(i)
        prev = c
    out = []
    for r in runs:
        q, n = [names[i] for i in r], len(r)
        p = next((p for p in range(20, n // 2 + 1) if n % p == 0 and q[:n - p] == q[p:]), n)
        out += [r[i:i + p] for i in range(0, n, p)] if p < n else repeats(r, names, ca)
    return [u for u in out if len(u) > 15]


def repeats(run, names, ca):
    """RUN cut where copies that are not quite the same length follow on from one another, as the c subunits of a rotor do in
    files without chain names. A break inside each copy, a missing loop, is no cut."""
    whole = [[run[0]]]
    for a, b in zip(run, run[1:]):
        if np.linalg.norm(ca[b] - ca[a]) > 4.5:
            whole.append([])
        whole[-1].append(b)
    parts = []
    for p in whole:                    # two copies can end and start close enough together to show no break
        q, n = np.array([names[i] for i in p]), len(p)
        step = next((k for k in range(35, n // 2 + 6) if n - k > 30 and (q[:n - k] == q[k:]).mean() > 0.9), n)
        parts += [p[i:i + step] for i in range(0, n, step)]
    text = lambda p: [names[i] for i in p]      # noqa: E731
    twins = [s for k, s in enumerate(parts) if len(s) > 60 and sum(text(s)[3:-3] == text(t)[3:-3] for t in parts) > 2][:1]
    for s in twins:                    # one alike joined in the same way to another chain
        cut, k = [], len(s)
        for p in parts:
            m = [b for b in difflib.SequenceMatcher(None, text(s), text(p), autojunk=False).get_matching_blocks() if b.size > 3] if k + 30 < len(p) < 4 * k else []
            at = m[0].b - m[0].a if sum(b.size for b in m) > 0.6 * k else 0
            cut += [p[:at], p[at:]] if at > 15 else [p]
        parts = cut
    if not 2 < len(parts) < 400:
        return [run]
    q, like = [[names[i] for i in p] for p in parts], [set() for _ in parts]
    for i, a in enumerate(q):
        for j in range(i):
            b = q[j]
            if min(len(a), len(b)) > 30 and abs(len(a) - len(b)) < 12:
                same = sum(m.size for m in difflib.SequenceMatcher(None, a, b, autojunk=False).get_matching_blocks() if m.size > 3)
                if same > 0.6 * min(len(a), len(b)):
                    like[i].add(j)
                    like[j].add(i)
    out = [list(parts[0])]
    for i in range(1, len(parts)):
        on = any(j and j - 1 in like[i - 1] for j in like[i])      # the one before it is repeated too: the same chain going on
        new = i - 1 in like[i] or (not on if like[i] else len(like[i - 1]) > 2)
        if new:
            out.append([])
        out[-1] += parts[i]
    return out


def onto(a, b):
    """The turn and shift that lay A on B."""
    ca, cb = a.mean(0), b.mean(0)
    u, _, v = np.linalg.svd((a - ca).T @ (b - cb))
    q = v.T @ np.diag([1, 1, np.sign(np.linalg.det(v.T @ u.T))]) @ u.T
    return q, cb - q @ ca


def copies(path, sets):
    """Where PATH, by the unit it is nearest to, lies beside each other copy of that unit. SETS: [(names, CA positions)]"""
    near = [np.median(cKDTree(x).query(path)[0]) for _, x in sets]
    k = int(np.argmin(near))
    names, xyz = sets[k]
    for j, (other, y) in enumerate(sets):
        if j == k:
            continue
        if other == names:
            pairs = [(i, i) for i in range(len(names))]
        else:
            blocks = difflib.SequenceMatcher(None, names, other, autojunk=False).get_matching_blocks()
            pairs = [(b.a + i, b.b + i) for b in blocks if b.size >= 3 for i in range(b.size)]
            if len(pairs) < 0.4 * len(names):
                continue
        a, b = xyz[[i for i, _ in pairs]], y[[i for _, i in pairs]]
        q, t = onto(a, b)
        if np.sqrt((((a @ q.T + t) - b) ** 2).sum(1).mean()) < 4:
            yield path @ q.T + t


def alike(a, b):
    """Whether two lumens are one: the middles nearly always closer than the space around them."""
    both = [k for k in a if k in b]
    return bool(both) and np.median([np.hypot(a[k][0] - b[k][0], a[k][1] - b[k][1]) - max(2, 0.8 * max(b[k][2], 0)) for k in both]) < 3


def arms(room, least, span):
    """The separate ways up through one space, widest first: [(grid points, room at each)]. One can end short of the space's top
    or bottom, as where it opens sideways into the membrane, but crosses SPAN heights. What is round one is then left out."""
    room, n, out = room.copy(), room.shape[2], []
    x, y = np.meshgrid(np.arange(room.shape[0]), np.arange(room.shape[1]), indexing='ij')
    for _ in range(6):
        best = None
        for short in sorted({0, (n - span) // 2, n - span}):
            for low in sorted({0, short // 2, short}):
                part = room[:, :, low:n - short + low]
                path = pore.climb(part, least - 0.01, 2)
                if path is None:
                    path = pore.climb(part, least - 0.01)
                if path is not None:
                    r = part[tuple(path.T)]
                    if best is None or r.mean() > best[1].mean() + 0.5:
                        best = path + (0, 0, low), r
        if best is None:
            break
        out.append(best)
        for (i, j, k), r in zip(*best):
            room[:, :, k][np.hypot(x - i, y - j) * STEP < r + 3] = -9
    return out


def find(xyz, element, names, ca, chain, half):
    """[{height index: (x, y, radius)}], which of them are copies of one another (a number each) and the heights: z from the
    bilayer's centre, HALF phosphates to centre."""
    core = half - 4
    zs = np.arange(-core, core + 0.1, RISE)
    keep = np.abs(xyz[:, 2]) < core + 6
    at, el = xyz[keep], np.asarray(element)[keep]
    if len(at) < 100:
        return [], [], zs
    lo, hi = at.min(0) - 2, at.max(0) + 2
    gx, gy = np.arange(lo[0], hi[0], STEP), np.arange(lo[1], hi[1], STEP)
    fine, pore.STEP = pore.STEP, STEP            # enclosed() reads the grid's step
    try:
        inside = np.stack([pore.enclosed(at, gx, gy, z) for z in zs], axis=2)
    finally:
        pore.STEP = fine
    where = np.argwhere(inside)
    if not len(where):
        return [], [], zs
    room = np.full(inside.shape, -9.0)
    room[tuple(where.T)] = pore.clearance(np.c_[gx[where[:, 0]], gy[where[:, 1]], zs[where[:, 2]]], at, np.array([pore.RADIUS.get(e, 1.85) for e in el]))
    found, taken = [], np.zeros(room.shape, bool)
    for least in ROOM:
        lab, _ = ndimage.label(room >= least, np.ones((3, 3, 3)))
        for n, box in enumerate(ndimage.find_objects(lab), 1):
            if box is None or box[2].stop - box[2].start < SPAN * len(zs):
                continue
            here = lab[box] == n
            if taken[box][here].any():
                continue
            taken[box] |= here
            # one way up through the space, as a pore is followed, and not the roomiest spot at each height, which can be in
            # another arm of it; a space that only goes on sideways is no lumen
            for path, r in arms(np.where(here, room[box], -9.0), least, int(np.ceil(SPAN * len(zs)))):
                found.append({int(k) + box[2].start: (gx[i + box[0].start], gy[j + box[1].start], float(v)) for (i, j, k), v in zip(path, r)})
    sets = [([names[i] for i in u], ca[u]) for u in units(names, ca, chain)]
    seen = set()
    for q, x in sets:
        mid = x[np.abs(x[:, 2]) < core]
        if len(mid) < 80 or tuple(q) in seen:
            continue
        seen.add(tuple(q))
        c = mid[:, :2].mean(0)
        own = np.linalg.norm(at[:, :2] - c, axis=1) < 32
        w = pore.widest(at[own], el[own], np.zeros((0, 3)), [], core, axis=c, reach=10.0)
        if not w or w['min'] < NARROW[1]:
            continue
        cen = {}
        for (px, py, pz), r in zip(w['path'], w['room']):
            k = int(np.clip(round((pz + core) / RISE), 0, len(zs) - 1))
            if k not in cen or r > cen[k][2]:
                cen[k] = (px, py, r)
        if not any(alike(cen, o) for o in found):
            found.append(cen)
    kin = list(range(len(found)))
    for own, cen in enumerate(list(found)):
        path = np.array([[cen[k][0], cen[k][1], zs[k]] for k in sorted(cen)])
        for moved in copies(path, sets):
            new = {}
            for px, py, pz in moved:
                k = int(round((pz + core) / RISE))
                if not 0 <= k < len(zs) or k in new:
                    continue
                i, j = np.flatnonzero(np.abs(gx - px) <= 2.5), np.flatnonzero(np.abs(gy - py) <= 2.5)
                if len(i) and len(j):
                    part = room[np.ix_(i, j, [k])][:, :, 0]
                    a, b = np.unravel_index(part.argmax(), part.shape)
                    if part[a, b] > -1:
                        new[k] = (gx[i[a]], gy[j[b]], float(part[a, b]))
            if len(new) < COPY_SPAN * len(zs):
                continue
            there = next((i for i, o in enumerate(found) if alike(new, o)), None)
            if there is None:
                found.append(new)
                kin.append(kin[own])
            elif kin[there] != kin[own]:
                old, kept = max(kin[there], kin[own]), min(kin[there], kin[own])
                kin = [kept if v == old else v for v in kin]
    return found, kin, zs


def lining(cen, zs, xyz, owner, names):
    """Per height: how far the wall is in each direction, and how much of the view each amino acid fills."""
    ang = (np.arange(AROUND) + 0.5) * 2 * np.pi / AROUND
    wall, share = {}, {}
    for k, (x, y, _) in cen.items():
        idx = np.flatnonzero(np.abs(xyz[:, 2] - zs[k]) < 1.7)
        d = xyz[idx, :2] - [x, y]
        r, th = np.hypot(*d.T), np.arctan2(d[:, 1], d[:, 0])
        off = np.abs((th[None] - ang[:, None] + np.pi) % (2 * np.pi) - np.pi) * r
        far = np.where(off < 1.7, r, np.inf)
        wall[k], count = np.full(AROUND, np.inf), {}
        if len(idx):
            first = far.argmin(1)
            wall[k] = far[np.arange(AROUND), first]
            for i in first[np.isfinite(wall[k])]:
                if owner[idx[i]] < 0:          # a cofactor: part of the wall, but not on the scale
                    continue
                a = names[owner[idx[i]]]
                count[a] = count.get(a, 0) + 1
        share[k] = count
    return wall, share


def score(cen, zs, share, half):
    """The numbers the verdict rests on, or None where too little of the core is lined."""
    ks = [k for k in sorted(cen) if share[k]]
    z = zs[ks]
    if (np.abs(z) < 9).sum() < 3 or (np.abs(z) < 13).sum() < 3:
        return None
    at = SCALE['depth_at']
    one, deep = [], []
    for k, h in zip(ks, z):
        n = sum(share[k].values())
        one.append(sum(SCALE['single'][a] * v for a, v in share[k].items()) / n)
        deep.append(sum(np.interp(abs(h) * HALF / half, at, SCALE['depth'][a]) * v for a, v in share[k].items()) / n)
    one, deep, three = np.array(one), np.array(deep), np.ones(3) / 3
    r = np.array([cen[k][2] for k in ks])
    return {'r': float(r.mean()), 'min': float(r.min()), 'core': float(one[np.abs(z) < 9].mean()),
            'low': float(np.convolve(one, three, 'valid').min()), 'ring': float(np.convolve(deep[np.abs(z) < 13], three, 'valid').min())}


def drawn(cen, zs, share):
    """The lumen as a tube to draw: [x, y, z, radius, lining] at each height, the lining averaged over 4.5 Å."""
    ks = [k for k in sorted(cen) if cen[k][2] > 0]
    own = {k: sum(SCALE['single'][a] * v for a, v in share[k].items()) / sum(share[k].values()) for k in cen if share[k]}
    out = []
    for k in ks:
        near = [own[j] for j in (k - 1, k, k + 1) if j in own]
        if near:
            out.append([round(float(v), 2) for v in (*cen[k][:2], zs[k], cen[k][2], np.mean(near))])
    return out


def verdict(s):
    if s['r'] < WIDE:
        return 'narrow' if s['r'] >= NARROW[0] and s['min'] >= NARROW[1] else None
    single, depth = s['core'] >= 0.85 and s['low'] > -0.7, s['core'] >= 0.8 and s['ring'] >= 0
    return 'plug' if single and depth else 'ask' if single or depth else 'pore'


# The chance that a lumen holds lipid, from its mean radius and lining alone: a logistic model of ln(radius / 5 Å) and of the
# core score less 0.8, with their product and squares. Fitted on 31 December 2026 to 2,124 lumens of 648 proteins, in entries
# whose deposited structure shows some lipid or detergent: did it show any in this lumen? On proteins left out of the fit
# the AUC is 0.76 (0.65 for verdict()), and lipid was seen in 80% of the lumens given over 60%, and in 19% of those given
# under 40%. The simulations were not used for the fit and agree: their lipid was inside 71% and 17% of them.
CHANCE = (0.6621, 1.013, 1.3067, 0.6016, 0.28, -1.084)


def chance(radius, core):
    r, c = np.log(radius / 5), core - 0.8
    return float(1 / (1 + np.exp(-np.dot(CHANCE, (1, r, c, r * c, r * r, c * c)))))


def within(points, cen, zs, wall):
    """Which POINTS lie inside a lumen's wall."""
    k = np.round((points[:, 2] - zs[0]) / RISE).astype(int)
    out = np.zeros(len(points), bool)
    for i, (p, h) in enumerate(zip(points, k)):
        if h in cen:
            d = p[:2] - cen[h][:2]
            w = wall[h][int((np.arctan2(d[1], d[0]) % (2 * np.pi)) / (2 * np.pi / AROUND)) % AROUND]
            out[i] = np.isfinite(w) and np.hypot(*d) < w
    return out


def judge(prot, lip, half, chain, solid=(), resolved=(), ligands=(), wet=()):
    """(lumens, lipids to leave out, points that fill the plugs). SOLID: [(element, xyz)], cofactors the model has lost, which
    fill the space they take in the deposited structure. RESOLVED: [(name, positions)], lipids and detergents seen there;
    LIGANDS the same for other molecules, and WET for single waters and ions, counted in the middle 18 Å. PROT: [(name, [(atom, xyz)])], LIP: [(lipid, part, atom, xyz)],
    both with z from the bilayer's centre. Each lumen: its numbers, 'is' (plug, pore, ask or narrow), 'at' (x, y), 'lipids' and
    'kin', the same for copies of one another, which are judged together on the median of their numbers."""
    xyz = np.array([x for _, a in prot for _, x in a], float)
    owner = np.array([i for i, (_, a) in enumerate(prot) for _ in a])
    element = [n.lstrip('0123456789')[:1] for _, a in prot for n, _ in a]
    names = [SCALE['same'].get(r, r) for r, _ in prot]
    if len(solid):
        xyz = np.concatenate([xyz, np.array([x for _, x in solid], float)])
        owner = np.concatenate([owner, np.full(len(solid), -1)])
        element += [e for e, _ in solid]
    has = [i for i, (r, a) in enumerate(prot) if 'CA' in dict(a)]
    ca = np.array([dict(prot[i][1])['CA'] for i in has], float)
    found, kin, zs = find(xyz, element, [names[i] for i in has], ca, [chain[i] for i in has], half)
    if len(lip):
        mol, spot = np.array([a[0] for a in lip]), np.array([a[3] for a in lip], float)
        order = np.argsort(mol, kind='stable')
        split = np.split(order, np.flatnonzero(np.diff(mol[order])) + 1)
        reach = {tuple(o[:1]): o for o in split if (np.abs(spot[o, 2]) < half).any()}
    out, drop, fill = [], set(), []
    lined = [lining(cen, zs, xyz, owner, names) for cen in found]
    scores = [score(cen, zs, share, half) for cen, (_, share) in zip(found, lined)]
    kinds = {}
    for n in set(kin):
        of = [s for s, m in zip(scores, kin) if m == n and s]
        # a neck that one copy has open is open enough to count for all of them
        kinds[n] = of and verdict(dict({k: float(np.median([s[k] for s in of])) for k in of[0]}, min=max(s['min'] for s in of)))
    for cen, (wall, share), s, n in zip(found, lined, scores, kin):
        kind = kinds[n]
        if not kind or not s:
            continue
        mid = np.mean([v[:2] for v in cen.values()], axis=0)
        held = []
        if len(lip) and kind != 'narrow':
            big = max(w[np.isfinite(w)].max(initial=0) for w in wall.values())
            for o in reach.values():
                p = spot[o]
                if np.hypot(*(p[:, :2].mean(0) - mid)) < big + 8:
                    on = np.isin(np.round((p[:, 2] - zs[0]) / RISE).astype(int), list(cen))
                    if on.sum() >= 8 and within(p[on], cen, zs, wall).mean() > 0.6:
                        held.append(int(mol[o[0]]))
        seen, bound, wets = {}, {}, {}
        for count, things in ((seen, resolved), (bound, ligands), (wets, wet)):
            for name, p in things:
                p = p[np.isin(np.round((p[:, 2] - zs[0]) / RISE).astype(int), list(cen))]
                if len(p) >= 4 if count is not wets else len(p) and abs(p[0, 2]) < 9:
                    if within(p, cen, zs, wall).mean() > 0.5:
                        count[name] = count.get(name, 0) + 1
        out.append(dict(s, **{'seen': seen, 'bound': bound, 'wet': wets, 'is': kind, 'at': mid.tolist(), 'lipids': len(held), 'kin': n,
                              'way': [] if kind == 'narrow' else drawn(cen, zs, share), 'held': held}))
        if kind == 'pore':
            drop.update(held)
        elif kind == 'plug':
            for k, (x, y, _) in cen.items():
                for a in range(0, AROUND, 4):
                    t, w = (a + 0.5) * 2 * np.pi / AROUND, wall[k][a]
                    fill += [(x + r * np.cos(t), y + r * np.sin(t), float(zs[k])) for r in np.arange(0, max(w - 1.5, 0.1), 1.5)] if np.isfinite(w) else []
    return out, drop, fill


def together(lumens):
    """Copies as one line, with how many: [{'is', 'n', 'r', 'min', 'core', 'low', 'ring', 'lipids', 'seen', 'bound' and 'wet' (in all of them),
    and, where it is wide enough, 'p', the chance of lipid in one, and 'ways', each copy as a tube}]"""
    groups = {}
    for v in lumens:
        groups.setdefault(v['kin'], []).append(v)
    rank = ['plug', 'pore', 'ask', 'narrow']
    out = [dict({k: round(float(np.median([v[k] for v in g])), 2) for k in ('r', 'min', 'core', 'low', 'ring')}, **{
        'is': g[0]['is'], 'what': next((v['what'] for v in g if 'what' in v), None), **({'on': True} if any(v.get('on') for v in g) else {}), 'n': len(g), 'lipids': int(sum(v['lipids'] for v in g)), 'ways': [v.get('way') for v in g], **{w: {k: sum(v[w].get(k, 0) for v in g) for k in sorted({k for v in g for k in v[w]})} for w in ('seen', 'bound', 'wet')}})
        for g in sorted(groups.values(), key=lambda g: (rank.index(g[0]['is']), -g[0]['r']))]
    for v in out:
        if v['is'] != 'narrow':
            v['p'] = round(chance(v['r'], v['core']), 2)
            v['what'] = v['what'] if v['what'] is not None else 'plug' if v['r'] >= PLUG and v['p'] >= LIKELY else ''
            v['ways'] = [w for w in v.pop('ways') if w]
        else:
            del v['ways'], v['what']
    return sorted(out, key=lambda v: (v['is'] == 'narrow', -v.get('p', 0)))
