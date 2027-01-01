"""Plug or pore, from the whole connected way through a protein and from nothing else: not its name, its family or its sequence.

A pore needs somewhere for water or ions along it, so it is polar at some point: the filter of a potassium or sodium
channel, the ring of charges of a receptor. A lipid plug is greasy from end to end. And one way through is one thing: a
pore is never joined to a plug. So the way through is followed from side to side, the atoms that face it are counted, and

  a pore   somewhere within CORE of the membrane's edges, half or more of the atoms facing STRETCH Å of it are O or N
  a plug   nowhere

It is the atoms that count and not the amino acids, as the oxygens of a filter are the backbone's, on valine and glycine.

Checked in 1,863 structures on the way up the axis the subunits turn about, each family judged by a cut-off chosen without
it: 92% of channel structures came out as pores (potassium 93%, sodium 94%, TRP 98%, connexin 93%, pentameric receptors
83%), and 81% of the lumens of c-rings, rhodopsins and photosystems as plugs (c-rings 73%).

The rings that fail are ones whose polar end the membrane was put over. So one shape is settled first: a ring of MANY or more
small helical subunits is packed round lipid and is no pore. In those 1,863 they were all rotor and light-harvesting rings:
pores of as many subunits have large ones (CALHM, innexins) or are barrels (MspA). With it, 233 of the database's 247 entries
of rotary ATPases come out as plugs and none as a pore; the rest are single subunits, parts without a ring, or misplaced.

A greasy middle whose subunits start late, near enough for what is missing to line it (pannexins without their N-terminus), is
neither: memplug.py calls it 'unsure'.
"""
import collections
import difflib

import numpy as np
from scipy.spatial import cKDTree

import pore

CORE = 9.0       # Å in from each side of the membrane: beyond it every lumen is polar
STRETCH = 3.0    # Å
POLAR = 0.5
JOINED = 5.0     # Å: a lumen this near the way through is part of it
OWN, NEARLY = 6, -0.1     # crossings of the membrane, and how much less polar
WALL = 8.0       # Å from the middle of a ring's subunits to what they enclose
MANY, SMALL = 8, 175     # subunits, and residues in each
LOWEST = -1.7    # Å, the least radius followed: closed gates are passed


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
    if not lines:
        return None
    axis = np.median(lines, axis=0)
    # all the way round: a few neighbours left of a larger ring are no ring
    d = np.array([theirs.mean(0)[:2] - axis[:2] - axis[2:] * theirs.mean(0)[2] for theirs, _ in kin])
    a = np.sort(np.arctan2(d[:, 1], d[:, 0]))
    if np.diff(np.r_[a, a[0] + 2 * np.pi]).max() > 1.95 * 2 * np.pi / n:
        return None
    return tuple(axis), n


def columns(prot, cid, mid, half):
    """Columns of oxygen rings: [x, y, z low, z high, rings, distance of the 4th oxygen, chains, backbone share]"""
    O,Or,Ob,C=[],[],[],[]
    for i,(r,a) in enumerate(prot):
        for n,x in a:
            z=x[2]-mid
            if abs(z)>half+8: continue
            e=n.lstrip('0123456789')[:1]
            if e=='O': O.append((x[0],x[1],z)); Or.append(i); Ob.append(n=='O')
            elif e in 'CNS': C.append((x[0],x[1],z))
    if len(O)<20: return []
    O,C,Or,Ob=np.array(O),np.array(C),np.array(Or),np.array(Ob); to,tc=cKDTree(O),cKDTree(C)
    # candidate middles: round each oxygen, where four are near
    lo,hi=O.min(0),O.max(0); g=[np.arange(lo[k]-1,hi[k]+1,.75) for k in (0,1)]; zs=np.arange(-half-3,half+3.1,1.5)
    P=np.array(np.meshgrid(*g,zs,indexing='ij')).reshape(3,-1).T
    d4=to.query(P,k=4,distance_upper_bound=5.0)[0][:,3]; P,d4=P[np.isfinite(d4)],d4[np.isfinite(d4)]
    if not len(P): return []
    c1=tc.query(P)[0]; k=c1>3.0; P,d4,c1=P[k],d4[k],c1[k]
    good=[]
    for p,d,c in zip(P,d4,c1):
        idx=[j for j in to.query_ball_point(p,5.0) if abs(O[j][2]-p[2])<2.0]
        v=O[idx]-p; r=np.hypot(v[:,0],v[:,1]); q=[(ri,j) for ri,j in zip(r,idx) if 1.8<ri<5.0]
        if len({Or[j] for _,j in q})<4: continue
        q.sort(); q=q[:8]; near=[j for _,j in q]
        if np.median([ri for ri,_ in q[:4]])>c+0.3: continue      # the oxygens come first, before any carbon or nitrogen
        t=np.sort(np.arctan2(O[near][:,1]-p[1],O[near][:,0]-p[0])); gap=np.diff(np.r_[t,t[0]+2*np.pi]).max()
        if gap>np.radians(135): continue
        good.append((*p,q[3][0],len({cid[Or[j]] for j in near}),float(np.mean(Ob[near])),np.degrees(gap)))
    good=np.array(good)
    if not len(good): return []
    import collections
    tr=cKDTree(good[:,:3]); lab=-np.ones(len(good),int); n=0
    for s in range(len(good)):
        if lab[s]>=0: continue
        st=[s]; lab[s]=n
        while st:
            a=st.pop()
            for b in tr.query_ball_point(good[a,:3],1.9):
                if lab[b]<0: lab[b]=n; st.append(b)
        n+=1
    out=[]
    for k in range(n):
        q=good[lab==k]; z=np.unique(q[:,2]); 
        if len(z)<3: continue
        out.append([round(float(v),2) for v in (q[:,0].mean(),q[:,1].mean(),z.min(),z.max(),len(z),q[:,3].mean(),q[:,4].max(),q[:,5].mean())])
    return sorted(out,key=lambda c:-c[4])[:4]


def facing(path, room, xyz, element):
    """At each point of a path: its height, how many atoms face it, and how many of those are O or N."""
    tree, out = cKDTree(xyz), []
    for p, r in zip(path, room):
        near = np.array(tree.query_ball_point(p, max(r, 0) + 2.7), int)
        if not len(near):
            continue
        v = xyz[near] - p
        d = np.linalg.norm(v, axis=1)
        u, keep = v / np.maximum(d, 0.1)[:, None], []
        for k in np.argsort(d):                       # the first met looking out: nothing nearer in the same direction
            if all(u[k] @ u[j] < 0.8 for j in keep):
                keep.append(k)
        e = element[near[keep]]
        out.append((float(p[2]), len(e), int(np.isin(e, ('O', 'N')).sum())))
    return out


def polar(path, room, xyz, element, half):
    """The most polar STRETCH of a path: the share of O and N among the atoms facing it. None for a path not in the core."""
    rows, best = [f for f in facing(path, room, xyz, element) if abs(f[0]) <= half - CORE], None
    for z, *_ in rows:
        on = [f for f in rows if 0 <= f[0] - z <= STRETCH]
        best = max(best or 0.0, sum(f[2] for f in on) / sum(f[1] for f in on))
    return best


def atoms(prot, mid):
    heavy = [(n.lstrip('0123456789')[:1], x) for _, a in prot for n, x in a]
    return np.array([x for _, x in heavy], float) - (0, 0, mid), np.array([e for e, _ in heavy])


def packed(prot, cid, mid, tm):
    """The middle (x, y) and the radius of a ring of MANY or more small helical subunits alike in sequence, or None."""
    chains = collections.defaultdict(lambda: ([], []))
    for (r, a), c in zip(prot, cid):
        if c in tm and 'CA' in dict(a):
            chains[c][0].append(r)
            chains[c][1].append(dict(a)['CA'])
    small, best = [], []
    for q, x in chains.values():
        x = np.array(x)
        if 20 < len(x) <= SMALL:
            turn = np.linalg.norm(x[3:] - x[:-3], axis=1)[np.abs(x[:-3, 2] - mid) < 15]
            if len(turn) and (turn < 6.5).mean() > 0.6:
                small.append((q, x[np.abs(x[:, 2] - mid) < 15, :2].mean(0)))
    if len(small) < MANY:
        return None
    for q, _ in small:
        like = [x for p, x in small if sum(b.size for b in difflib.SequenceMatcher(None, q, p, autojunk=False).get_matching_blocks() if b.size > 3) > 0.5 * min(len(p), len(q))]
        best = like if len(like) > len(best) else best
    if len(best) < MANY:
        return None
    best = np.array(best)
    at = best.mean(0)
    for _ in range(3):                                # a ring with a subunit or two missing: where all are equally far off
        d = best - at
        r = np.hypot(*d.T)
        at = at + (d * (1 - r.mean() / np.maximum(r, 1))[:, None]).mean(0) * 2
    r = np.hypot(*(best - at).T)
    return (*at, r.mean()) if r.std() < 0.2 * r.mean() and r.mean() < 60 else None


def crossings(z):
    """How many times a chain goes from one side of the membrane's middle to the other."""
    side = np.sign(z[np.abs(z) > 8])
    return int((side[1:] != side[:-1]).sum())


def within(prot, cid, mid, half, tm, way, room, xyz, element):
    """Is the pore in each subunit, and not between them? So it is in a chain with room for one, OWN crossings or more, whose
    own way through is as polar as the one WAY up the middle, or nearly.

    Checked against the names of 520 channels with three or more subunits round an axis, each family by a rule made without it:
    right for 95% of those with a pore in each subunit and 96% of those with one up the middle. As built it agrees with the names
    of 97% of 711, and some of those names are wrong (TehA, channelrhodopsins)."""
    inside = collections.Counter(c for (_, a), c in zip(prot, cid) if c in tm and abs(dict(a).get('CA', (0, 0, 1e9))[2] - mid) < 15)
    ca = {c: np.array([dict(a)['CA'] for (_, a), d in zip(prot, cid) if d == c and 'CA' in dict(a)]) - (0, 0, mid) for c, _ in inside.most_common(1)}
    if not ca or max(crossings(x[:, 2]) for x in ca.values()) < OWN:
        return False
    x = next(iter(ca.values()))
    axis, best = x[np.abs(x[:, 2]) < 15, :2].mean(0), None
    near = np.hypot(*(xyz[:, :2] - axis).T) < 40
    for reach in (5.0, 8.0, 12.0):
        w = pore.widest(xyz[near], element[near], np.zeros((0, 3)), [], half + 4, axis=axis, reach=reach)
        if w and (best is None or w['min'] > best['min'] + 0.3):
            best = w

    def mean(path, room):
        rows = [f for f in facing(path, room, xyz, element) if abs(f[0]) <= half - CORE]
        return sum(f[2] for f in rows) / max(1, sum(f[1] for f in rows))
    return bool(best) and mean(np.array(best['path']), np.array(best['room'])) - mean(way, room) > NEARLY


def through(prot, cid, mid, half):
    """The way through the protein's own middle: {'is': pore or plug, 'polar', 'by': axis, filter or ring, 'way': points with z from
    the bilayer's centre, 'place': middle or subunit, where the protein's pore is}. With a pore in each subunit the middle is no
    pore however polar, but it can be a plug. On the axis three or more alike subunits turn about, or up a column of oxygens; None without."""
    high = collections.defaultdict(list)
    for (_, a), c in zip(prot, cid):
        x = dict(a).get('CA')
        if x is not None:
            high[c].append(x[2] - mid)
    tm = {c for c, z in high.items() if min(z) < -8 and max(z) > 8}
    turn = symmetry(prot, mid, cid, tm) if len(tm) > 2 else None
    ring = packed(prot, cid, mid, tm)
    if ring or turn and turn[1] > 2:
        places = [('axis', turn[0] if turn and turn[1] > 2 else ring[:2], (3.0, 6.0))]
    else:
        places = [('filter', tuple(c[:2]), (4.0,)) for c in columns(prot, cid, mid, half)[:2] if c[3] - c[2] >= 3]
    xyz, element = atoms(prot, mid)
    for by, axis, reaches in places:
        near, best = np.hypot(xyz[:, 0] - axis[0], xyz[:, 1] - axis[1]) < 34, None
        for reach in reaches:
            w = pore.widest(xyz[near], element[near], np.zeros((0, 3)), [], half + 4, axis=axis, reach=reach, lowest=LOWEST)
            if w and (best is None or w['min'] > best['min'] + 0.5):
                best = w
        if not best:
            continue
        share = polar(np.array(best['path']), np.array(best['room']), xyz[near], element[near], half)
        if share is None or (by == 'filter' and share < POLAR):
            continue
        # a potassium filter's column of oxygens on the axis settles it
        filtered = by == 'axis' and any(np.hypot(c[0] - axis[0], c[1] - axis[1]) < 4 and c[3] - c[2] >= 3 for c in columns(prot, cid, mid, half))
        own = by == 'axis' and not ring and not filtered and within(prot, cid, mid, half, tm, np.array(best['path']), np.array(best['room']), xyz, element)
        return {'is': 'pore' if share >= POLAR and not ring and not own else 'plug', 'place': 'subunit' if own else 'middle' if by == 'axis' and not ring else None, 'n': turn[1] if turn else 0, 'axis': axis, 'polar': round(share, 2), 'by': 'ring' if ring else by, 'way': np.array(best['path']),
                'reach': max(JOINED, ring[2] - WALL) if ring else JOINED}
    return None


def joined(lumen, way, reach=JOINED):
    """Is a lumen (its 'way': [x, y, z, ...]) part of a way through? Everything inside a ring is, also beside a helix in it."""
    w = np.array([p[:3] for p in lumen], float)
    if not len(w) or not len(way):
        return False
    at = way[np.abs(way[None, :, 2] - w[:, None, 2]).argmin(1)]
    return float(np.median(np.hypot(*(w - at)[:, :2].T))) < reach
