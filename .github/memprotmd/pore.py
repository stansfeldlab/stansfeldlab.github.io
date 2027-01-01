"""The permeation path: the widest way through a membrane protein, from one side of the bilayer to the other, and its radius along the way.

On a grid across the membrane, each point's clearance is its distance to the nearest heavy atom of protein or lipid
less that atom's radius. Points count only where protein surrounds them in the plane of the membrane, so a gap
between the protein and the lipids is not a pore, and lipid inside a ring of subunits blocks it. The widest path is
the one whose narrowest point is widest, and its radius at each depth is reported as HOLE reports a pore's.

Pores are rarely horizontal. Where a gate is shut, the widest way on is often a slip sideways between atoms that leads
nowhere anything could go. So the path climbs at every step and is kept steep, going straight on through a shut gate. It
slants, and then turns sideways, only where that lets water through and a steeper path does not.
"""
import heapq

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

RADIUS = {'C': 1.85, 'O': 1.65, 'S': 2.0, 'N': 1.75, 'P': 2.1}      # HOLE's simple set (Å)
STEP = 0.75              # Å, grid
RAYS, ENCLOSED = 24, 21  # directions looked along, and how many must meet protein
MAX_RADIUS = 25.0


def clearance(points, xyz, rad):
    """Distance to the nearest atom's surface."""
    best = np.full(len(points), MAX_RADIUS)
    for r in np.unique(rad):
        d, _ = cKDTree(xyz[rad == r]).query(points, distance_upper_bound=MAX_RADIUS + r)
        best = np.minimum(best, d - r)
    return best


def enclosed(prot, gx, gy, z):
    """For one height: which grid points have protein around them in the plane."""
    near = prot[np.abs(prot[:, 2] - z) < 2.5]
    n = np.zeros((len(gx), len(gy)), int)
    if len(near) < 20:
        return n > 0
    solid = np.zeros((len(gx), len(gy)), bool)
    solid[np.clip(((near[:, 0] - gx[0]) / STEP).round().astype(int), 0, len(gx) - 1),
          np.clip(((near[:, 1] - gy[0]) / STEP).round().astype(int), 0, len(gy) - 1)] = True
    solid = ndimage.binary_dilation(solid, iterations=2)
    for a in np.arange(RAYS) * 2 * np.pi / RAYS:
        # turn the plane so the ray runs along an axis: a point is covered when anything solid lies further along it
        i, j = np.nonzero(solid)
        u, v = np.cos(a), np.sin(a)
        X, Y = np.meshgrid(np.arange(len(gx)), np.arange(len(gy)), indexing='ij')
        across = np.round(-X * v + Y * u).astype(int)
        along = X * u + Y * v
        lo = across.min()
        far = np.full(across.max() - lo + 1, -np.inf)
        np.maximum.at(far, across[i, j] - lo, along[i, j])
        n += far[across - lo] > along
    return n >= ENCLOSED


LOWEST = -1.0            # Å: how far atoms may overlap the middle of a shut path before it counts as no path


WATER = 1.15             # Å: the radius of a pore that one water fits through
SIDEWAYS = 4.0           # how much dearer a step in the plane is than one up, for its length


def climb(c, lowest, every=1):
    """The path through a grid of clearances that goes up at each step, and to a neighbouring column only at each EVERY-th: grid
    points, or None.
    Its narrowest place is as wide as can be, and of those it is the one with most room and least swerving."""
    best = c[:, :, 0]
    for k in range(1, c.shape[2]):
        best = np.minimum(c[:, :, k], ndimage.grey_dilation(best, size=(3, 3), mode='constant', cval=-9) if k % every == 0 else best)
    low = best.max() - 0.02
    if low < lowest:
        return None
    cost = np.where(c >= low, 1 / np.maximum(c, 0.05) ** 2, np.inf)
    steps = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
    total, back = cost[:, :, 0], []
    for k in range(1, c.shape[2]):
        wide = np.pad(total, 1, constant_values=np.inf)
        n, m = total.shape
        ways = np.stack([wide[1 + i:1 + i + n, 1 + j:1 + j + m] + 0.05 * (i * i + j * j) + np.where(np.isfinite(cost[:, :, k]), cost[:, :, k], 0) * (1 + i * i + j * j) ** 0.5 for i, j in steps])
        pick = ways.argmin(0) if k % every == 0 else np.full((n, m), 4)          # 4: straight up
        total = np.where(np.isfinite(cost[:, :, k]), np.take_along_axis(ways, pick[None], 0)[0], np.inf)
        back.append(pick)
    if not np.isfinite(total).any():
        return None
    i, j = np.unravel_index(total.argmin(), total.shape)
    path = [(i, j, c.shape[2] - 1)]
    for k in range(c.shape[2] - 2, -1, -1):
        di, dj = steps[back[k][i, j]]
        i, j = i + di, j + dj
        path.append((i, j, k))
    return np.array(path[::-1])


def anyhow(c, lowest):
    """The widest way through a grid of clearances in whatever direction, or None."""
    shape = np.ones((3, 3, 3))

    def joined(t):
        lab, _ = ndimage.label(c >= t, shape)
        ends = np.intersect1d(np.unique(lab[:, :, 0]), np.unique(lab[:, :, -1]))
        ends = ends[ends > 0]
        return np.isin(lab, ends) if len(ends) else None
    a, b = lowest, MAX_RADIUS
    if joined(a) is None:
        return None
    while b - a > 0.02:
        m = (a + b) / 2
        a, b = (m, b) if joined(m) is not None else (a, m)
    ok = joined(a)
    # the middle of the way through: the cheapest path where narrow places cost most
    cost = np.where(ok, 1 / np.maximum(c, 0.05) ** 2, np.inf)
    dist, prev, heap = np.full(c.shape, np.inf), {}, []
    for i, j in np.argwhere(ok[:, :, 0]):
        dist[i, j, 0] = cost[i, j, 0]
        heap.append((dist[i, j, 0], (i, j, 0)))
    heapq.heapify(heap)
    moves = [(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if i or j or k]
    end = None
    while heap:
        d, n = heapq.heappop(heap)
        if d > dist[n]:
            continue
        if n[2] == c.shape[2] - 1:
            end = n
            break
        for m in moves:
            q = (n[0] + m[0], n[1] + m[1], n[2] + m[2])
            if min(q) < 0 or q[0] >= c.shape[0] or q[1] >= c.shape[1] or q[2] >= c.shape[2] or not ok[q]:
                continue
            e = d + cost[q] * (m[0] ** 2 + m[1] ** 2 + m[2] ** 2) ** 0.5 * (1 if m[2] else SIDEWAYS)
            if e < dist[q]:
                dist[q], prev[q] = e, n
                heapq.heappush(heap, (e, q))
    path = [end]
    while path[-1] in prev:
        path.append(prev[path[-1]])
    return np.array(path[::-1])


def widest(prot, prot_el, lip, lip_el, half, axis=None, reach=8.0, lowest=LOWEST):
    """prot, lip: heavy atoms, with z from the bilayer centre. With axis (x, y), or (x, y, dx, dy) for one that
    leans by dx and dy for each Å of height, only points within reach of it count: the pore of a ring of subunits. Returns None when nothing connects the two sides, else
    {'min': radius, 'at': (x, y, z), 'z': heights, 'r': radii, 'path': points, 'room': the radius at each}."""
    inside = prot[np.abs(prot[:, 2]) < half + 3]
    if len(inside) < 100:
        return None
    lo, hi = inside.min(0) - 2, inside.max(0) + 2
    gx, gy, gz = np.arange(lo[0], hi[0], STEP), np.arange(lo[1], hi[1], STEP), np.arange(-half, half + STEP / 2, STEP)
    mask = np.stack([enclosed(inside, gx, gy, z) for z in gz], axis=2)
    if axis is not None:
        x, y, dx, dy = (*axis, 0, 0)[:4]
        off = np.hypot(gx[:, None, None] - x - dx * gz, gy[None, :, None] - y - dy * gz)
        # the wide mouth of a pore can have no protein round it in the plane, but is still on its axis
        mask = (mask | (off < 4)) & (off < reach)
    if not mask.any():
        return None
    P = np.argwhere(mask)
    pts = np.c_[gx[P[:, 0]], gy[P[:, 1]], gz[P[:, 2]]]
    keep = np.abs(lip[:, 2]) < half + 6
    xyz = np.r_[prot, lip[keep]]
    rad = np.array([RADIUS.get(e, 1.85) for e in list(prot_el) + list(np.asarray(lip_el)[keep])])
    c = np.full(mask.shape, -9.0)
    c[tuple(P.T)] = clearance(pts, xyz, rad)
    def refined(path, sizes=(0.2, 0.2, 0.1, 0.1, 0.05)):
        """Between grid points: each point moves in the plane to where it has most room."""
        at = np.c_[gx[path[:, 0]], gy[path[:, 1]], gz[path[:, 2]]]
        for size in sizes:
            shift = np.array([(x, y, 0) for x in (-size, 0, size) for y in (-size, 0, size)])
            room = clearance((at[:, None] + shift).reshape(-1, 3), xyz, rad).reshape(-1, 9)
            at, r = at + shift[room.argmax(1)], room.max(1)
        return at, r

    path = None
    for how in (lambda: climb(c, lowest, 2), lambda: climb(c, lowest), lambda: anyhow(c, lowest)):
        other = how()
        if other is None:
            continue
        for sizes in ((0.2, 0.2, 0.1, 0.1, 0.05), (0.35,) * 3 + (0.15,) * 3 + (0.06,) * 3):
            to, room = refined(other, sizes)
            if path is None or room.min() >= max(WATER, r.min() + 0.4):
                path, xyzp, r = other, to, room
    if path is None:
        return None
    k = int(np.argmin(r))
    prof = [float(r[path[:, 2] == z].min()) if (path[:, 2] == z).any() else None for z in range(len(gz))]
    return {'min': float(r[k]), 'at': xyzp[k].tolist(), 'z': gz.round(2).tolist(), 'r': prof, 'path': xyzp.round(1).tolist(), 'room': r.round(2).tolist()}
