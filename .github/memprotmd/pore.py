"""The permeation path: the widest way through a membrane protein, from one side of the bilayer to the other, and its radius along the way.

On a grid across the membrane, each point's clearance is its distance to the nearest heavy atom of protein or lipid
less that atom's radius. Points count only where protein surrounds them in the plane of the membrane, so a gap
between the protein and the lipids is not a pore, and lipid inside a ring of subunits blocks it. The widest path is
the one whose narrowest point is widest, and its radius at each depth is reported as HOLE reports a pore's.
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


def sighted(c, gx, gy, axis, start):
    """The grid points that can be seen, in the plane, from the middle of the pore: where there is most room within START of
    AXIS at each height. What lies behind the pore's own wall, such as the gap round a selectivity filter, is not in it."""
    rho = np.hypot(gx[:, None] - axis[0], gy[None, :] - axis[1])
    X, Y = np.meshgrid(np.arange(len(gx)), np.arange(len(gy)), indexing='ij')
    seen = np.zeros(c.shape, bool)
    for k in range(c.shape[2]):
        mid = np.where(rho < start, c[:, :, k], -9.0)
        a, b = np.unravel_index(mid.argmax(), mid.shape)
        if mid[a, b] <= -9:
            continue
        wall = min(0.0, mid[a, b] - 0.3)
        steps = np.linspace(0, 1, 2 + int(2 * max(c.shape[:2]) * STEP / 8))
        least = np.full(mid.shape, 9.0)
        for f in steps:
            i, j = np.round(a + (X - a) * f).astype(int), np.round(b + (Y - b) * f).astype(int)
            least = np.minimum(least, c[i, j, k])
        seen[:, :, k] = least >= wall
    return seen


def widest(prot, prot_el, lip, lip_el, half, axis=None, reach=8.0, sight=None):
    """prot, lip: heavy atoms, with z from the bilayer centre. With axis (x, y), only points within
    reach of it count; with sight as well, only the pore whose middle is within that distance
    of the axis, and not what is behind its wall (sighted). Returns None when nothing connects the two sides, else
    {'min': radius, 'at': (x, y, z), 'z': heights, 'r': radii, 'path': points, 'room': the radius at each}."""
    inside = prot[np.abs(prot[:, 2]) < half + 3]
    if len(inside) < 100:
        return None
    lo, hi = inside.min(0) - 2, inside.max(0) + 2
    gx, gy, gz = np.arange(lo[0], hi[0], STEP), np.arange(lo[1], hi[1], STEP), np.arange(-half, half + STEP / 2, STEP)
    mask = np.stack([enclosed(inside, gx, gy, z) for z in gz], axis=2)
    if axis is not None:
        mask &= (np.hypot(gx[:, None] - axis[0], gy[None, :] - axis[1]) < reach)[:, :, None]
    if not mask.any():
        return None
    P = np.argwhere(mask)
    pts = np.c_[gx[P[:, 0]], gy[P[:, 1]], gz[P[:, 2]]]
    keep = np.abs(lip[:, 2]) < half + 6
    xyz = np.r_[prot, lip[keep]]
    rad = np.array([RADIUS.get(e, 1.85) for e in list(prot_el) + list(np.asarray(lip_el)[keep])])
    c = np.full(mask.shape, -9.0)
    c[tuple(P.T)] = clearance(pts, xyz, rad)
    if axis is not None and sight:
        c[~sighted(c, gx, gy, axis, sight)] = -9.0
    shape = np.ones((3, 3, 3))

    def joined(t):
        lab, _ = ndimage.label(c >= t, shape)
        ends = np.intersect1d(np.unique(lab[:, :, 0]), np.unique(lab[:, :, -1]))
        ends = ends[ends > 0]
        return np.isin(lab, ends) if len(ends) else None
    a, b = LOWEST, MAX_RADIUS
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
            e = d + cost[q] * (m[0] ** 2 + m[1] ** 2 + m[2] ** 2) ** 0.5
            if e < dist[q]:
                dist[q], prev[q] = e, n
                heapq.heappush(heap, (e, q))
    path = [end]
    while path[-1] in prev:
        path.append(prev[path[-1]])
    path = np.array(path[::-1])
    xyzp = np.c_[gx[path[:, 0]], gy[path[:, 1]], gz[path[:, 2]]]
    r = c[tuple(path.T)]
    # between grid points: each point moves in the plane to where it has most room
    for size in (0.35, 0.15, 0.06):
        for _ in range(3):
            shift = np.array([(x, y, 0) for x in (-size, 0, size) for y in (-size, 0, size)])
            room = clearance((xyzp[:, None] + shift).reshape(-1, 3), xyz, rad).reshape(-1, 9)
            best = room.argmax(1)
            xyzp, r = xyzp + shift[best], room.max(1)
    k = int(np.argmin(r))
    prof = [float(r[path[:, 2] == z].min()) if (path[:, 2] == z).any() else None for z in range(len(gz))]
    return {'min': float(r[k]), 'at': xyzp[k].tolist(), 'z': gz.round(2).tolist(), 'r': prof, 'path': xyzp.round(1).tolist(), 'room': r.round(2).tolist()}
