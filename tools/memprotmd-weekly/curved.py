#!/usr/bin/env python3
"""The curved membrane of a MemPrO pose (mempro -c): its curvatures, and heights above it.

MemPrO 0.10 writes the curvatures along x and y (1/A, above 0 where the membrane falls away from the origin, 0 for a
flat membrane) in info_rank_1.txt, and centres the membrane's midplane on the origin. height() is MemPrO's own
membrane_height: the distance from the midplane along its normal, z itself when the membrane is flat.

When is a curved membrane tried? MemPrO places a protein in a flat membrane first, in the weekly check
(mempro_one.sh). If that pose is not clearly good (not_settled: energy not below SETTLED, or its symmetry axis over
MAX_AXIS from both the normal and the plane), MemPrO is run once more with -c, which keeps the flat membrane unless a
curved one is much better. Of 3,888 published CCD2MD builds, 105 had an energy above 0; 48 of them were better in a
curved membrane, most of them ATP synthase dimers (30 December 2026). Beta-barrels are left out: their energy depends
on the thickness far more than on the curvature.

Usage: curved.py ORIENTED.pdb[.gz] INFO.txt    prints 'yes' if a curved membrane should be tried, with the reason
"""
import os
import re
import sys

import numpy as np

SETTLED = -15.0      # MemPrO's own limit (FLAT_POTENTIAL): below it, no curved membrane is tried
FLAT = 1 / 3000      # 1/A: a slighter curvature is built flat (CCD2MD)


def curvature(info):
    """(along x, along y) in 1/A from info_rank_1.txt; (0.0, 0.0) for a flat membrane, or two membranes."""
    found = re.search(r'Curvature along x and y[^:\n]*: *(\S+) +(\S+)', open(info).read())
    c = tuple(float(v) for v in found.groups()) if found else (0.0, 0.0)
    return c if max(map(abs, c)) > FLAT else (0.0, 0.0)


def _height(a, h, c):
    return (c * (a * a + h * h) + 2 * h) / (1 + np.sqrt(c * c * a * a + (1 + c * h) ** 2))


def height(xyz, c):
    """Height (A) of points above the midplane, along its normal."""
    xyz = np.asarray(xyz, float)
    if not any(c):
        return xyz[..., 2].copy()
    return _height(xyz[..., 0], _height(xyz[..., 1], xyz[..., 2], c[1]), c[0])


def reach(xyz, c):
    """How far round the curve points are from the protein's axis: the larger of their angles (degrees) along x and y."""
    xyz = np.asarray(xyz, float)
    turn = lambda a, h, k: np.degrees(np.arctan2(np.abs(k * a), 1 + k * h))
    return np.maximum(turn(xyz[..., 1], xyz[..., 2], c[1]), turn(xyz[..., 0], _height(xyz[..., 1], xyz[..., 2], c[1]), c[0]))


def flattened(xyz, c):
    """The points with their heights above the midplane as z: for rules written for a flat membrane."""
    out = np.array(xyz, float)
    out[..., 2] = height(xyz, c)
    return out


def surface(xy, h, c):
    """z of the points at XY on the surface H above the midplane; nan beyond where the membrane reaches."""
    def undo(a, h, k):
        if not k:
            return np.zeros_like(a) + h
        with np.errstate(invalid='ignore'):
            return (np.sqrt((1 + k * h) ** 2 - (k * a) ** 2) - 1) / k
    xy = np.asarray(xy, float)
    return undo(xy[..., 1], undo(xy[..., 0], h, c[0]), c[1])


def normals(xyz, c):
    """Unit normals of the membrane at points (the direction in which the height rises)."""
    xyz = np.asarray(xyz, float).reshape(-1, 3)
    if not any(c):
        return np.tile([0.0, 0.0, 1.0], (len(xyz), 1))
    step = 0.01
    g = np.stack([(height(xyz + d, c) - height(xyz - d, c)) for d in np.eye(3) * step], 1)
    return g / np.linalg.norm(g, axis=1)[:, None]


def turned_info(text):
    """MemPrO's info for the pose turned over about x: a dome becomes a bowl."""
    def negate(m):
        return m.group(1) + re.sub(r'-?\d+\.\d+', lambda v: '%.6f' % (0.0 - float(v.group())), m.group(2))
    return re.sub(r'^((?:Global curvature|Curvature along x and y)[^:\n]*:)([^A\n]*)', negate, text, flags=re.M)


def not_settled(oriented, info):
    """Why a flat pose is not clearly good, or None."""
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'memprotmd-systems'))
    import posecheck
    energy = posecheck.read_info(info)[0]
    if energy >= SETTLED:
        return f'energy {energy:g} in a flat membrane, not below {SETTLED:g}'
    axis = posecheck.symmetry_axis(oriented)
    if axis and posecheck.MAX_AXIS < axis[1] < 90 - posecheck.MAX_AXIS:
        return f'symmetry axis {axis[1]:.0f} deg from the normal of a flat membrane'
    return None


if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    why = not_settled(*sys.argv[1:])
    print(f'yes: {why}' if why else 'no')
