#!/usr/bin/env python3
"""python -m pytest tools/memprotmd-weekly/test_curved.py"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..', 'memprotmd-systems')]
import curved
import insertion
import posecheck

INFO = ('Potential Energy (rel): %s\nGlobal curvature (-c): %.6f A^-1 \nCurvature along x and y (-c): %.6f %.6f A^-1 \n'
        '(Inner) Membrane Thickness: 38. A \nTransmembrane residues (T):\n%s\n%s\n')
SHAPES = [(0.0, 0.0), (0.01, 0.01), (-0.01, -0.01), (0.015, 0.0), (0.008, -0.006)]


def bead(i, name, chain, n, p, atom='BB'):
    return 'ATOM  %5d  %-3s%4s %s%4d    %8.3f%8.3f%8.3f  1.00  0.00' % (i % 99999, atom, name, chain, n % 9999, *p)


def write(tmp_path, c, energy=-60.0, tilt=0.0, helices=10):
    """Helices along the normals of a membrane of curvature C, turned by TILT, and the membrane's surfaces."""
    lines, i = [], 0
    for h in range(helices):
        x, y = 40 * np.cos(2 * np.pi * h / helices), 25 * np.sin(2 * np.pi * h / helices)
        o = np.array([x, y, float(curved.surface([x, y], 0.0, c))])
        n = curved.normals(o, c)[0]
        a = np.cross(n, [1.0, 0, 0]); a /= np.linalg.norm(a); b = np.cross(n, a)
        t = np.radians(tilt)
        n, a = np.cos(t) * n + np.sin(t) * a, np.cos(t) * a - np.sin(t) * n
        for k in range(31):
            i += 1
            p = o + n * 1.5 * (k - 15) + 2.3 * (np.cos(np.radians(100 * k)) * a + np.sin(np.radians(100 * k)) * b)
            lines.append(bead(i, 'LEU', chr(65 + h), k + 1, p))
    g = np.stack(np.meshgrid(np.arange(-60, 61, 10.0), np.arange(-60, 61, 10.0)), -1).reshape(-1, 2)
    for h in (19.0, -19.0):
        z = curved.surface(g, h, c)
        lines += [bead(j, 'DUM', 'X', j, (*q, v)) for j, (q, v) in enumerate(zip(g, z)) if np.isfinite(v)]
    n = helices * 31
    pose, info = tmp_path / 'pose.pdb', tmp_path / 'info.txt'
    pose.write_text('REMARK   MEMPRO CURVATURE X Y %10.6f %10.6f\n' % c + '\n'.join(lines) + '\n')
    info.write_text(INFO % (energy, c[0], *c, 'L' * n, 'T' * n))
    return str(pose), str(info)


def test_a_point_on_the_surface_has_its_height():
    xy = np.random.default_rng(0).uniform(-45, 45, (200, 2))
    for c in SHAPES:
        for h in (-19.0, 0.0, 19.0):
            z = curved.surface(xy, h, c)
            assert np.allclose(curved.height(np.c_[xy, z], c), h, atol=1e-6)
    assert np.isnan(curved.surface([90.0, 0.0], 0.0, (0.015, 0.015)))


def test_a_sphere_has_the_distance_from_its_centre():
    p = np.random.default_rng(0).uniform(-30, 30, (50, 3))
    r = 80.0
    assert np.allclose(curved.height(p, (1 / r, 1 / r)), np.linalg.norm(p + [0, 0, r], axis=1) - r)
    assert np.allclose(curved.height(p, (-1 / r, -1 / r)), r - np.linalg.norm(p - [0, 0, r], axis=1))


def test_upright_helices_cross_and_pass_in_every_shape(tmp_path):
    for c in SHAPES:
        pose, info = write(tmp_path, c)
        assert curved.curvature(info) == c
        bb, half = insertion.read_beads(pose, c)
        assert abs(half - 19) < 0.01 and insertion.crossings(bb, half, curvature=c) == 10
        got = posecheck.check(pose, info)
        assert got['helices'] == 10 and got['helix_tilt_deg'] < 8 and got['curvature'] == list(c), got


def test_helices_lying_down_in_a_curved_membrane_are_held(tmp_path):
    got = posecheck.check(*write(tmp_path, (-0.01, -0.01), tilt=80))
    assert not got['ok'] and 'helices tilted' in got['reasons'][0]


def test_turning_over_makes_a_dome_a_bowl():
    text = INFO % (-60.0, 0.01, 0.01, 0.0, 'L', 'T')
    turned = curved.turned_info(text)
    assert 'x and y (-c): -0.010000 0.000000 A^-1' in turned and 'curvature (-c): -0.010000 A^-1' in turned
    assert curved.turned_info(turned) == text


def test_a_curved_membrane_is_tried_when_the_flat_one_is_not_clearly_good(tmp_path):
    assert curved.not_settled(*write(tmp_path, (0.0, 0.0), energy=-60.0)) is None
    assert 'not below' in curved.not_settled(*write(tmp_path, (0.0, 0.0), energy=30.0))


def test_a_slight_curvature_or_an_older_info_is_flat(tmp_path):
    f = tmp_path / 'i.txt'
    f.write_text(INFO % (-60.0, 0.0002, 0.0002, 0.0002, 'L', 'T'))
    assert curved.curvature(str(f)) == (0.0, 0.0)
    f.write_text('Potential Energy (rel): 3\n')
    assert curved.curvature(str(f)) == (0.0, 0.0)
