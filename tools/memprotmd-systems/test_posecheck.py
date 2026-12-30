#!/usr/bin/env python3
"""python -m pytest tools/memprotmd-systems/test_posecheck.py"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import posecheck

NAMES = np.random.default_rng(1).choice(['ALA', 'LEU', 'GLY', 'LYS'], 60)


def turn(axis, deg):
    x, y, z = np.array(axis) / np.linalg.norm(axis)
    k = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    return np.eye(3) + np.sin(np.radians(deg)) * k + (1 - np.cos(np.radians(deg))) * k @ k


def write(tmp_path, order, tilt, rise=0.0, noise=0.0):
    rng = np.random.default_rng(0)
    one = rng.normal(size=(60, 3)) * 10 + [20, 0, 0]
    lines = []
    for c in range(order):
        xyz = one @ turn([0, 0, 1], 360 / order * c).T + [0, 0, rise * c]
        xyz = (xyz + (rng.normal(size=xyz.shape) * noise if c else 0)) @ turn([1, 0, 0], tilt).T
        for i, (name, p) in enumerate(zip(NAMES, xyz), 1):
            lines.append('ATOM  %5d  BB  %3s %s%4d    %8.3f%8.3f%8.3f  1.00  0.00' % (i, name, 'ABCDEFG'[c], i, *p))
    pose, info = tmp_path / 'pose.pdb', tmp_path / 'info.txt'
    pose.write_text('\n'.join(lines) + '\n')
    info.write_text('Potential Energy (rel): -50.0\nTransmembrane residues (T):\nAAAA\nTTTT\n')
    return posecheck.check(str(pose), str(info))


def test_axis_along_the_normal_or_in_the_plane_passes(tmp_path):
    for order, tilt in ((3, 0), (4, 10), (2, 90), (2, 80)):
        got = write(tmp_path, order, tilt)
        assert got['ok'], got
        assert abs(got['symmetry_axis_deg'] - tilt) < 0.2


def test_tilted_axis_is_held(tmp_path):
    for order in (2, 3, 7):
        got = write(tmp_path, order, 72)
        assert not got['ok'] and got['reasons'] == ['symmetry axis 72 deg from the membrane normal']


def test_no_axis_no_verdict(tmp_path):
    for args in ((1, 72), (3, 72, 12.0), (2, 72, 0.0, 5.0)):    # one chain, a screw, chains that differ
        got = write(tmp_path, *args)
        assert got['ok'] and got['symmetry_axis_deg'] is None


def test_unfavourable_after_deformation_is_held(tmp_path):
    write(tmp_path, 1, 0)
    pose, info = tmp_path / 'pose.pdb', tmp_path / 'info.txt'
    (tmp_path / 'Deformations').mkdir()
    energy = tmp_path / 'Deformations' / 'Energy.txt'
    for thickness, contact, ok in ((38, -90.0, True), (38, 36.0, False), (34, 36.0, True)):
        info.write_text('Potential Energy (rel): -50.0\n(Inner) Membrane Thickness: %d. A\n'
                        'Transmembrane residues (T):\n%s\n%s\n' % (thickness, 'A' * 30, 'T' * 30))
        energy.write_text('rel_def (E_def-E_none): -99.0\nrel_def_noblock: %.3f\n' % contact)
        got = posecheck.check(str(pose), str(info))
        assert got['ok'] is ok, got
        assert got['deformed_contact_per_residue'] == (contact / 30 if thickness == 38 else None)
