#!/usr/bin/env python3
"""python -m pytest tools/memprotmd-ready/test_repacked.py"""
import os
import sys

import gemmi
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import from_cif as F


def test_copies_round_the_wrong_axis_are_packed_together():
    """Four subunits of a tetramer on the 4-fold axis at the middle of the cell, deposited as turned about the axis at its corner."""
    cell, sub = gemmi.UnitCell(65, 65, 200, 90, 90, 90), np.array([[x, y, z] for x in (14, 20, 26) for y in (14, 20, 26) for z in range(-15, 16, 5)], float)
    model = gemmi.Model('1')
    for n in range(4):
        a, chain = n * np.pi / 2, gemmi.Chain('ABCD'[n])
        for i, p in enumerate(sub @ np.array([[np.cos(a), np.sin(a), 0], [-np.sin(a), np.cos(a), 0], [0, 0, 1]])):
            r, atom = gemmi.Residue(), gemmi.Atom()
            r.name, r.seqid, atom.name, atom.element, atom.pos = 'ALA', gemmi.SeqId(str(i + 1)), 'CA', gemmi.Element('C'), gemmi.Position(*p)
            r.add_atom(atom)
            chain.add_residue(r)
        model.add_chain(chain)
    model, before, after = F.repacked(model, cell)
    centres = np.array([np.mean([r[0].pos.tolist() for r in c], 0) for c in model])
    assert before == 0 and after > 50, (before, after)
    middle = centres.mean(0)
    assert np.allclose(np.abs(middle[:2]), 32.5, atol=0.1), middle
    assert np.allclose(np.linalg.norm(centres - middle, axis=1), 12.5 * 2 ** 0.5, atol=0.1)
