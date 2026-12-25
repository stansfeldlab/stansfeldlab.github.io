"""The assembly checks: one ring or two, and how the copies are counted."""
import unittest

import numpy as np

from from_template import close_pairs, fit, rings


def ring(n, radius=30.0, z=0.0):
    return [np.array([radius * np.cos(t), radius * np.sin(t), z]) for t in np.linspace(0, 2 * np.pi, n, endpoint=False)]


class ChecksTest(unittest.TestCase):
    def test_one_ring_is_flat(self):
        self.assertLess(rings(ring(6)), 1.0)

    def test_a_gap_junction_is_two_rings(self):
        self.assertAlmostEqual(rings(ring(6) + ring(6, z=38.0)), 38.0, places=3)

    def test_a_tilted_ring_is_still_one_ring(self):
        c = np.array(ring(4))
        t = np.radians(20)
        rot = np.array([[1, 0, 0], [0, np.cos(t), -np.sin(t)], [0, np.sin(t), np.cos(t)]])
        self.assertLess(rings(list(c @ rot.T)), 1.0)

    def test_fit_recovers_a_known_turn(self):
        a = np.random.default_rng(0).normal(size=(30, 3)) * 10
        t = np.radians(35)
        rot = np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]])
        b = a @ rot.T + [5, -2, 1]
        got, shift, rmsd = fit(a, b)
        self.assertLess(rmsd, 1e-6)
        self.assertTrue(np.allclose(a @ got.T + shift, b, atol=1e-6))

    def test_contacts_are_counted_within_the_cutoff(self):
        a = np.array([[0.0, 0, 0]])
        self.assertEqual(close_pairs(a, np.array([[2.0, 0, 0]]), 3.0), 1)
        self.assertEqual(close_pairs(a, np.array([[4.0, 0, 0]]), 3.0), 0)


if __name__ == '__main__':
    unittest.main()


class SplitTest(unittest.TestCase):
    """A model with no label_seq (one that has been through a PDB file) still splits into whole chains."""

    def test_author_numbering_keeps_a_chain_together(self):
        import os
        import sys
        import gemmi
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'memprotmd-ready'))
        import from_cif
        model = gemmi.Model('1')
        chain = gemmi.Chain('A')
        for i in range(1, 8):
            res = gemmi.Residue()
            res.name, res.seqid = 'ALA', gemmi.SeqId(str(i))
            for name, dx in (('N', 0.0), ('CA', 1.5), ('C', 2.5)):
                atom = gemmi.Atom()
                atom.name, atom.element = name, gemmi.Element('C')
                atom.pos = gemmi.Position(i * 3.0 + dx, 0, 0)
                res.add_atom(atom)
            chain.add_residue(res)
        model.add_chain(chain)
        out, segments = from_cif.split_at_gaps(model)
        self.assertEqual(segments, 1)
        self.assertEqual(len(out[0]), 7)
