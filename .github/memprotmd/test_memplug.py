"""Tests for memplug.py and lumen.py: python3 .github/memprotmd/test_memplug.py (needs numpy, scipy, mdtraj)."""
import math
import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import connected as C  # noqa: E402
import lumen as L  # noqa: E402
import dewet as D  # noqa: E402
import memplug as M  # noqa: E402
import snapshot as S  # noqa: E402
import snapshot as S  # noqa: E402


def ring(name, radius=11.0, helices=10):
    """Upright helices of one residue round an open middle, z from the bilayer's centre."""
    prot, chain = [], []
    for h in range(helices):
        a = 2 * math.pi * h / helices
        for i in range(30):
            at = []
            for atom, r, turn, dz in (('N', 1.55, -28, -0.9), ('CA', 2.3, 0, 0), ('C', 1.65, 27, 1.1), ('O', 1.95, 32, 2.3), ('CB', 3.3, 0, 0), ('CG', 4.6, 0, 0.5)):
                t = math.radians(100 * i + turn) + a
                at.append((atom, (radius * math.cos(a) + r * math.cos(t), radius * math.sin(a) + r * math.sin(t), 1.5 * i - 21.75 + dz)))
            res = name(i) if callable(name) else name
            if res in ('ASP', 'GLU', 'GLN'):
                at.append(('OD1', (at[-1][1][0] + 1.2 * math.cos(t), at[-1][1][1] + 1.2 * math.sin(t), at[-1][1][2])))
            prot.append((res, at))
            chain.append(chr(65 + h))
    return prot, chain


LIPID = [(0, 'tail', 'C%d' % i, (0.0, 0.0, 1.0 * i - 8)) for i in range(16)] + [(1, 'tail', 'C%d' % i, (60.0, 0.0, 1.0 * i - 8)) for i in range(16)]
middle = lambda found: [f for f in found if np.hypot(*f['at']) < 3]      # noqa: E731


class T(unittest.TestCase):
    def test_a_greasy_lumen_is_a_plug(self):
        prot, chain = ring('LEU')
        found, held, fill = L.judge(prot, LIPID, 20.0, chain, resolved=[('OLA', np.array([x for *_, x in LIPID[:16]]))],
                                    wet=[('water', np.array([[0.0, 0, 3]])), ('K', np.array([[60.0, 0, 0]]))])
        self.assertEqual([(f['is'], f['lipids'], f['seen']) for f in middle(found)], [('plug', 1, {'OLA': 1})])
        self.assertEqual(middle(found)[0]['wet'], {'water': 1})
        self.assertEqual(held, set())
        self.assertTrue(fill)

    def test_a_polar_lumen_is_a_pore(self):
        prot, chain = ring('GLU')
        found, held, fill = L.judge(prot, LIPID, 20.0, chain)
        self.assertEqual([f['is'] for f in middle(found)], ['pore'])
        self.assertEqual((held, fill), ({0}, []))

    def test_one_polar_ring_is_enough(self):
        prot, chain = ring(lambda i: 'ASP' if 12 <= i <= 17 else 'LEU')
        self.assertEqual([f['is'] for f in middle(L.judge(prot, LIPID, 20.0, chain)[0])], ['pore'])

    def test_the_chance_of_lipid(self):
        self.assertGreater(L.chance(8, 1.0), 0.75)
        self.assertLess(L.chance(6, -0.5), 0.1)
        self.assertLess(L.chance(3, 0.5), L.chance(8, 0.5))
        prot, chain = ring('LEU')
        plug = L.together(L.judge(prot, LIPID, 20.0, chain)[0])[0]
        self.assertGreater(plug['p'], 0.6)
        way = plug['ways'][0]                   # a tube up the middle, greasy all the way
        self.assertGreater(way[-1][2] - way[0][2], 20)
        self.assertTrue(all(np.hypot(*w[:2]) < 3 and w[3] > 2 and w[4] > 1 for w in way))

    def test_a_ring_of_many_small_helical_subunits_is_a_plug(self):
        polar = lambda i: 'ASP' if 12 <= i <= 17 else 'LEU'      # noqa: E731
        main = C.through(*ring(polar), 0.0, 20.0)
        self.assertEqual((main['is'], main['by']), ('plug', 'ring'))

    def test_the_way_through_is_one_thing(self):
        for name, what in (('LEU', 'plug'), (lambda i: 'ASP' if 12 <= i <= 17 else 'LEU', 'pore')):
            prot, chain = ring(name, 8.5, 7)
            main = C.through(prot, chain, 0.0, 20.0)
            self.assertEqual((main['is'], main['by']), (what, 'axis'))
            self.assertTrue(C.joined([[0.5, 0, z, 4.0, 0] for z in range(-15, 16, 3)], main['way']))
            self.assertFalse(C.joined([[12.0, 0, z, 4.0, 0] for z in range(-15, 16, 3)], main['way']))

    def test_few_crossings_leave_no_room_for_a_pore_of_its_own(self):
        prot, chain = ring(lambda i: 'ASP' if 12 <= i <= 17 else 'LEU', 8.5, 7)
        self.assertEqual(C.through(prot, chain, 0.0, 20.0)['place'], 'middle')
        self.assertEqual(C.crossings(np.array([-20, -9, 3, 12, 20, 9, -4, -12, -3, 2, -15, 15.0])), 3)

    def test_backbone_oxygens_make_a_filter(self):
        # greasy amino acids, with their oxygens turned to the middle for a few residues
        prot, chain = ring('VAL', 8.5, 7)
        turned = [(r, [(n, (x[0] * 0.45, x[1] * 0.45, x[2]) if n == 'O' and abs(x[2] - 5) < 5 else x) for n, x in a]) for r, a in prot]
        self.assertEqual(C.through(prot, chain, 0.0, 20.0)['is'], 'plug')
        self.assertEqual(C.through(turned, chain, 0.0, 20.0)['is'], 'pore')

    def test_words_in_a_title_do_not_move_a_pore(self):
        ref = lambda t: {'title': t, 'entities': []}      # noqa: E731
        self.assertIs(S.is_channel(ref('The GLIC pentameric ligand-gated ion channel crystallized in acetate buffer')), True)
        self.assertIs(S.is_channel(ref('Potassium channel KcsA-Fab with tetrahexylammonium')), True)
        self.assertIs(S.is_channel(ref('Influenza A M2 proton channel')), True)
        self.assertEqual(S.is_channel(ref('Helicobacter pylori urea channel')), 'subunit')
        self.assertEqual(S.is_channel(ref('The pore of ammonia channels')), 'subunit')

    def test_a_cofactor_fills_its_space(self):
        prot, chain = ring('LEU')
        pigment = [('C', (float(x), float(y), float(z))) for x in range(-8, 9, 2) for y in range(-8, 9, 2) for z in range(-18, 19, 2)]
        self.assertEqual(middle(L.judge(prot, LIPID, 20.0, chain, solid=pigment)[0]), [])

    def test_copies_run_together_are_told_apart(self):
        names = ['ALA', 'LEU', 'GLY', 'VAL', 'SER'] * 5 + ['TRP']
        ca = np.array([[0.0, 0, 3.8 * (i % 26)] for i in range(78)])
        self.assertEqual([len(u) for u in L.units(names * 3, ca, [' '] * 78)], [26, 26, 26])

    def test_copies_that_end_differently_are_told_apart(self):
        rng = np.random.default_rng(1)
        one, other = rng.choice(['ALA', 'LEU', 'GLY', 'VAL', 'SER', 'ILE'], 70).tolist(), rng.choice(['ASP', 'LYS', 'TRP', 'PHE'], 50).tolist()
        line = lambda n, x: np.array([[x, 0, 3.8 * i] for i in range(n)])      # noqa: E731
        names, ca = list(other), [line(50, 0.0)]
        for k, n in enumerate((70, 68, 69, 70)):
            names += one[:n]
            ca.append(line(n, 20.0 * (k + 1)))
        names += other[::-1]
        ca.append(line(50, 100.0))
        self.assertEqual([len(u) for u in L.units(names, np.concatenate(ca), [' '] * len(names))], [50, 70, 68, 69, 70, 50])

    def test_a_model_that_starts_late(self):
        cid = [c for c in 'ABCDEF' for _ in range(3)]
        same = {c: 'A' for c in 'ABCDEF'}
        self.assertEqual(M.first_modelled(cid, ['19', '20', '21'] * 6, same, set('ABCDEF'))[0], 19)
        self.assertIsNone(M.first_modelled(cid, ['2', '3', '4'] * 6, same, set('ABCDEF')))

    def test_the_axis_subunits_turn_about(self):
        rng = np.random.default_rng(2)
        one = np.cumsum(rng.normal(0, 1.5, (60, 3)), axis=0)
        one += (18, 0, 0) - one.mean(0)
        names = rng.choice(['ALA', 'LEU', 'GLY', 'VAL', 'SER', 'TRP'], 60).tolist()
        lean = math.radians(6)
        tilt = np.array([[math.cos(lean), 0, math.sin(lean)], [0, 1, 0], [-math.sin(lean), 0, math.cos(lean)]])
        for n in (2, 4, 5):
            prot, cid = [], []
            for k in range(n):
                a = 2 * math.pi * k / n
                turn = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1]])
                prot += [(r, [('CA', tuple(x))]) for r, x in zip(names, (one @ turn.T) @ tilt.T + (30, 40, 50))]
                cid += [str(k)] * 60
            axis, copies = S.symmetry(prot, 50.0, cid, set(cid))
            self.assertEqual(copies, n)
            np.testing.assert_allclose(axis, (30, 40, math.tan(lean), 0), atol=0.01)

    def test_the_wall_of_a_path(self):
        way = np.array([[0.0, 0, z] for z in np.arange(-19, 19.5, 0.75)])
        got = {}
        for name in ('LEU', 'ASP'):
            wall = S.lining(way, np.full(len(way), 5.0), ring(name)[0], 0.0)
            got[name] = wall[len(wall) // 2]
        self.assertAlmostEqual(got['LEU'], L.SCALE['single']['LEU'], 3)
        self.assertAlmostEqual(got['ASP'], L.SCALE['single']['ASP'], 3)

    def test_the_dewetting_heuristic(self):
        # narrow and greasy is inside the contour, wide or water-loving is not
        s, dry = D.score([0.3, 0.3, -0.4], [0.2, 0.55, 0.2])
        self.assertEqual(dry.tolist(), [True, False, False])
        self.assertAlmostEqual(s, 0.2, 2)
        way = np.array([[0.0, 0, z] for z in np.arange(-19, 19.5, 0.75)])
        for name, radius, says in (('LEU', 2.5, True), ('LEU', 6.0, False), ('ASP', 2.5, False)):
            got = D.predict(way, np.full(len(way), radius), [(r, np.array(dict(a)['CA']), np.mean([x for _, x in a], axis=0)) for r, a in ring(name, radius=9.0)[0]])
            self.assertEqual(got['dry'], says, (name, radius))

    def test_which_channels_have_a_pore_in_each_subunit(self):
        for title, what in (('Structure of the human HCN1 channel', True), ('AQP1 water channel', 'subunit'), ('OmpF porin', 'subunit'), ('G protein-gated inward rectifier K+ channel GIRK2', True), ('GLIC in complex with DHA', True), ('GPCR-G protein complex', False), ('Channel-forming signaling protein', True), ('A sugar transporter', False)):
            self.assertEqual(S.is_channel({'title': title}), what, title)

    def test_what_counts_as_a_cofactor(self):
        for yes in ('CHLOROPHYLL A', 'PROTOPORPHYRIN IX CONTAINING FE', 'HEME C', 'BETA-CAROTENE', 'RETINAL', 'IRON/SULFUR CLUSTER', 'BACTERIOPHEOPHYTIN A', 'FLAVIN-ADENINE DINUCLEOTIDE', 'SPHEROIDENE'):
            self.assertTrue(M.COFACTOR.search(yes), yes)
        for no in ('CHOLESTEROL HEMISUCCINATE', 'OLEIC ACID', 'UBIQUINONE-10', 'DODECYL-BETA-D-MALTOSIDE', 'CARDIOLIPIN'):
            self.assertFalse(M.COFACTOR.search(no), no)

    def test_tails_are_not_rings(self):
        chain = [('C', (1.25 * i, 0.9 * (i % 2), 0.0)) for i in range(8)]
        ring = [('C', (1.4 * math.cos(i * math.pi / 3), 1.4 * math.sin(i * math.pi / 3), 0.0)) for i in range(6)]
        self.assertGreaterEqual(M.tail(chain), 7)
        self.assertEqual(M.tail(ring), 0)

    def test_two_bilayers(self):
        heads = np.array([-55.0, -15] * 20 + [15.0, 55] * 20)
        up = np.array([False, True] * 40)
        self.assertEqual(M.bilayers(heads, up, True), [(-35.0, 20.0), (35.0, 20.0)])


if __name__ == '__main__':
    unittest.main()
