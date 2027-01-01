"""Tests for lumenfill.py: python3 tools/memprotmd-systems/test_lumenfill.py (needs numpy, scipy, mdtraj)."""
import math
import os
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parents[1] / '.github' / 'memprotmd')]
import lumenfill as F  # noqa: E402

BEADS = 'NC3 PO4 GL1 GL2 C1A C2A C3A C4A C1B C2B C3B C4B'.split()
DEEP = [22, 19, 16, 15, 12, 9, 6, 3, 12, 9, 6, 3]


def lipid(x, y, up=True):
    return [['DPPC', b, [x + (2.0 if b.endswith('B') else 0), y, 50 + (z if up else -z)]] for b, z in zip(BEADS, DEEP)]


def system(folder, name, inside):
    """Upright helices of one residue, ten of leucine (a c-ring) and seven of anything else, round an open middle, in a square of lipids, with INSIDE in the middle."""
    prot, beads, n, wide = [], [], *((10, 11) if name == 'LEU' else (7, 9.5))
    for h in range(n):
        a = 2 * math.pi * h / n
        for i in range(30):
            for atom, r, turn, dz in (('N', 1.55, -28, -0.9), ('CA', 2.3, 0, 0), ('C', 1.65, 27, 1.1), ('O', 1.95, 32, 2.3), ('CB', 3.3, 0, 0), ('CG', 4.6, 0, 0.5), *([('OE1', 5.8, 0, 0.5)] if name == 'GLU' else [])):
                t = math.radians(100 * i + turn) + a
                x = (wide * math.cos(a) + r * math.cos(t), wide * math.sin(a) + r * math.sin(t), 50 + 1.5 * i - 21.75 + dz)
                prot.append('ATOM  %5d  %-3s %s %s%4d    %8.3f%8.3f%8.3f' % (len(prot) + 1, atom, name, chr(65 + h), i + 1, *x))
                if atom == 'CA':
                    beads.append([[name, 'BB', list(x)]])
    lipids = [lipid(x, y, up) for x in range(-60, 61, 12) for y in range(-60, 61, 12) if math.hypot(x, y) > 25 for up in (True, False)] + inside
    water = [[['W', 'W', [x, y, z]]] for x in range(-60, 61, 10) for y in range(-60, 61, 10) for z in (5, 95)] + [[['W', 'W', [0.0, 0.0, 50.0]]]]
    F.write_gro(folder + '/s.gro', 'test', beads + lipids + water + [[['ION', 'NA', [0, 0, 1]]]], '12 12 10')
    Path(folder + '/t.top').write_text('[ system ]\ntest\n\n[ molecules ]\nProtein 1\nDPPC %d\nW %d\nNA 1\n' % (len(lipids), len(water)))
    Path(folder + '/p.pdb').write_text('\n'.join(prot) + '\n')
    return len(lipids), len(water)


class T(unittest.TestCase):
    def fill(self, name, inside, **allowed):
        with tempfile.TemporaryDirectory() as d:
            before = system(d, name, inside)
            r = F.run(d + '/s.gro', d + '/t.top', d + '/p.pdb', dict({'pore': True, 'plug': True}, **allowed))
            beads = F.read_gro(d + '/s.gro')[1]
            _, mols, _, _ = F.split(d + '/t.top', beads)          # raises if they no longer agree
            n = dict(mols)
            self.assertEqual(sum(b[0] == 'DPPC' for b in beads), 12 * n['DPPC'])
            self.assertEqual(sum(b[1] == 'W' for b in beads), n['W'])
            return r, n['DPPC'] - before[0], n['W'] - before[1]

    def test_lipid_in_a_pore_becomes_water_bead_for_bead(self):
        r, lipids, water = self.fill('GLU', [lipid(0, 0), lipid(0, 0, False)])
        self.assertEqual((r['done'], lipids, water), (True, -2, 24))

    def test_a_pore_is_left_alone_where_it_may_not_be_changed(self):
        self.assertEqual(self.fill('GLU', [lipid(0, 0)], pore=False)[1:], (0, 0))

    def test_an_empty_plug_gets_lipid_and_loses_its_water(self):
        r, lipids, water = self.fill('LEU', [])
        self.assertGreater(lipids, 0)
        self.assertEqual((r['done'], lipids % 2, water), (True, 0, -1))

    def test_a_plug_with_lipid_is_left_alone(self):
        self.assertEqual(self.fill('LEU', [lipid(0, 0), lipid(0, 0, False)])[1], 0)

    def test_a_pore_with_lipid_in_its_structure_is_left_alone(self):
        seen = [['PTY', [[0, 0, 40 + i] for i in range(12)]]]
        self.assertEqual(self.fill('GLU', [lipid(0, 0)], seen=seen)[1:], (0, 0))
        self.assertEqual(self.fill('GLU', [lipid(0, 0)], seen=[['PTY', [[50, 0, 40 + i] for i in range(12)]]])[1:], (-1, 12))

    def test_a_plug_beside_cofactors_is_filled_only_where_lipid_is_seen(self):
        self.assertEqual(self.fill('LEU', [], plug=False)[1], 0)
        self.assertGreater(self.fill('LEU', [], plug=False, seen=[['PC1', [[0, 0, 40 + i] for i in range(12)]]])[1], 0)

    def test_rules(self):
        self.assertEqual(F.rules(False, True), {'pore': True, 'plug': True, 'late': False})
        self.assertEqual(F.rules(False, False)['pore'], False)          # lipid seen in the pore would be missed
        self.assertEqual(F.rules(True, True)['plug'], False)


if __name__ == '__main__':
    unittest.main()
