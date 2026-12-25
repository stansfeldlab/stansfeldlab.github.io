"""The distance between periodic copies, and publish.py refusing a system whose box is too small."""
import json
import tempfile
import unittest
from pathlib import Path

import boxcheck
import publish


def pdb(path, box, points):
    rows = ['CRYST1%9.3f%9.3f%9.3f  90.00  90.00  90.00 P 1           1' % (*box, 100)]
    rows += ['ATOM  %5d  CA  LEU A%4d    %8.3f%8.3f%8.3f  1.00  0.00' % (i, i, *p) for i, p in enumerate(points, 1)]
    rows.append('ATOM  99999  P   DPPC    1    %8.3f%8.3f%8.3f  1.00  0.00' % (0, 0, 0))
    Path(path).write_text('\n'.join(rows) + '\n')


ROD = [(5 * i, 50, 50) for i in range(21)]          # 100 A along x


class BoxTest(unittest.TestCase):
    def setUp(self):
        self.d = tempfile.TemporaryDirectory()
        self.addCleanup(self.d.cleanup)
        self.f = str(Path(self.d.name) / 'a.pdb')

    def gap(self, box, points=ROD):
        pdb(self.f, box, points)
        return boxcheck.image_gap(self.f, 45.0)

    def test_gap(self):
        self.assertAlmostEqual(self.gap((140, 60)), 40.0)
        self.assertAlmostEqual(self.gap((109, 90)), 9.0)       # 34OC's case: the long axis on the short side
        self.assertAlmostEqual(self.gap((90, 109), [(y, x, z) for x, y, z in ROD]), 9.0)
        self.assertEqual(self.gap((300, 300)), 45.0)

    def test_diagonal_copy(self):
        ends = [(0, 0, 50), (90, 80, 50)]
        self.assertAlmostEqual(self.gap((100, 90), ends), 200 ** 0.5, places=3)

    def test_publish_refuses_a_small_box(self):
        for box, ok in (((109, 90), False), ((140, 60), True)):
            entry = Path(self.d.name) / 'pdb' / 'pdb_00001abc'
            (entry / 'ccd2md/dppc').mkdir(parents=True, exist_ok=True)
            pdb(entry / 'ccd2md/dppc/structure.pdb', box, ROD)
            if ok:
                publish.check_box('ccd2md/dppc', entry)
            else:
                with self.assertRaisesRegex(RuntimeError, 'box'):
                    publish.check_box('ccd2md/dppc', entry)
        publish.check_box('mempro', entry)


if __name__ == '__main__':
    unittest.main()
