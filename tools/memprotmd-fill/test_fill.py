import json
import os
import tempfile
import unittest

from fill import candidates, decide, months, is_past


class T(unittest.TestCase):
    def test_shares_with_past_weeks_only(self):
        self.assertTrue(is_past('MemProtMD weekly: 2026-05-20'))
        self.assertFalse(is_past('MemProtMD weekly: the latest Wednesday'))
        self.assertFalse(is_past('MemProtMD weekly: 2026-12-23'))
        self.assertEqual(decide(['completed'], False, 30, [(27, 30)], False, past=True)[0], 1)
        self.assertEqual(decide(['in_progress', 'completed'], False, 30, [(27, 30)], False, past=True)[0], 0)
        self.assertEqual(decide(['completed'], True, 0, [(27, 30)], False, past=True)[0], 0)       # new structures first

    def test_decide(self):
        self.assertEqual(decide([], False, 0, [], False)[0], 1)                 # the first batch goes alone
        self.assertEqual(decide(['in_progress'], False, 0, [], False)[0], 0)
        self.assertEqual(decide([], False, 8, [], False)[0], 1)
        self.assertEqual(decide([], False, 12, [], False)[0], 0)
        self.assertEqual(decide(['completed'], False, 0, [(27, 30)], False)[0], 2)
        self.assertEqual(decide(['completed'], False, 5, [(27, 30)], False)[0], 1)
        self.assertEqual(decide(['completed'], False, 20, [(27, 30)], False)[0], 0)
        self.assertEqual(decide(['completed'], True, 0, [(27, 30)], False)[0], 0)
        self.assertEqual(decide(['completed'], False, 0, [(3, 30)], False)[0], -1)
        self.assertEqual(decide(['completed'], False, 0, [(3, 30)], True)[0], 2)

    def test_order_and_exclusions(self):
        d = tempfile.mkdtemp()
        json.dump({'9new': {}}, open(d + '/baseline.json', 'w'))
        json.dump({'31am': ''}, open(d + '/not_listed.json', 'w'))
        open(d + '/2026-12-25-assembly-sweep.tsv', 'w').write('group\tpdb\nrebuild\t9OLD\n')
        open(d + '/2026-12-26-assembly-sweep.tsv', 'w').write('group\tpdb\nrebuild\t2W0F\ncheck first\t1ABC\n')
        open(d + '/e.tsv', 'w').write('pdb_code\treleased\tn_protein_residues\n9NEW\t2026-01-01\t1\n31AM\t2026-01-01\t1\n'
                                      '2W0F\t2005-01-01\t1\n1ABC\t2000-01-01\t300\n9OLD\t2020-01-01\t300\n7BIG\t2024-01-01\t9000\n')
        self.assertEqual(candidates(d + '/e.tsv', d, d)[0], ['9old', '1abc'])      # 7big waits for a later pass
        self.assertIn('6by2', json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'hold.json'))))

    def test_months(self):
        self.assertEqual(list(months('2026-12-26', '2027-02-03')),
                         ['2026-12-01..2026-12-31', '2027-01-01..2027-01-31', '2027-02-01..2027-02-28'])


if __name__ == '__main__':
    unittest.main()
