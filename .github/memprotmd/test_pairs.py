import unittest

import pairs as P


def rec(r, line, dry=False):
    return {'channel': True, 'pore': {'min': r, 'line': line, 'dewet': {'dry': dry}}}


SEQ = 'MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ'
FULL = [(P.numbered([[0, 1]], SEQ), SEQ)]


def run(records, titles=None, seqs=None, copies=lambda p: 5):
    return P.pairs(records, titles or {}, {p: {'P1'} for p in records}, copies, lambda p: (seqs or {}).get(p, FULL))[0]


class Pairs(unittest.TestCase):
    a, b = rec(0.8, ['Phe 14']), rec(3.0, ['Ser 13'])

    def test_a_pair(self):
        self.assertEqual(run({'a': self.a, 'b': self.b}), [['P1', 'a', 'b']])

    def test_a_dry_pore_counts_as_closed(self):
        self.assertEqual(run({'a': rec(2.0, ['Phe 14'], True), 'b': rec(4.0, ['Ser 13'])}), [['P1', 'a', 'b']])
        self.assertEqual(run({'a': self.a, 'b': rec(3.0, ['Ser 13'], True)}), [])

    def test_a_gate_that_was_not_seen(self):
        gap = SEQ[:9] + '-' * 9 + SEQ[18:]
        self.assertEqual(run({'a': self.a, 'b': self.b}, seqs={'b': [(P.numbered([[0, 1], [18, 19]], gap), gap)]}), [])

    def test_a_missing_start(self):
        late = SEQ[10:]
        self.assertEqual(run({'a': self.a, 'b': self.b}, seqs={'b': [(P.numbered([[0, 11]], late), late)]}), [])

    def test_a_path_that_wanders(self):
        wide = rec(3.0, ['Ser 13'])
        wide['pore']['way'] = [[0, 0, z, 3.0] for z in range(9)] + [[12, 0, 9, 3.0]]
        self.assertEqual(run({'a': self.a, 'b': wide}), [])
        self.assertEqual(run({'a': self.a, 'b': rec(25.0, [])}), [])

    def test_a_mutated_gate_with_other_numbers(self):
        other = SEQ[:13] + 'A' + SEQ[14:]
        self.assertEqual(run({'a': self.a, 'b': self.b}, seqs={'b': [(P.numbered([[0, 1]], other), other)]}), [['P1', 'a', 'b']])

    def test_not_the_same_assembly(self):
        self.assertEqual(run({'a': self.a, 'b': self.b}, copies={'a': 6, 'b': 12}.get), [])

    def test_titles(self):
        self.assertEqual([P.says(t) for t in ('X in the open state', 'Apo X', 'X in a pre-open state', 'X')], [1, -1, 0, 0])
        self.assertEqual(run({'a': self.a, 'b': self.b}, {'b': 'X in the closed (desensitized) state'}), [])
        three = {'a': self.a, 'b': self.b, 'c': rec(2.5, ['Ser 13'])}
        self.assertEqual(run(three, {'c': 'X in the open state'}), [['P1', 'a', 'c']])


if __name__ == '__main__':
    unittest.main()
