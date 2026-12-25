"""The patched question is answered by the input structure's sulphur distances."""
import difflib
import types
import unittest

import numpy as np

import patch_cg2at_disulphides as p

SEQ = 'MKTAYCAKQRQISFCVKSHWDEN'          # cysteines at 5 and 14


def chain(seq, sg, first=1):
    return {first + i: {i: {'coord': np.array(sg.get(i, (100. + i, 0, 0))), 'atom': 'SG' if c == 'C' else 'CA',
                            'res_type': 'CYS' if c == 'C' else 'ALA'}} for i, c in enumerate(seq)}


def ask(cg, raws, i=5, j=14):
    g = types.SimpleNamespace(seq_cg={'PROTEIN': {0: list(cg)}}, atomistic_protein_input_raw=dict(enumerate(r for _, r in raws)),
                              seq_at={'PROTEIN': dict(enumerate(list(s) for s, _ in raws))})
    ns = {'g_var': g, 'np': np, 'difflib': difflib}
    exec(p.PATCH, ns)
    return ns['ask_if_disulphide'](0, i, j)


class Disulphide(unittest.TestCase):
    def test_bonded(self):
        self.assertTrue(ask(SEQ, [(SEQ, chain(SEQ, {5: (0, 0, 0), 14: (2.03, 0, 0)}))]))

    def test_near_but_not_bonded(self):
        self.assertFalse(ask(SEQ, [(SEQ, chain(SEQ, {5: (0, 0, 0), 14: (3.6, 0, 0)}))]))

    def test_input_split_at_a_gap(self):
        a, b = SEQ[:10], SEQ[10:]
        self.assertTrue(ask(SEQ, [(a, chain(a, {5: (0, 0, 0)})), (b, chain(b, {4: (2.05, 0, 0)}, first=40))]))

    def test_not_in_the_input(self):
        with self.assertRaises(SystemExit):
            ask(SEQ, [('GGGGGGGGGG', chain('GGGGGGGGGG', {}))])


if __name__ == '__main__':
    unittest.main()
