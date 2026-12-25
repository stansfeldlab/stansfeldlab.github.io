"""Compartment labels: which side is which in the system's own frame, and a sweep touches only its own entries."""
import unittest

from compartments import merge


def row(entry, flip, labels, lineage=('Eukaryota',), locations=('Cell membrane',), source='uniprot', reason=''):
    result = 'conflict' if flip else 'agree'
    return {'entry': entry, 'flip': flip, 'source': source, 'reason': reason, 'uniprot': {
        'chains': [{'accession': 'P1', 'domains': [{'label': n, 'expected_sign': s, 'result': result} for n, s in labels]}],
        'evidence': [{'uniprot': 'P1', 'lineage': list(lineage), 'locations': list(locations)}]}}


PM = [('Cytoplasmic', -1), ('Extracellular', 1)]


class MergeTest(unittest.TestCase):
    def test_names(self):
        self.assertEqual(merge([row('a', False, PM)], {})['a'], ['Cytoplasm', 'Extracellular', 'Plasma membrane'])
        self.assertEqual(merge([row('a', False, PM, ('Bacteria',))], {})['a'][2], 'Cell membrane')
        er = row('a', False, [('Cytoplasmic', -1), ('Lumenal', 1)], locations=['Endoplasmic reticulum membrane'])
        self.assertEqual(merge([er], {})['a'], ['Cytoplasm', 'ER lumen', 'ER membrane'])

    def test_turned_over(self):
        self.assertEqual(merge([row('a', True, PM)], {})['a'][:2], ['Extracellular', 'Cytoplasm'])

    def test_others_stay(self):
        site = {'b': ['Cytoplasm', '', ''], 'c': ['Cytoplasm', '', '']}
        out = merge([row('b', None, [], source=None, reason='error: timeout'), row('c', False, PM, source='rules')], site)
        self.assertEqual(out, {'b': ['Cytoplasm', '', '']})


if __name__ == '__main__':
    unittest.main()
