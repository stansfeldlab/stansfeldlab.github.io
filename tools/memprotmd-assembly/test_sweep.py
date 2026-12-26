import unittest
from sweep import expected, operators


def asm(i, ids, ops, details='author_defined_assembly'):
    return {'rcsb_id': i, 'pdbx_struct_assembly': {'details': details},
            'pdbx_struct_assembly_gen': [{'asym_id_list': ids, 'oper_expression': ops}]}


def ent(name, ids, kind='Protein'):
    return {'rcsb_polymer_entity': {'pdbx_description': name}, 'entity_poly': {'rcsb_entity_polymer_type': kind},
            'rcsb_polymer_entity_container_identifiers': {'asym_ids': ids}}


class T(unittest.TestCase):
    def test_operators(self):
        self.assertEqual([operators(x) for x in ('1', '1,2,3', '1-60', '(1-60)(61-88)', 'P')], [1, 3, 60, 1680, 1])

    def test_assembly_one_whatever_the_order(self):
        e = {'polymer_entities': [ent('Reaction centre', ['A', 'B', 'C', 'D'])],
             'assemblies': [asm('1PRC-2', ['A', 'B', 'C', 'D', 'E'], '1,2'), asm('1PRC-1', ['A', 'B', 'C', 'D', 'E'], '1')]}
        self.assertEqual(expected(e)[0], 4)

    def test_antibodies_and_dna_left_out(self):
        e = {'polymer_entities': [ent('ANTIBODY FAB heavy chain', ['A']), ent('KcsA', ['C']), ent('DNA', ['D'], 'DNA')],
             'assemblies': [asm('1K4C-1', ['A', 'C', 'D'], '1,2,3,4')]}
        self.assertEqual(expected(e)[0], 4)


if __name__ == '__main__':
    unittest.main()
