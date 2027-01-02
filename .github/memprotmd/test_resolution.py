"""update.resolution_lookup and rcsb_lookup on made-up RCSB answers. Run: python test_resolution.py"""
import json

import update as u


def rcsb(known, seen=None):
    def fetch(url, data):
        ids = json.loads(data)['variables']['ids']
        if seen is not None:
            seen.extend(ids)
        return json.dumps({'data': {'entries': [{'rcsb_id': i, 'rcsb_entry_info': {'resolution_combined': known[i]}} for i in ids if i in known]}})
    return fetch


def fails(url, data):
    raise RuntimeError('no answer')


seen = []
got = u.resolution_lookup(['6peq', 'pdb_000010ac', '2lx0', '1zzz'], rcsb({'6PEQ': [2.97], '10AC': [3.1, 3.4], '2LX0': None}, seen))
assert got == {'6peq': 2.97, 'pdb_000010ac': 3.1, '2lx0': 0, '1zzz': 0}, got
assert seen == ['6PEQ', '10AC', '2LX0', '1ZZZ']                                     # extended IDs are asked for by their code
assert u.resolution_lookup(['2lx0'], rcsb({'2LX0': None})) == {'2lx0': 0}            # NMR: not asked for again
assert u.resolution_lookup(['6peq'], fails) == {}                                    # asked for again on the next run
assert u.resolution_lookup(['6peq'], lambda url, data: '{"errors": [{}], "data": null}') == {}
assert u.resolution_lookup(['6peq'], lambda url, data: None) == {}
many = ['%d%03d' % (1 + i // 1000, i % 1000) for i in range(450)]
assert len(u.resolution_lookup(many, rcsb({m: [3.0] for m in many}))) == 450
assert u.short_id('PDB_000010ac') == '10ac' and u.short_id('6PEQ') == '6peq' and u.short_id('pdb_0001a1a1') == 'pdb_0001a1a1'

# organisms, proteins and Pfam: an entry under its extended ID gets them too, from its membrane chains only
asked = []


def entry(url, data):
    asked.extend(json.loads(data)['variables']['ids'])
    return json.dumps({'data': {'entries': [{'rcsb_id': '10AC', 'polymer_entities': [
        {'rcsb_polymer_entity_container_identifiers': {'auth_asym_ids': ['A']}, 'uniprots': [{'rcsb_id': 'P80672', 'rcsb_uniprot_protein': {'name': {'value': 'PorA'}}}],
         'rcsb_entity_source_organism': [{'scientific_name': 'Campylobacter jejuni', 'ncbi_taxonomy_id': 197, 'taxonomy_lineage': [{'name': 'Bacteria'}]}],
         'rcsb_polymer_entity_annotation': [{'annotation_id': 'PF05538', 'type': 'Pfam', 'name': 'Campylo_MOMP'}]},
        {'rcsb_polymer_entity_container_identifiers': {'auth_asym_ids': ['H']}, 'rcsb_entity_source_organism': [{'scientific_name': 'Mus musculus'}]}]}]}})


refs = {'pdb_000010ac': {'sim_chains_meta': [{'chainID': 'A', 'tm': 'membrane spanning'}]}}
got = u.rcsb_lookup(refs, ['pdb_000010ac', '4p6v'], entry)
assert asked == ['10AC', '4P6V'] and set(got) == {'pdb_000010ac', '4p6v'}
assert got['pdb_000010ac'] == {'o': [['Campylobacter jejuni', 197, 'Bacteria']], 'u': {'P80672': 'PorA'}, 'um': ['P80672'], 'pf': {'PF05538': 'Campylo_MOMP'}}
assert got['4p6v'] == {'o': [], 'u': {}, 'um': [], 'pf': {}}
print('ok')
