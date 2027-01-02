"""groups.py on small records. Run: python test_groups.py"""
import json

import groups as g


def rec(places=(), kw=(), family=''):
    return {'keywords': [{'id': k} for k in kw],
            'comments': [{'commentType': 'SUBCELLULAR LOCATION', 'subcellularLocations': [{'location': {'value': p}} for p in places]},
                         {'commentType': 'SIMILARITY', 'texts': [{'value': family}]}]}


ompf = g.letters(rec(['Cell outer membrane'], ['KW-0998', 'KW-0626']))
lole = g.letters(rec(['Cell inner membrane'], ['KW-0997'], 'Belongs to the ABC-4 integral membrane protein family.'))
lpp = g.letters(rec(['Cell outer membrane'], ['KW-0998']))
cb1 = g.letters(rec(['Cell membrane', 'Mitochondrion outer membrane'], ['KW-0297', 'KW-1000']))
glua = g.letters(rec(['Cell membrane'], ['KW-0407'], 'Belongs to the glutamate-gated ion channel (TC 1.A.10.1) family.'))
toxin = g.letters(rec(['Secreted']))
assert (ompf, lole, lpp, cb1, glua, toxin) == ('O', 'IA', 'O', 'OMG', 'MCL', '')
assert g.groups_of('beta', [ompf]) == {'membrane_proteins', 'beta_barrel', 'outer_membrane_proteins'}
assert g.groups_of('alpha', [lole, lpp]) == {'membrane_proteins', 'alpha_helical', 'inner_membrane_proteins', 'abc_transporter'}
assert g.groups_of('alpha', [cb1]) == {'membrane_proteins', 'alpha_helical', 'gpcrs'}
assert g.groups_of('alpha', [glua]) == {'membrane_proteins', 'alpha_helical', 'ion_channels', 'ligand_gated_ion_channels'}
assert g.groups_of('beta', [toxin]) == {'membrane_proteins', 'beta_barrel'}
assert g.groups_of('alpha', [lpp]) == {'membrane_proteins', 'alpha_helical', 'outer_membrane_proteins'}
assert 'inner_membrane_proteins' in g.groups_of('alpha', ['IM'])                                # TmrAB
assert g.groups_of('alpha', ['IM'], True) == {'membrane_proteins', 'alpha_helical'}      # TauT: plasma membrane and mitochondria
assert g.groups_of('unclassified', [None]) == {'membrane_proteins'}
found = g.lookup({'P1', 'P2'}, lambda u: '{"results": [{"primaryAccession": "P9", "secondaryAccessions": ["P1"], "keywords": [{"id": "KW-0297"}]}]}')
assert found == {'P1': 'G'}
sert = {'primaryAccession': 'P31645', 'genes': [{'geneName': {'value': 'SLC6A4'}, 'synonyms': [{'value': 'HTT'}, {'value': 'SERT'}]}],
        'proteinDescription': {'recommendedName': {'fullName': {'value': 'Sodium-dependent serotonin transporter'}, 'shortNames': [{'value': 'SERT'}]},
                               'alternativeNames': [{'fullName': {'value': '5HT transporter'}}]}}
assert g.names_of(sert) == 'SLC6A4; HTT; SERT; Sodium-dependent serotonin transporter; 5HT transporter'
assert g.names_of({'proteinDescription': {'submissionNames': [{'fullName': {'value': 'Porin'}}]}}) == 'Porin'
assert g.names_of({}) == ''
assert g.lookup_names({'P31645', 'X1'}, lambda u: json.dumps({'results': [sert]})) == {'P31645': g.names_of(sert), 'X1': ''}
assert g.lookup_names({'P31645'}, lambda u: None) == {} == g.lookup_names({'P31645'}, lambda u: '{"results": []}')
print('ok')
