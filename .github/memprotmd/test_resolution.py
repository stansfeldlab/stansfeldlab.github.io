"""update.resolution_lookup on made-up RCSB answers. Run: python test_resolution.py"""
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
print('ok')
