"""Offline tests for the baseline-entry fallback: orient.py reads the built system when there is no snapshot."""
import json
import unittest
import urllib.error
from unittest.mock import patch

import orient


SYSTEM = '\n'.join([
    'CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1           1',
    'ATOM      1 BB   LEU A   1      10.000  10.000  25.000  1.00  0.00            ',
    'ATOM      2 PO4  DPPC   2      20.000  20.000  19.000  1.00  0.00            ',
])
META = {'datasets': {'ccd2md/dppc': {'metadata': 'ccd2md/dppc/metadata.json'}}}
SYS_META = {'status': 'validated', 'viewer': {'path': 'web.pdb', 'lipids': ['DPPC']}}


def fake_fetch(url):
    if url.endswith('web_vis.pdb'):
        raise urllib.error.HTTPError(url, 404, 'Not Found', {}, None)
    if url.endswith('pdb_000010kl/metadata.json'):
        return json.dumps(META)
    if url.endswith('ccd2md/dppc/metadata.json'):
        return json.dumps(SYS_META)
    if url.endswith('ccd2md/dppc/web.pdb'):
        return SYSTEM
    raise AssertionError('unexpected URL ' + url)


class BuiltSystemTest(unittest.TestCase):
    def test_coarse_grained_beads_are_named_for_the_readers(self):
        with patch.object(orient, 'fetch_text', fake_fetch):
            text, url = orient.built_system('pdb_000010kl')
        self.assertIn(' P  ', text)         # the PO4 bead, as read_snapshot's phosphorus
        self.assertIn(' CA ', text)         # the BB bead, as the UniProt matching's backbone
        self.assertNotIn('PO4', text)
        self.assertNotIn(' BB ', text)
        self.assertTrue(url.endswith('ccd2md/dppc/web.pdb'))

    def test_the_system_is_read_as_a_snapshot_is(self):
        with patch.object(orient, 'fetch_text', fake_fetch):
            text, _ = orient.built_system('pdb_000010kl')
        box, protein, p_z = orient.read_snapshot(text)
        self.assertEqual(box, 100.0)
        self.assertEqual(len(protein), 1)
        self.assertEqual(list(p_z), [19.0])

    def test_an_unbuilt_entry_is_left_as_it_is(self):
        def no_system(url):
            if url.endswith('web_vis.pdb'):
                raise urllib.error.HTTPError(url, 404, 'Not Found', {}, None)
            return json.dumps({'datasets': {}})
        with patch.object(orient, 'fetch_text', no_system):
            r = orient.orient('memprotmd/data/entries/pdb_000010kl.json', 'x')
        self.assertIsNone(r['flip'])
        self.assertIn('no built system', r['reason'])


class LigandDomainTest(unittest.TestCase):
    def test_height_of_the_marked_domain(self):
        rec = {'P': {'features': [{'type': 'Domain', 'description': orient.LIGAND_DOMAIN + ' domain',
                                   'location': {'start': {'value': 10}, 'end': {'value': 12}}}]}, 'Q': {}}
        chains = [{'accession': 'P', 'depths': {9: 0.0, 10: -40.0, 11: -42.0, 12: -44.0, 13: 5.0}},
                  {'accession': 'Q', 'depths': {10: 99.0}}]
        self.assertEqual(orient.ligand_domain(chains, rec), (3, -42.0))


if __name__ == '__main__':
    unittest.main()
