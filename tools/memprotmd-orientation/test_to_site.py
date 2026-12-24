"""The manifest reaches the site file: UniProt decides, rules do not move a published picture, the rest is untouched."""
import json
import tempfile
import unittest
from pathlib import Path

from to_site import merge


SITE = {'about': 'a', 'flip': {'pdb_1': 'u'}, 'side_about': 'b', 'side': {'pdb_1': '+', 'pdb_9': '-'}}


def row(entry, flip, source, review=None, reason=''):
    return {'entry': entry, 'flip': flip, 'source': source, 'review': review, 'reason': reason}


class MergeTest(unittest.TestCase):
    def test_uniprot_flip_is_recorded_with_its_side(self):
        flip, side, c = merge([row('pdb_2', True, 'uniprot')], SITE)
        self.assertEqual(flip['pdb_2'], 'u')
        self.assertEqual(side['pdb_2'], '+')
        self.assertEqual(c['flip added'], 1)

    def test_a_rules_flip_does_not_turn_the_entry_over(self):
        flip, side, _ = merge([row('pdb_2', True, 'rules')], SITE)
        self.assertNotIn('pdb_2', flip)
        self.assertNotIn('pdb_2', side)

    def test_uniprot_keeps_the_pose_and_still_records_the_side(self):
        flip, side, _ = merge([row('pdb_2', False, 'uniprot')], SITE)
        self.assertNotIn('pdb_2', flip)
        self.assertEqual(side['pdb_2'], '-')

    def test_a_flagged_entry_gets_no_side(self):
        flip, side, _ = merge([row('pdb_2', True, 'uniprot', 'rules disagree')], SITE)
        self.assertEqual(flip['pdb_2'], 'u')
        self.assertNotIn('pdb_2', side)

    def test_entries_outside_the_manifest_are_left_alone(self):
        flip, side, _ = merge([row('pdb_2', False, 'rules')], SITE)
        self.assertEqual(flip['pdb_1'], 'u')
        self.assertEqual(side['pdb_9'], '-')

    def test_a_decision_that_went_away_is_removed(self):
        flip, side, c = merge([row('pdb_1', None, None)], SITE)
        self.assertNotIn('pdb_1', flip)
        self.assertNotIn('pdb_1', side)
        self.assertEqual((c['flip removed'], c['side removed']), (1, 1))

    def test_an_entry_that_could_not_be_read_keeps_its_decision(self):
        flip, side, _ = merge([row('pdb_1', None, None, reason='error: URLError: timed out')], SITE)
        self.assertEqual((flip['pdb_1'], side['pdb_1']), ('u', '+'))


if __name__ == '__main__':
    unittest.main()
