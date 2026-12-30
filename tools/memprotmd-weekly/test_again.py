#!/usr/bin/env python3
"""python -m pytest tools/memprotmd-weekly/test_again.py"""
import csv
import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import again


def fetch(kind, name):
    if name.startswith('8tss'):
        raise OSError('no answer')
    return {'entry': {'struct': {'title': 'An  ATP\nsynthase'}},
            'assembly': {'rcsb_assembly_info': {'modeled_polymer_monomer_count': 5047}}}[kind]


def test_rows():
    r = again.row('21JT', fetch)
    assert (r['pdb'], r['barrel'], r['residues'], r['title']) == ('21jt', 0, 5047, 'An ATP synthase')
    assert again.row('1qd6:1', fetch)['barrel'] == 1
    assert again.row('8tss', fetch)['residues'] == again.LARGE       # a job of its own, to be safe
    for bad in ('21j', '1qd6:2', '1qd6;ls'):
        with pytest.raises(SystemExit):
            again.row(bad, fetch)


def test_files(tmp_path, monkeypatch):
    monkeypatch.setattr(again, 'row', lambda item: {**dict.fromkeys(again.FIELDS, ''), 'pdb': item})
    again.main(str(tmp_path), ['21jt', '21jt', '8tss'])
    assert [r['pdb'] for r in csv.DictReader(open(tmp_path / 'candidates.tsv'), delimiter='\t')] == ['21jt', '8tss']
    assert open(tmp_path / 'incomplete.tsv').read().split() == ['pdb', 'call', 'error']
