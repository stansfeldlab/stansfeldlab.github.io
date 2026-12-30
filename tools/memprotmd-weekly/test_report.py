#!/usr/bin/env python3
"""python -m pytest tools/memprotmd-weekly/test_report.py"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import report


def rows(*pairs):
    return [{'pdb': '%dabc' % (i + 1), 'decision': d, 'reason': r} for i, (d, r) in enumerate(pairs)]


def test_a_fault_of_the_pipeline_is_told_from_an_entry_that_fails():
    bad, good = ('failed', 'curved'), ('continue', '200 membrane residues')
    assert report.broken(rows(bad)) == ['1abc']
    assert report.broken(rows(bad, bad, good)) == ['1abc', '2abc']
    assert report.broken(rows(bad, good, good)) is None
    assert report.broken(rows(('failed', 'mempro: timeout (20 minutes, 900 residues)'), ('failed', 'held: 3000 residues, over 2000'))) is None
    assert report.broken([]) is None
