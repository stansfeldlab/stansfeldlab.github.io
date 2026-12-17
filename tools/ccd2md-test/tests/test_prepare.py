"""Tests for prepare_ready.py: residues CG2AT-lite would read as one-residue chains are removed
(8ACW free lysine), while residues joined by a stretched bond (2X27) or numbered against the peptide
direction (1BY5 ferrichrome) stay.  Run: python -m pytest tools/ccd2md-test/tests"""
import json
import os
import subprocess
import sys

TOOLS = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def residue(serial, name, resid, n):
    """N, CA, C of one residue along x, N at n; C sits 2.4 A further on."""
    x, y, z = n
    out = []
    for i, (atom, dx) in enumerate((('N', 0.0), ('CA', 1.2), ('C', 2.4))):
        out.append('ATOM  %5d  %-3s %3s  %4d    %8.3f%8.3f%8.3f  1.00  0.00           %s'
                   % (serial + i, atom, name, resid, x + dx, y, z, atom[0]))
    return out


def build(spec):
    """spec: list of (name, gap): gap is the C-N distance from the previous residue's C to this N
    along x (None for a fresh start 30 A away in y). Residues are numbered from 1 in order."""
    lines, x, y = [], 0.0, 0.0
    for i, (name, gap) in enumerate(spec):
        if i:
            if gap is None:
                x, y = 0.0, y + 30.0
            else:
                x += 2.4 + gap
        lines += residue(len(lines) + 1, name, i + 1, (x, y, 0.0))
    return lines


def prepare(tmp, lines):
    src, dst, rep = (os.path.join(tmp, f) for f in ('ready.pdb', 'prep.pdb', 'prepare.json'))
    open(src, 'w').write('\n'.join(lines) + '\nEND\n')
    subprocess.run([sys.executable, '-I', os.path.join(TOOLS, 'prepare_ready.py'), src, dst, rep],
                   check=True, capture_output=True)
    resids = sorted({int(l[22:26]) for l in open(dst) if l.startswith('ATOM  ')})
    return json.load(open(rep)), resids


def test_free_amino_acid_is_removed(tmp_path):
    # 8ACW-like: a 4-residue chain, then a free lysine far away
    r, resids = prepare(str(tmp_path), build([('ALA', None), ('GLY', 1.33), ('LEU', 1.33), ('SER', 1.33),
                                             ('LYS', None)]))
    assert r['single_residues_removed'] == [{'resname': 'LYS', 'resid': '5', 'chain': ''}]
    assert resids == [1, 2, 3, 4] and r['residues'] == 4


def test_single_residue_between_missing_ones_is_removed(tmp_path):
    # a residue with gaps over 3.5 A either side (residues missing before and after it)
    r, resids = prepare(str(tmp_path), build([('ALA', None), ('GLY', 1.33), ('VAL', 6.0), ('LEU', 5.0),
                                             ('SER', 1.33)]))
    assert [x['resid'] for x in r['single_residues_removed']] == ['3']
    assert resids == [1, 2, 4, 5]
    assert [(g['after'], g['before']) for g in r['gaps']] == [('2', '4')]


def test_stretched_terminal_bond_is_kept(tmp_path):
    # 2X27-like: the last residue sits 2.47 A from the one before; CG2AT joins it, so it stays
    r, resids = prepare(str(tmp_path), build([('ALA', None), ('GLY', 1.33), ('ALA', 2.47)]))
    assert r['single_residues_removed'] == [] and resids == [1, 2, 3]


def test_reverse_numbered_peptide_is_kept(tmp_path):
    # 1BY5-like: three glycines whose peptide bonds run from each residue's C to the previous one's N
    lines = residue(1, 'ALA', 1, (0.0, 0.0, 0.0)) + residue(4, 'GLY', 2, (1.33 + 2.4, 0.0, 0.0))
    lines += residue(7, 'GLY', 3, (50.0, 0.0, 0.0))
    # residue 4's C lies 1.33 A from residue 3's N: put residue 4 before residue 3 in space
    lines += residue(10, 'GLY', 4, (50.0 - 1.33 - 2.4, 0.0, 0.0))
    lines += residue(13, 'GLY', 5, (50.0 - 2 * (1.33 + 2.4), 0.0, 0.0))
    r, resids = prepare(str(tmp_path), lines)
    assert r['single_residues_removed'] == [] and resids == [1, 2, 3, 4, 5]


def prepare_listed(tmp, lines, listed, entry='1abc'):
    lst = os.path.join(tmp, 'list.tsv')
    open(lst, 'w').write('# test\nid\tchain\tfrom\tto\tsequence\tentity\n' + ''.join('\t'.join(r) + '\n' for r in listed))
    src, dst, rep = (os.path.join(tmp, f) for f in ('ready.pdb', 'prep.pdb', 'prepare.json'))
    open(src, 'w').write('\n'.join(lines) + '\nEND\n')
    return subprocess.run([sys.executable, '-I', os.path.join(TOOLS, 'prepare_ready.py'), src, dst, rep, entry],
                          capture_output=True, text=True, env=dict(os.environ, PREPARE_REMOVE_LIST=lst)), dst, rep


def test_listed_entity_is_removed(tmp_path):
    # a 4-residue chain and a separate 3-residue peptide marked Remove
    lines = build([('ALA', None), ('GLY', 1.33), ('LEU', 1.33), ('SER', 1.33),
                   ('ALA', None), ('LEU', 1.33), ('ALA', 1.33)])
    r, dst, rep = prepare_listed(str(tmp_path), lines, [('1abc', '', '5', '7', 'ALA LEU ALA', 'ALA-LEU-ALA'),
                                                       ('2xyz', '', '1', '4', 'ALA GLY LEU SER', 'other entry')])
    assert r.returncode == 0, r.stderr
    rep = json.load(open(rep))
    assert rep['entities_removed'] == [{'chain': '', 'from': '5', 'to': '7', 'sequence': 'ALA LEU ALA',
                                        'entity': 'ALA-LEU-ALA'}]
    assert sorted({int(l[22:26]) for l in open(dst) if l.startswith('ATOM  ')}) == [1, 2, 3, 4]
    assert rep['residues'] == 4


def test_listed_entity_that_does_not_match_stops(tmp_path):
    # the input holds different residues at the listed numbers: never remove the wrong ones
    lines = build([('ALA', None), ('GLY', 1.33), ('LEU', 1.33), ('SER', 1.33)])
    r, _, _ = prepare_listed(str(tmp_path), lines, [('1abc', '', '3', '4', 'ALA ALA', 'peptide')])
    assert r.returncode != 0 and 'lists 3-4 as ALA ALA, the input has LEU SER there' in r.stderr
