"""Regression tests for the output checks, from the shapes that failed the 2026-12-16 calibration run:
symmetry copies and large homo-oligomers (author numbering), chains reordered by CCD2MD (sequence),
and a segment bonded across missing residues (8Q0G).  Run: python -m pytest tools/ccd2md-test/tests"""
import json
import math
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.dirname(HERE)
sys.path.insert(0, TOOLS)
import verify_output  # noqa: E402

SEQ = ['ALA', 'GLY', 'LEU', 'SER', 'VAL', 'THR', 'ILE', 'LYS']


def helix(n, shift=(0.0, 0.0, 0.0), turn=0.0):
    """CA, N and C positions along a rough helix, rotated about z by turn and shifted."""
    out = []
    for i in range(n):
        a = i * 100 * math.pi / 180
        x, y, z = 2.3 * math.cos(a), 2.3 * math.sin(a), 1.5 * i
        x, y = x * math.cos(turn) - y * math.sin(turn), x * math.sin(turn) + y * math.cos(turn)
        out.append((x + shift[0], y + shift[1], z + shift[2]))
    return out


def pdb_lines(chains):
    """chains: list of (chain_id, start_resid, names, CA positions, break_after) -> ATOM lines.
    C sits 40% of the way to the next CA and N 40% of the way back to the previous one, so
    consecutive residues are bonded (C-N about 0.8 A); after an index in break_after the rest of
    the chain moves 10 A away, leaving no bond."""
    lines, serial = [], 1
    for cid, start, names, cas, breaks in chains:
        pts, dz = [], 0.0
        for i, ca in enumerate(cas):
            pts.append((ca[0], ca[1], ca[2] + dz))
            if i in breaks:
                dz += 10.0
        for i, (name, ca) in enumerate(zip(names, pts)):
            nxt = pts[i + 1] if i + 1 < len(pts) else tuple(2 * c - p for c, p in zip(ca, pts[i - 1]))
            prv = pts[i - 1] if i else tuple(2 * c - q for c, q in zip(ca, pts[1]))
            atoms = (('N', tuple(c + 0.4 * (p - c) for c, p in zip(ca, prv))), ('CA', ca),
                     ('C', tuple(c + 0.4 * (q - c) for c, q in zip(ca, nxt))))
            for atom, xyz in atoms:
                lines.append('ATOM  %5d  %-3s %3s %1s%4d    %8.3f%8.3f%8.3f  1.00  0.00           %s'
                             % (serial, atom, name, cid, start + i, *xyz, atom[0]))
                serial += 1
    return lines


def write(path, lines):
    open(path, 'w').write('\n'.join(lines) + '\nEND\n')


def cif(path, chains):
    """Minimal mmCIF atom_site: chains is a list of (auth_asym_id, names, CA positions)."""
    rows = ['data_TEST', 'loop_'] + ['_atom_site.' + k for k in (
        'group_PDB', 'id', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_seq_id',
        'auth_asym_id', 'auth_seq_id', 'pdbx_PDB_ins_code', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'pdbx_PDB_model_num')]
    n = 1
    for cid, names, cas in chains:
        for i, (name, ca) in enumerate(zip(names, cas)):
            rows.append('ATOM %d CA %s %s %d %s %d ? %.3f %.3f %.3f 1' % (n, name, cid, i + 1, cid, 101 + i, *ca))
            n += 1
    open(path, 'w').write('\n'.join(rows) + '\n')


def run_map(tmp, final_chains, dep_chains):
    final, dep = os.path.join(tmp, 'final.pdb'), os.path.join(tmp, 'dep.cif')
    write(final, pdb_lines(final_chains))
    cif(dep, dep_chains)
    out = os.path.join(tmp, 'map.json')
    subprocess.run([sys.executable, '-I', os.path.join(TOOLS, 'map_author_numbering.py'), final, dep,
                    os.path.join(tmp, 'map.tsv'), os.path.join(tmp, 'author.pdb'), out],
                   check=True, capture_output=True)
    return json.load(open(out))


def test_symmetry_copies_map(tmp_path):
    # 1HXU-like: the entry deposits one chain; the assembly has three copies of it
    seq = SEQ * 3
    copies = [('A', 1, seq, helix(len(seq), (20 * k, 0, 0), k * 2.1), ()) for k in range(3)]
    r = run_map(str(tmp_path), copies, [('A', seq, helix(len(seq)))])
    assert r['all_mapped'] and r['matched'] == 'per chain' and r['symmetry_copies'] == 2
    assert all(c['from'] == '101' and c['auth_asym_id'] == 'A' for c in r['chains'])


def test_distinct_chains_still_map_jointly(tmp_path):
    a, b = SEQ * 2, list(reversed(SEQ)) * 2
    r = run_map(str(tmp_path), [('A', 1, a, helix(len(a)), ()), ('B', 1, b, helix(len(b), (20, 0, 0)), ())],
                [('A', a, helix(len(a))), ('B', b, helix(len(b), (20, 0, 0)))])
    assert r['all_mapped'] and r['matched'] == 'jointly' and r['symmetry_copies'] == 0


def test_large_homo_oligomer_maps(tmp_path):
    # 6W6M-like: 14 identical deposited chains, more joint assignments than are tried
    seq = SEQ * 2
    pos = [helix(len(seq), (25 * math.cos(k * 2 * math.pi / 14), 25 * math.sin(k * 2 * math.pi / 14), 0), k * 0.45)
           for k in range(14)]
    r = run_map(str(tmp_path), [('A', 1, seq, p, ()) for p in pos], [(chr(65 + k), seq, p) for k, p in enumerate(pos)])
    assert r['all_mapped'] and r['symmetry_copies'] == 0 and r['ca_rmsd_after_superposition'] < 0.01


def test_reordered_chains_are_the_same_protein(tmp_path):
    a, b = SEQ, list(reversed(SEQ))
    pin, pout = str(tmp_path / 'in.pdb'), str(tmp_path / 'out.pdb')
    write(pin, pdb_lines([(' ', 1, a, helix(8), ()), (' ', 9, b, helix(8, (20, 0, 0)), ())]))
    write(pout, pdb_lines([('A', 1, b, helix(8, (20, 0, 0)), ()), ('B', 1, a, helix(8), ())]))
    assert verify_output.segments(pin) == verify_output.segments(pout)
    assert verify_output.sequence(pin) != verify_output.sequence(pout)


def test_segment_bonded_across_a_gap_is_caught(tmp_path):
    # 8Q0G-like: the input has a break after residue 3; the output bonds straight through it
    pin, pout = str(tmp_path / 'in.pdb'), str(tmp_path / 'out.pdb')
    write(pin, pdb_lines([(' ', 1, SEQ, helix(8), (3,))]))
    write(pout, pdb_lines([('A', 1, SEQ, helix(8), ())]))
    sin, sout = verify_output.segments(pin), verify_output.segments(pout)
    assert sum(sin.values()) == 2 and sum(sout.values()) == 1 and sin != sout


def test_chain_too_short_to_fit_is_not_mapped(tmp_path):
    # a two-residue symmetry copy has too few CA atoms to superpose: reported unmapped, not guessed
    seq = SEQ * 2
    r = run_map(str(tmp_path), [('A', 1, seq, helix(len(seq)), ()), ('B', 1, seq[:2], helix(2, (20, 0, 0)), ())],
                [('A', seq, helix(len(seq)))])
    assert not r['all_mapped'] and r['chains'][1]['mapped'] is False
    assert r['chains'][0]['mapped'] and r['ca_rmsd_after_superposition'] < 0.01


def test_quoted_value_that_looks_like_a_tag(tmp_path):
    # revision history lists item names as quoted values ('_atom_site.occupancy'); they are data, not tags
    sys.path.insert(0, TOOLS)
    from map_author_numbering import categories
    p = tmp_path / 'q.cif'
    p.write_text("data_T\nloop_\n_entity.id\n_entity.type\n1 polymer\n2 water\n"
                 "loop_\n_audit.ordinal\n_audit.item\n1 '_atom_site.occupancy'\n2 '_entity.type'\n"
                 "loop_\n_atom_site.id\n_atom_site.type_symbol\n1 N\n2 C\n")
    c = categories(str(p), ['entity', 'audit', 'atom_site'])
    assert c['entity'] == [{'id': '1', 'type': 'polymer'}, {'id': '2', 'type': 'water'}]
    assert [r['item'] for r in c['audit']] == ['_atom_site.occupancy', '_entity.type']
    assert c['atom_site'] == [{'id': '1', 'type_symbol': 'N'}, {'id': '2', 'type_symbol': 'C'}]


def test_two_residue_piece_placed_by_its_neighbour(tmp_path):
    # 6ZY2-like: the assembly has two copies of a deposited chain; each copy is a 12-residue piece and a
    # 2-residue piece (residues 15-16, after missing 13-14). Too short to superpose, the 2-residue pieces
    # are placed with the fit of the nearest chain, each to its own copy's numbering
    seq = SEQ * 2
    dep = helix(len(seq))
    out = []
    for k, shift in enumerate(((0, 0, 0), (30, 0, 0))):
        pos = helix(len(seq), shift, k * 1.3)
        out.append(('A', 1, seq[:12], pos[:12], ()))
        out.append(('A', 20, seq[14:], pos[14:], ()))
    r = run_map(str(tmp_path), out, [('A', seq, dep)])
    assert r['all_mapped'] and r['matched'] == 'per chain'
    short = [c for c in r['chains'] if c['residues'] == 2]
    assert len(short) == 2 and all(c['from'] == '115' and c['to'] == '116' and 'placed_by_chain' in c for c in short)
    assert all(c['ca_rmsd'] < 0.01 for c in short)


def test_short_piece_moved_but_unambiguous_is_placed(tmp_path):
    # the 2-residue piece shifted 3 A during the build (as 6ZY2's Pro-Thr did): still placed, shift reported
    seq = SEQ * 2
    out = []
    for k, shift in enumerate(((0, 0, 0), (30, 0, 0))):
        pos = helix(len(seq), shift, k * 1.3)
        moved = [tuple(c + d for c, d in zip(p, (3.0 * math.cos(k * 1.3), 3.0 * math.sin(k * 1.3), 0)))
                 for p in pos[14:]]
        out.append(('A', 1, seq[:12], pos[:12], ()))
        out.append(('A', 20, seq[14:], moved, ()))
    r = run_map(str(tmp_path), out, [('A', seq, helix(len(seq)))])
    short = [c for c in r['chains'] if c['residues'] == 2]
    assert r['all_mapped'] and all(c['from'] == '115' and 2.9 < c['ca_rmsd'] < 3.1 for c in short)


def test_cg2at_without_final_structure_is_recorded_as_a_failure(tmp_path):
    """Pilot run, 2ZLD and five other entries: CG2AT stopped before writing final_cg2at_aligned.pdb and left a
    structure_quality.dat row with no aligned value. The check must record the failure, not crash."""
    wd = tmp_path
    (wd / 'prepare.json').write_text(json.dumps({'residues': 10, 'known_cg2at_mismatch': False}))
    (wd / 'exit.status').write_text('1\n')
    (wd / 'trial.log').write_text("FileNotFoundError: [Errno 2] No such file or directory: "
                                  "'2zld_CG2AT/FINAL/final_cg2at_aligned.pdb'\n")
    final = wd / '2zld_CG2AT' / 'FINAL'
    final.mkdir(parents=True)
    (final / 'structure_quality.dat').write_text('   chain   de novo   aligned\n   0   1.234\n   1   0.987   0.654\n')
    out = wd / 'result.json'
    verify_output.main('2zld', str(wd), str(out))
    r = json.load(open(out))
    assert r['outcome'] == 'fail'
    assert 'no final system' in r['problems'] and 'exit 1' in r['problems']
    assert r['bb_rmsd'] == [{'chain': '0', 'de_novo': 1.234, 'aligned': None},
                            {'chain': '1', 'de_novo': 0.987, 'aligned': 0.654}]
