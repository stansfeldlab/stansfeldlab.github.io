"""Tests for snapshot.py: python3 -m unittest .github/memprotmd/test_snapshot.py (needs numpy, scipy, mdtraj)."""
import json
import math
import os
import re
import subprocess
import tempfile
import sys
import unittest

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lumen as L  # noqa: E402
import snapshot as S  # noqa: E402


def atom(name, res, n, x, y, z, chain=' '):
    return 'ATOM  %5d %-4s %-4s%s%4d    %8.3f%8.3f%8.3f  1.00  0.00' % (1, name if len(name) > 3 else ' ' + name, res, chain, n, x, y, z)


def system(water=False):
    """Two copies of one 30-residue helix (chain A twice), upright in a flat bilayer."""
    out, n = ['CRYST1  100.000  100.000  120.000  90.00  90.00  90.00'], 0
    for cx in (30, 60):
        for i in range(30):
            n += 1
            for name, r, a, dz in (('N', 1.55, -28, -0.9), ('CA', 2.3, 0, 0), ('C', 1.65, 27, 1.1), ('O', 1.95, 32, 2.3)):
                t = math.radians(100 * i + a)
                out.append(atom(name, 'LEU', n, cx + r * math.cos(t), 45 + r * math.sin(t), 38.5 + 1.5 * i + dz))
    for x in range(5, 100, 8):
        for y in range(5, 100, 8):
            if min(math.hypot(x - 30, y - 45), math.hypot(x - 60, y - 45)) < 6:
                continue
            for s in (1, -1):
                n += 1
                for name, h in (('N', 24), ('P', 20), ('C2', 16), ('C25', 10), ('C216', 3)):
                    out.append(atom(name, 'DPPC', n % 10000, x, y, 60 + s * h))
    if water:
        out += [atom('OW', 'SOL', 1, x, y, z) for x in range(2, 100, 4) for y in range(2, 100, 4) for z in (2, 30, 90, 118)]
    return '\n'.join(out)


NAMES = 'output_chain\toutput_resid\tauth_asym_id\tauth_seq_id\tpdbx_PDB_ins_code\n' + ''.join(
    '%d\t%d\tA\t%d\t\n' % (c, i, i - 2) for c in (0, 1) for i in range(30))


class T(unittest.TestCase):
    def test_runs(self):
        self.assertEqual(S.runs(['-2', '-1', '0', '1', '5', '6', '6A', '7']), '-2:1,5:6,6A,7')

    def test_table(self):
        o = S.table(system(), NAMES, system(True))
        self.assertEqual(o['order'], [[0, 0, 30, 1], [0, 0, 30, 2]])
        c = o['chains'][0]
        self.assertEqual((len(o['chains']), c['copies'], c['tm_alpha'], c['type'], c['num']), (1, 2, 1, 'membrane spanning', '-2:27'))
        self.assertEqual(o['th']['bulk_thickness'], 40)
        self.assertGreater(ord(c['tail'][15]), ord(c['tail'][0]))
        self.assertEqual(c['solvent'][15], 'A')           # no water in the middle of the membrane
        self.unpack(o)

    def test_a_curved_membrane_is_laid_flat(self):
        import numpy as np
        flat = S.table(system(), NAMES, system(True))
        for bend in ((0.01, 0.01), (-0.012, 0.0)):
            def shape(text):
                out = []
                for l in text.splitlines():
                    if l.startswith('ATOM'):
                        x, y, z = (float(l[a:a + 8]) for a in (30, 38, 46))
                        z = float(S.curved.surface(np.array([x - 45, y - 45]), z - 60, bend))
                        if not np.isfinite(z):
                            continue            # water beyond where the bent membrane reaches
                        l = l[:30] + '%8.3f%8.3f%8.3f' % (x - 45, y - 45, z) + l[54:]
                    out.append(l)
                return '\n'.join(out)
            got = S.table(shape(system()), NAMES, shape(system(True)), bend=bend)
            self.assertEqual(got['th'], flat['th'])
            for k in ('res', 'num', 'tm_alpha', 'type'):
                self.assertEqual(got['chains'][0][k], flat['chains'][0][k])
            self.assertNotIn('pore', got)

    def test_two_membranes_face_to_face(self):
        def move(text, turn, dz, chain):
            out = []
            for l in text.splitlines():
                if l.startswith('ATOM'):
                    x, y, z = (float(l[a:a + 8]) for a in (30, 38, 46))
                    y, z = (90 - y, 120 - z) if turn else (y, z)
                    l = l[:21] + chain + l[22:30] + '%8.3f%8.3f%8.3f' % (x, y, z + dz) + l[54:]
                out.append(l)
            return out
        def pair(water=False):
            a, b = (move(system(water), t, dz, c) for t, dz, c in ((False, 0, 'A'), (True, 80, 'B')))
            box = ['CRYST1  100.000  100.000  200.000  90.00  90.00  90.00']
            kind = lambda ls, p: [l for l in ls[1:] if (l[17:20] == 'LEU') == p]
            return '\n'.join(box + kind(a, True) + kind(b, True) + kind(a, False) + kind(b, False))
        one = S.table(system(), NAMES, system(True))
        rows = [l.split('\t') for l in NAMES.splitlines()]
        for name in ('A', 'B'):             # the copies share a name, or not
            two = '\n'.join(['\t'.join(rows[0])] + ['\t'.join(r) for r in rows[1:]] +
                             ['\t'.join([str(int(r[0]) + 2), r[1], name] + r[3:]) for r in rows[1:]]) + '\n'
            got = S.table(pair(), two, pair(True), double=True)
            self.assertEqual(got['th'], one['th'])
            self.assertNotIn('pore', got)
            for c in got['chains']:
                for k in ('res', 'num', 'ss', 'tm_alpha', 'type', 'upper', 'lower', 'tail'):
                    self.assertEqual(c[k], one['chains'][0][k], (name, c['id'], k))

    def test_channels(self):
        chain = lambda title, name='': {'title': title, 'entities': [{'chains': 'A', 'description': name}], 'sim_chains_meta': [{'chainID': 'A'}]}
        for yes in (chain('RyR2 in the closed state', 'Ryanodine receptor 2'), chain('NavAb', 'Voltage-gated sodium channel'), chain('OmpF porin')):
            self.assertTrue(S.is_channel(yes), yes)
        for no in (chain('GLP-1 receptor', 'G protein-coupled receptor'), chain('mGlu2', 'Metabotropic glutamate receptor 2'), chain('LAT1')):
            self.assertFalse(S.is_channel(no), no)

    def ring_of_helices(self, name, radius=11.0):
        """Ten upright helices of one residue round an open middle, z from the bilayer's centre."""
        prot, chain, k = [], [], np.arange(30)
        for h in range(10):
            a = 2 * math.pi * h / 10
            for i in k:
                at = []
                for atom, r, turn, dz in (('N', 1.55, -28, -0.9), ('CA', 2.3, 0, 0), ('C', 1.65, 27, 1.1), ('O', 1.95, 32, 2.3), ('CB', 3.3, 0, 0), ('CG', 4.6, 0, 0.5)):
                    t = math.radians(100 * i + turn) + a
                    at.append((atom, (radius * math.cos(a) + r * math.cos(t), radius * math.sin(a) + r * math.sin(t), 1.5 * i - 21.75 + dz)))
                prot.append((name(i) if callable(name) else name, at))
                chain.append(chr(65 + h))
        return prot, chain

    def test_plug_or_pore(self):
        greasy, chain = self.ring_of_helices('LEU')
        lipid = [(0, 'tail', 'C%d' % i, (0.0, 0.0, 1.0 * i - 8)) for i in range(16)] + [(1, 'tail', 'C%d' % i, (60.0, 0.0, 1.0 * i - 8)) for i in range(16)]
        found, held, fill = L.judge(greasy, lipid, 20.0, chain)
        middle = [f for f in found if np.hypot(*f['at']) < 3]
        self.assertEqual([(f['is'], f['lipids']) for f in middle], [('plug', 1)])
        self.assertEqual(held, set())
        self.assertTrue(fill)
        polar, chain = self.ring_of_helices('GLU')
        found, held, fill = L.judge(polar, lipid, 20.0, chain)
        self.assertEqual([f['is'] for f in found if np.hypot(*f['at']) < 3], ['pore'])
        self.assertEqual((held, fill), ({0}, []))
        # one polar ring in a greasy wall is enough to hold water
        gate, chain = self.ring_of_helices(lambda i: 'ASP' if 12 <= i <= 17 else 'LEU')
        self.assertEqual([f['is'] for f in L.judge(gate, lipid, 20.0, chain)[0] if np.hypot(*f['at']) < 3], ['pore'])

    def test_copies_run_together_are_told_apart(self):
        names = ['ALA', 'LEU', 'GLY', 'VAL', 'SER'] * 5 + ['TRP']
        ca = np.array([[0.0, 0, 3.8 * (i % 26)] for i in range(78)])
        self.assertEqual([len(u) for u in L.units(names * 3, ca, ['A'] * 78)], [26, 26, 26])

    def test_a_model_that_starts_late(self):
        cid = [c for c in 'ABCDEF' for _ in range(3)]
        same = {c: 'A' for c in 'ABCDEF'}
        self.assertEqual(S.first_modelled(cid, ['19', '20', '21'] * 6, same, set('ABCDEF')), 19)
        self.assertIsNone(S.first_modelled(cid, ['2', '3', '4'] * 6, same, set('ABCDEF')))

    def test_filters_by_the_membranes_shape(self):
        self.assertEqual([S.shape(m) for m in ({}, {'membrane': {'curvature': [0.01, 0.01]}}, {'membrane': {'curvature': [0, 0]}}, {'membrane': {'membranes': 2}})],
                         ['', 'curved', '', 'double'])
        files = {'s1/metadata.json': {'datasets': {S.BUILT: {'status': 'validated'}}}, 's1/' + S.BUILT + '/metadata.json': {'membrane': {'membranes': 2}},
                 's2/metadata.json': {'datasets': {S.BUILT: {'status': 'validated'}}}}
        keep, S.bucket_json = S.bucket_json, lambda name: files.get(name, {})
        try:
            with tempfile.TemporaryDirectory() as d:
                base = os.path.join(d, 'data', 'snapshot')
                os.makedirs(base)
                with open(os.path.join(d, 'data', 'index.json'), 'w') as f:
                    json.dump({'pdb': [['s1'], ['s2'], ['p1'], ['p2']]}, f)
                for p, o in (('p1', {'shape': 'curved'}), ('p2', {'pore': {'min': 2.0}})):
                    with open(os.path.join(base, p + '.json'), 'w') as f:
                        json.dump(o, f)
                S.write_filters(d, base, ['p1', 'p2'], {'p1': 1, 'p2': 1})
                with open(os.path.join(base, 'filters.json')) as f:
                    got = json.load(f)
        finally:
            S.bucket_json = keep
        self.assertEqual(got['shape'], {'curved': ['p1'], 'double': ['s1']})
        self.assertEqual((got['both'], got['pore']['wide']), (['s1', 's2'], ['p2']))

    def test_pictures_of_ccd2md_systems(self):
        shapes = {'double': ['simulated', 'waiting'], 'curved': ['bent', 'bent_simulated']}
        with tempfile.TemporaryDirectory() as d:
            here = os.getcwd()
            os.chdir(d)
            try:
                S.write_pictures(d, ['waiting', 'bent'], shapes, lambda p: p != 'bent')
                with open('ccd2md-pictures.json') as f:
                    self.assertEqual(json.load(f), {'simulated': [], 'waiting': []})
                with open('missing-pictures.txt') as f:
                    self.assertEqual(f.read(), 'ccd2md:bent\n')
            finally:
                os.chdir(here)

    def test_sides_of_two_membranes(self):
        self.assertEqual(S.sides()['pdb_00002zw3'], ['Cytoplasm', 'Extracellular', 'Cytoplasm'])
        self.assertEqual(S.sides()['pdb_00007vcf'][1], 'Intermembrane space')
        with open(S.DOUBLE) as f:         # every kind in the list has names
            self.assertEqual(len(S.sides()), sum(1 for l in f if l.strip() and l[0] != '#') - 1)

    def test_out_of_range(self):
        with self.assertRaises(ValueError):
            S.pack([500.0])

    def unpack(self, o):
        """The page reads back what was packed."""
        js = open(os.path.join(HERE, '..', '..', 'memprotmd', 'app.js'), encoding='utf-8').read()
        a, b = js.index('  var SNAP_COLS = ['), js.index('  function snapData(')
        o['chains'][0]['xyz'] = S.pack([1.5, -20.0, 0.0, None, None, None] + [-414.0, 413.9, 0.1] * 28)
        run = subprocess.run(['node', '-e', js[a:b] + ';console.log(JSON.stringify(snapUnpack(%s)))' % json.dumps(o['chains'][0])],
                             capture_output=True, text=True, check=True)
        rows = json.loads(run.stdout)
        self.assertEqual([rows[0][k] for k in ('resName', 'resSeq', 'x', 'y', 'z')], ['LEU', '-2', '1.5', '-20.0', '0.0'])
        self.assertEqual([rows[1][k] for k in 'xyz'], ['', '', ''])
        self.assertEqual([rows[29][k] for k in ('resSeq', 'x', 'y', 'z')], ['27', '-414.0', '413.9', '0.1'])
        self.assertEqual(rows[15]['group=Tail'], rows[15]['near_tails'])


if __name__ == '__main__':
    unittest.main()
