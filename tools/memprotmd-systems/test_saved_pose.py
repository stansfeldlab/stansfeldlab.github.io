"""saved_pose.py: the published files land where ccd2md -mpin/-mdin look, and a changed file is refused."""
import hashlib
import json
import os
import tempfile
import unittest

import saved_pose as sp

FILES = {'mempro': {'oriented.pdb': b'pose', 'info_rank_1.txt': b'info', 'martinize/protein.top': b'top', 'web.pdb': b'view'},
         'memprod': {'deformed.pdb': b'def', 'analysis/Energy.txt': b'e', 'Membrane_Data/a.npz': b'a', 'web.pdb': b'v'}}


def server(states=None, spoil=None):
    states = states or {}
    urls = {}
    base = sp.BUCKET + 'pdb_00001abc/'
    for d, files in FILES.items():
        urls[f'{base}{d}/metadata.json'] = json.dumps({'status': states.get(d, 'validated'), 'files': [
            {'path': p, 'bytes': len(b), 'sha256': hashlib.sha256(b).hexdigest()} for p, b in files.items()]}).encode()
        for p, b in files.items():
            urls[f'{base}{d}/{p}'] = b'xxxx' if p == spoil else b
    names = ('mempro', 'memprod', 'ccd2md/dppc', 'ccd2md/physiological')
    urls[base + 'metadata.json'] = json.dumps({'datasets': {
        n: {'status': states.get(n, 'pending' if 'physio' in n else 'validated')} for n in names}}).encode()
    return urls.__getitem__


class SavedPose(unittest.TestCase):
    def test_layout(self):
        with tempfile.TemporaryDirectory() as d:
            sp.pose('1abc', d, server())
            got = sorted(os.path.relpath(os.path.join(r, f), d) for r, _, fs in os.walk(d) for f in fs)
        self.assertEqual(got, ['Rank_1/Deformations/Deformations.pdb', 'Rank_1/Deformations/Energy.txt',
                               'Rank_1/Deformations/Membrane_Data/a.npz', 'Rank_1/info_rank_1.txt',
                               'Rank_1/oriented_rank_1.pdb', 'martinize/protein.top'])

    def test_changed_file(self):
        with tempfile.TemporaryDirectory() as d, self.assertRaises(SystemExit):
            sp.pose('1abc', d, server(spoil='oriented.pdb'))

    def test_status(self):
        self.assertEqual(sp.status('1abc', server()), {'ok': True, 'reason': '', 'physiological': 'pending'})
        self.assertFalse(sp.status('1abc', server({'ccd2md/dppc': 'failed'}))['ok'])


if __name__ == '__main__':
    unittest.main()
