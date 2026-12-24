"""publish(): files go up side by side, but an entry's metadata.json only after everything else has succeeded."""
import tempfile
import threading
import unittest
from pathlib import Path
from unittest.mock import patch

import publish


def entry(d):
    e = Path(d) / 'pdb' / 'pdb_00001abc'
    for i in range(40):
        (e / 'ccd2md/dppc').mkdir(parents=True, exist_ok=True)
        (e / 'ccd2md/dppc' / f'f{i}.pdb').write_text('x')
    (e / 'ccd2md/dppc/metadata.json').write_text('{}')
    (e / 'metadata.json').write_text('{}')


class PublishTest(unittest.TestCase):
    def run_it(self, fail=None):
        order, lock = [], threading.Lock()

        def put(s3, key, path):
            if key.endswith(fail or '\0'):
                raise RuntimeError('upload failed')
            with lock:
                order.append(key)
            return 'uploaded'
        with tempfile.TemporaryDirectory() as d, patch.object(publish, 'put', put), \
                patch.object(publish, 'remote', lambda *a: None):
            entry(d)
            try:
                return order, publish.publish(None, Path(d), 'pdb_00001abc')
            except RuntimeError as e:
                return order, e

    def test_metadata_goes_last(self):
        order, result = self.run_it()
        self.assertEqual(order[-2:], ['pdb/pdb_00001abc/ccd2md/dppc/metadata.json', 'pdb/pdb_00001abc/metadata.json'])
        self.assertTrue(result.startswith('42 uploaded'))

    def test_a_failed_file_leaves_the_entry_unlisted(self):
        order, result = self.run_it('f7.pdb')
        self.assertIsInstance(result, RuntimeError)
        self.assertFalse([k for k in order if k.endswith('metadata.json')])


if __name__ == '__main__':
    unittest.main()
