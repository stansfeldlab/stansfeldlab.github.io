import gzip
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from bulk_uniprot import build, resolve
from replay_integral import cached_many


class BulkTest(unittest.TestCase):
    def test_shared_and_local_cache(self):
        mapping = b"# release\n1abc\tA\tP1\n1abc\tB\tP1\n2abc\tA\tP2\n3abc\tC\tP3\n"
        feature = {"type": "Transmembrane", "evidences": [{"evidenceCode": "ECO:0000256"}]}
        rows = [{"primaryAccession": "P1", "sequence": {"value": "A"}},
                {"primaryAccession": "P2", "sequence": {"value": "M"}, "features": [feature]}]
        with tempfile.TemporaryDirectory() as d:
            cache = Path(d)
            with self.assertRaises(FileNotFoundError):
                resolve(set(), cache, cached_many, None, True)
            with patch("bulk_uniprot.fetch", side_effect=[gzip.compress(mapping),
                                                         json.dumps({"results": rows})]):
                build(["1ABC", "2ABC"], cache)
            calls = []
            for _ in range(2):
                hits, errors = resolve({"P1", "P2", "P3"}, cache, cached_many,
                                       lambda k: calls.append(k) or [], True)
                self.assertFalse(errors)
                self.assertEqual(hits, {"P1": [], "P2": [feature], "P3": []})
            self.assertEqual(calls, ["P3"])

    def test_ebi_unreachable(self):
        import subprocess
        from archive import IDS
        from bulk_uniprot import mapped_keys
        with patch("bulk_uniprot.fetch", side_effect=subprocess.CalledProcessError(7, "curl")):
            keys, source = mapped_keys(IDS)
            self.assertTrue(source.startswith("bundled"))
            self.assertEqual(keys, sorted(set(keys)))
            self.assertGreater(len(keys), 36948)
            with self.assertRaises(ValueError):
                mapped_keys(IDS[:-1])
