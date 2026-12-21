import gzip
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from bulk_uniprot import build, obsolete, resolve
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
                hits, errors, retired = resolve({"P1", "P2", "P3"}, cache, cached_many,
                                                lambda k: calls.append(k) or [], True)
                self.assertFalse(errors)
                self.assertFalse(retired)
                self.assertEqual(hits, {"P1": [], "P2": [feature], "P3": []})
            self.assertEqual(calls, ["P3"])

    FEATURE = {"type": "Transmembrane", "location": {"start": {"value": 3}, "end": {"value": 20}}}

    @staticmethod
    def entries(active):
        dead = {"entryType": "Inactive", "extraAttributes": {"uniParcId": "UPI1"},
                "inactiveReason": {"inactiveReasonType": "DELETED",
                                   "deletedReason": "Deleted from sequence source (ENSEMBL)"}}
        live = {"sequence": {"value": "MA"}, "features": [BulkTest.FEATURE, {"type": "Domain"}]}
        xrefs = {"results": [{"database": "UniProtKB/TrEMBL", "id": "OLD", "active": False},
                             {"database": "EMBL", "id": "X1", "active": True}] +
                            [{"database": "UniProtKB/TrEMBL", "id": a, "active": True} for a in active]}
        pages = {"uniprotkb/OLD.json": dead, "uniparc/UPI1/databases": xrefs,
                 "uniprotkb/NEW.json": live}
        return lambda url: json.dumps(next(v for k, v in pages.items() if k in url)).encode()

    def test_obsolete_replaced_by_identical_sequence(self):
        value = obsolete("OLD", get=self.entries(["NEW"]))
        self.assertEqual(value["features"], [self.FEATURE])
        self.assertEqual(value["obsolete"]["replacement"], "NEW")
        self.assertEqual(value["obsolete"]["uniparc"], "UPI1")

    def test_obsolete_without_replacement_is_not_a_failure(self):
        value = obsolete("OLD", get=self.entries([]))
        self.assertEqual(value["features"], [])
        self.assertEqual(value["obsolete"]["replacement"], "")
        self.assertEqual(value["obsolete"]["reason"], "DELETED")

    def test_active_or_unparcelled_entry_stays_a_failure(self):
        self.assertIsNone(obsolete("P1", {"entryType": "UniProtKB unreviewed (TrEMBL)"}, get=None))
        self.assertIsNone(obsolete("P1", {"entryType": "Inactive"}, get=None))

    def test_build_and_resolve_obsolete(self):
        mapping = b"# release\n1abc\tA\tP1\n1abc\tB\tOLD\n"
        pages = self.entries(["NEW"])
        rows = {"results": [{"primaryAccession": "P1", "sequence": {"value": "A"}}]}
        def fetch(url):
            if "sifts" in url:
                return gzip.compress(mapping)
            if "search?" in url:
                return json.dumps(rows).encode()
            return pages(url)
        with tempfile.TemporaryDirectory() as d, patch("bulk_uniprot.fetch", side_effect=fetch), \
                patch("bulk_uniprot.time.sleep"):
            cache = Path(d)
            build(["1ABC"], cache)
            report = json.loads((cache / "uniprot-coverage.json").read_text())
            self.assertEqual((report["missing"], report["obsolete"], report["obsolete_replaced"]), ([], 1, 1))
            hits, errors, retired = resolve({"P1", "OLD"}, cache, cached_many, None, True)
            self.assertEqual((hits, errors), ({"P1": [], "OLD": [self.FEATURE]}, {}))
            self.assertEqual(retired["OLD"]["replacement"], "NEW")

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
