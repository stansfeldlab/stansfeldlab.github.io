from pathlib import Path
import json
import tempfile
import unittest
from layout import canonical, init, check, digest


class LayoutTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)
        self.cif = self.base / "test.cif"
        self.cif.write_text("data_22QE\n_entry.id 22QE\n")
        self.entry = init(self.base, "22qe", self.cif)

    def test_keys(self):
        self.assertEqual(canonical("22QE"), "pdb_000022qe")
        self.assertEqual(canonical("PDB_10000ABC"), "pdb_10000abc")
        with self.assertRaises(ValueError):
            canonical("../x")

    def test_existing(self):
        with self.assertRaises(FileExistsError):
            init(self.base, "pdb_000022qe")
        check(self.base, "22qe")

    def test_wrong_source(self):
        with self.assertRaises(ValueError):
            init(self.base, "29ab", self.cif)
        self.assertFalse((self.entry.parent / "pdb_000029ab").exists())

    def test_integrity(self):
        (self.entry / "input/22qe.cif").write_text("_entry.id 22QE\n")
        with self.assertRaises(ValueError):
            check(self.base, "22qe")

    def test_pending(self):
        init(self.base, "9xyz")
        check(self.base, "9XYZ")
        for name in ("dppc", "physiological"):
            meta = json.loads((self.entry / "ccd2md" / name / "metadata.json").read_text())
            self.assertEqual(meta["planned_inputs"], ["mempro", "memprod"])
            self.assertEqual(meta["files"], [])

    def test_unassigned(self):
        name = "ccd2md/physiological"
        ref = self.entry / "metadata.json"
        root = json.loads(ref.read_text())
        root["datasets"][name]["status"] = "validated"
        ref.write_text(json.dumps(root))
        target = self.entry / name / "structure.pdb"
        target.write_text("test fixture")
        path = target.parent / "metadata.json"
        meta = json.loads(path.read_text())
        meta.update(status="validated", validation="passed", software={"test": "1"},
                    files=[{"path": target.name, **digest(target)}])
        path.write_text(json.dumps(meta))
        with self.assertRaisesRegex(ValueError, "physiological assignment"):
            check(self.base, "22qe")
