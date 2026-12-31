import json
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from backfill import PREFIX, existing_names, names_for, publish_missing


class BackfillTest(unittest.TestCase):
    def test_names_use_the_site_storage_id(self):
        for storage_id in ("10nl", "pdb_000010nl", "pdb_12345678"):
            self.assertEqual(names_for(storage_id), [storage_id + "-molstar.jpg"])
        self.assertEqual(names_for("s3:pdb_000010nl"), ["pdb_000010nl-molstar.jpg"])
        self.assertEqual(names_for("ccd2md:pdb_000010nl"), ["pdb_000010nl-ccd2md-molstar.jpg"])
        with self.assertRaises(ValueError):
            names_for("../10nl")

    @patch("backfill.subprocess.run")
    def test_listing_matches_exact_names(self, run):
        run.return_value.stdout = json.dumps(
            {"Contents": [{"Key": PREFIX + "10nl.jpg"}, {"Key": PREFIX + "10nl-extra.jpg"}]}
        )
        self.assertEqual(existing_names(["10nl.jpg", "10nl-molstar.jpg"]), {"10nl.jpg"})

    @patch("backfill.subprocess.run")
    def test_all_existing_skips_render(self, run):
        run.return_value.stdout = json.dumps({"Contents": [{"Key": PREFIX + name} for name in names_for("10nl")]})
        with tempfile.TemporaryDirectory() as temp_dir:
            self.assertEqual(publish_missing("10nl", Path(temp_dir)), 0)
        self.assertTrue(all(call.args[0][:3] == ["aws", "s3api", "list-objects-v2"] for call in run.call_args_list))

    @patch("backfill.subprocess.run")
    def test_only_missing_names_are_published_conditionally(self, run):
        names = names_for("10nl")

        def command(args, **kwargs):
            if args[:3] == ["aws", "s3api", "list-objects-v2"]:
                return subprocess.CompletedProcess(args, 0, json.dumps({"Contents": [
                    {"Key": PREFIX + "10nl.jpg"},
                ]}), "")
            return subprocess.CompletedProcess(args, 0, "", "")

        run.side_effect = command
        with tempfile.TemporaryDirectory() as temp_dir:
            self.assertEqual(publish_missing("10nl", Path(temp_dir)), 1)
        calls = [call.args[0] for call in run.call_args_list]
        self.assertEqual(sum(call[:2] == ["node", "render.mjs"] for call in calls), 1)
        puts = [call for call in calls if call[:3] == ["aws", "s3api", "put-object"]]
        self.assertEqual([call[call.index("--key") + 1] for call in puts], [PREFIX + names[0]])
        self.assertTrue(all(call[call.index("--if-none-match") + 1] == "*" for call in puts))
        self.assertEqual(sum(call[0] == "cmp" for call in calls), 1)

    @patch("backfill.subprocess.run")
    def test_replace_overwrites_an_existing_picture(self, run):
        run.return_value = subprocess.CompletedProcess([], 0, "", "")
        with tempfile.TemporaryDirectory() as temp_dir:
            self.assertEqual(publish_missing("s3:pdb_000022mc", Path(temp_dir), replace=True), 1)
        puts = [c.args[0] for c in run.call_args_list if c.args[0][:3] == ["aws", "s3api", "put-object"]]
        self.assertEqual(len(puts), 1)
        self.assertIn(PREFIX + "pdb_000022mc-molstar.jpg", puts[0])
        self.assertNotIn("--if-none-match", puts[0])

    @patch("backfill.subprocess.run")
    def test_list_failure_does_not_render(self, run):
        run.side_effect = subprocess.CalledProcessError(1, ["aws"], stderr="Access denied")
        with tempfile.TemporaryDirectory() as temp_dir, self.assertRaises(subprocess.CalledProcessError):
            publish_missing("10nl", Path(temp_dir))
        self.assertEqual(run.call_count, 1)

    @patch("backfill.subprocess.run")
    def test_precondition_failure_skips_concurrently_created_object(self, run):
        name = "pdb_12345678-molstar.jpg"
        listings = iter([[], [name]])

        def command(args, **kwargs):
            if args[:3] == ["aws", "s3api", "list-objects-v2"]:
                return subprocess.CompletedProcess(args, 0, json.dumps({"Contents": [
                    {"Key": PREFIX + item} for item in next(listings)
                ]}), "")
            if args[:3] == ["aws", "s3api", "put-object"] and args[args.index("--key") + 1].endswith(name):
                return subprocess.CompletedProcess(args, 1, "", "PreconditionFailed")
            return subprocess.CompletedProcess(args, 0, "", "")

        run.side_effect = command
        with tempfile.TemporaryDirectory() as temp_dir:
            self.assertEqual(publish_missing("pdb_12345678", Path(temp_dir)), 0)


if __name__ == "__main__":
    unittest.main()
