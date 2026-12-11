import unittest

from plan_backfill import plan


class PlanBackfillTest(unittest.TestCase):
    def test_maps_short_and_extended_storage_ids(self):
        result = plan(
            {
                "mddb": {"pdb_00007aky": 1, "pdb_12345678": 1},
                "shortFiles": "7aky",
            }
        )

        self.assertEqual(result["entry_count"], 2)
        self.assertEqual(result["batch_count"], 1)
        self.assertEqual(
            result["matrix"]["include"][0]["storage_ids"],
            "7aky pdb_12345678",
        )

    def test_splits_entries_into_bounded_batches(self):
        entries = {f"pdb_{number:08x}": 1 for number in range(85)}
        result = plan({"mddb": entries, "shortFiles": ""}, batch_size=40)

        self.assertEqual(result["entry_count"], 85)
        self.assertEqual(result["batch_count"], 3)
        self.assertEqual(
            [len(batch["storage_ids"].split()) for batch in result["matrix"]["include"]],
            [40, 40, 5],
        )

    def test_rejects_invalid_entry_ids(self):
        with self.assertRaisesRegex(ValueError, "Unexpected MemProtMD entry ID"):
            plan({"mddb": {"not-an-entry": 1}, "shortFiles": ""})


if __name__ == "__main__":
    unittest.main()
