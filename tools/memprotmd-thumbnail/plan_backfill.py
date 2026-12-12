#!/usr/bin/env python3
"""Build a bounded GitHub Actions matrix for existing MemProtMD entries."""

import json
import os
import re
import sys
from pathlib import Path

BATCH_SIZE = 40
ENTRY_ID = re.compile(r"^pdb_[0-9a-z]{8}$")
STORAGE_ID = re.compile(r"^(?:[a-z0-9]{4}|pdb_[a-z0-9]{8})$")


def plan(index, batch_size=BATCH_SIZE, published=()):
    if batch_size < 1:
        raise ValueError("Batch size must be positive")

    entries = index.get("pdb")
    short_files = index.get("shortFiles")
    if not isinstance(entries, list) or not entries:
        raise ValueError("Index must contain non-empty pdb entries")
    if not isinstance(short_files, str):
        raise ValueError("Index must contain shortFiles as a string")

    short_ids = set(short_files.split())
    storage_ids = []
    entry_ids = []
    for row in entries:
        if not isinstance(row, list) or not row or not isinstance(row[0], str) or not ENTRY_ID.fullmatch(row[0]):
            raise ValueError(f"Unexpected MemProtMD entry row: {row!r}")
        entry_ids.append(row[0])
    for entry in sorted(entry_ids):
        storage_id = entry[-4:] if entry.startswith("pdb_0000") and entry[-4:] in short_ids else entry
        if not STORAGE_ID.fullmatch(storage_id):
            raise ValueError(f"Unexpected storage ID for {entry}: {storage_id}")
        storage_ids.append(storage_id)

    if len(set(storage_ids)) != len(storage_ids):
        raise ValueError("MemProtMD entries map to duplicate storage IDs")

    storage_ids = [s for s in storage_ids if f"databases/PDB/thumbs/{s}-molstar.jpg" not in published]
    batches = [
        {
            "batch": start // batch_size + 1,
            "storage_ids": " ".join(storage_ids[start : start + batch_size]),
        }
        for start in range(0, len(storage_ids), batch_size)
    ]
    return {
        "entry_count": len(storage_ids),
        "batch_count": len(batches),
        "matrix": {"include": batches},
    }


def main():
    if len(sys.argv) != 3:
        raise SystemExit("Usage: plan_backfill.py <memprotmd-index.json> <listed-keys.json>")

    published = set(json.loads(Path(sys.argv[2]).read_text()))
    result = plan(json.loads(Path(sys.argv[1]).read_text()), published=published)
    outputs = {
        "entry_count": result["entry_count"],
        "batch_count": result["batch_count"],
        "matrix": json.dumps(result["matrix"], separators=(",", ":")),
    }
    github_output = os.environ.get("GITHUB_OUTPUT")
    if github_output:
        with open(github_output, "a") as output:
            for key, value in outputs.items():
                output.write(f"{key}={value}\n")
    else:
        for key, value in outputs.items():
            print(f"{key}={value}")


if __name__ == "__main__":
    main()
