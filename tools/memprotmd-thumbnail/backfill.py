#!/usr/bin/env python3
"""Publish missing site thumbnails for a planned batch.

REPLACE=true draws and overwrites pictures that exist, for an entry whose system was replaced (the bucket's versioning
keeps the old picture).
"""

import json
import os
import re
import subprocess
import sys
from pathlib import Path

BUCKET = "memprotmd-data"
PREFIX = "databases/PDB/thumbs/"
PUBLIC_URL = f"https://{BUCKET}.s3.eu-north-1.amazonaws.com/"
# an Oxford storage ID, or s3:<entry ID> for a baseline entry drawn from its CCD2MD DPPC system (render.mjs), or
# ccd2md:<entry ID> for the same picture as <entry ID>-ccd2md-molstar.jpg
STORAGE_ID = re.compile(r"(?:[a-z0-9]{4}|pdb_[a-z0-9]{8}|(?:s3|ccd2md):pdb_[a-z0-9]{8})")


def names_for(storage_id):
    if not STORAGE_ID.fullmatch(storage_id):
        raise ValueError(f"Invalid storage ID: {storage_id}")
    own = "-ccd2md" if storage_id.startswith("ccd2md:") else ""
    return [f"{storage_id.split(':')[-1]}{own}-molstar.jpg"]


def existing_names(names):
    existing = set()
    for alias in sorted({name.removesuffix("-molstar.jpg").removesuffix(".jpg") for name in names}):
        result = subprocess.run(
            ["aws", "s3api", "list-objects-v2", "--bucket", BUCKET,
             "--prefix", PREFIX + alias, "--output", "json"],
            check=True, capture_output=True, text=True,
        )
        existing.update(item["Key"].removeprefix(PREFIX) for item in json.loads(result.stdout).get("Contents", []))
    return existing.intersection(names)


def publish_missing(storage_id, temp_dir, replace=False):
    names = names_for(storage_id)
    missing = set(names) if replace else set(names) - existing_names(names)
    if not missing:
        return 0

    image = Path(names[0])
    published = temp_dir / f"{storage_id.split(':')[-1]}-published.jpg"
    count = 0
    try:
        subprocess.run(["node", "render.mjs", storage_id], check=True)
        for name in names:
            if name not in missing:
                continue
            result = subprocess.run(
                ["aws", "s3api", "put-object", "--bucket", BUCKET,
                 "--key", PREFIX + name, "--body", str(image),
                 "--content-type", "image/jpeg"] + ([] if replace else ["--if-none-match", "*"]),
                capture_output=True, text=True,
            )
            if result.returncode:
                if "PreconditionFailed" in result.stderr and name in existing_names([name]):
                    print(f"Skipped {name}: already exists.", flush=True)
                    continue
                raise subprocess.CalledProcessError(result.returncode, result.args, result.stdout, result.stderr)
            subprocess.run(
                ["curl", "-fsS", "--retry", "3", PUBLIC_URL + PREFIX + name, "-o", str(published)],
                check=True,
            )
            subprocess.run(["cmp", str(image), str(published)], check=True)
            count += 1
    finally:
        image.unlink(missing_ok=True)
        published.unlink(missing_ok=True)
    return count


def main():
    storage_ids = os.environ["STORAGE_IDS"].split()
    if not storage_ids or any(not STORAGE_ID.fullmatch(value) for value in storage_ids):
        raise SystemExit("Invalid storage IDs in planned batch")

    replace = os.environ.get("REPLACE") == "true"
    succeeded = 0
    published = 0
    failed = []
    for storage_id in storage_ids:
        try:
            published += publish_missing(storage_id, Path(os.environ["RUNNER_TEMP"]), replace)
            succeeded += 1
        except (subprocess.CalledProcessError, OSError, ValueError, KeyError) as error:
            failed.append(storage_id)
            detail = error.stderr if isinstance(error, subprocess.CalledProcessError) and error.stderr else str(error)
            print(f"Failed {storage_id}: {detail}; continuing with this batch.", flush=True)

    batch = os.environ["BATCH_NUMBER"]
    what = "Thumbnails drawn again" if replace else "Missing thumbnails published"
    with open(os.environ["GITHUB_STEP_SUMMARY"], "a") as summary:
        summary.write(f"## Thumbnail batch {batch}\n\n")
        summary.write(f"- Entries checked: {succeeded} / {len(storage_ids)}\n")
        summary.write(f"- {what} and verified: {published}\n")
        if failed:
            summary.write(f"- Failed ({len(failed)}): {', '.join(failed)}\n")
    print(f"Batch {batch}: {succeeded} entries checked, {published} thumbnails published, {len(failed)} failed.")
    if failed:
        sys.exit(1)


if __name__ == "__main__":
    main()
