"""Prepare and reconcile the frozen full-PDB screen."""
import csv
import json
import os
import sys
from collections import Counter
from pathlib import Path

IDS = Path("holdings-2026-12-13.txt").read_text().split()
if len(IDS) != 264460 or IDS != sorted(set(IDS)):
    raise ValueError("Unexpected or duplicate PDB IDs")
BATCHES = [IDS[start:start + 500] for start in range(0, len(IDS), 500)]


def prepare():
    from replay_integral import SITE, download, external_reference_ids
    base = Path("references")
    base.mkdir(exist_ok=True)
    for name in ("index.json", "status.json"):
        (base / name).write_bytes(download(SITE + name))
    (base / "PDBTM.json").write_text(json.dumps(external_reference_ids("PDBTM")))
    with open(os.environ["GITHUB_OUTPUT"], "a") as output:
        for wave in range(3):
            print(f"wave{wave}={json.dumps(list(range(wave, len(BATCHES), 3)))}", file=output)


def merge():
    rows = {}
    problems = {}
    out = Path("summary")
    out.mkdir(exist_ok=True)
    for batch, expected in enumerate(BATCHES):
        directory = Path("parts") / f"pdb-{batch}"
        try:
            stats = json.loads((directory / "snapshot.json").read_text())
            with (directory / "entries.tsv").open() as handle:
                data = list(csv.DictReader(handle, delimiter="\t"))
            if [row["pdb"] for row in data] != expected:
                raise ValueError("Batch ID mismatch")
            for row in data:
                rows[row["pdb"]] = row
            if (stats["structure_errors"] or stats["uniprot_errors"] or
                    stats["remaining_unique_sequences"] or
                    stats["structural_span_checks"].get("DSSP unavailable")):
                problems[batch] = "Incomplete evidence"
        except (OSError, KeyError, ValueError) as error:
            problems[batch] = str(error)
    if rows:
        with (out / "entries.tsv").open("w") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(next(iter(rows.values()))), delimiter="\t")
            writer.writeheader()
            writer.writerows(rows.values())
    report = dict(expected=len(IDS), received=len(rows), incomplete_batches=problems,
                  calls=Counter(row["call"] for row in rows.values()))
    (out / "coverage.json").write_text(json.dumps(report, indent=2))
    if problems:
        raise SystemExit("Incomplete screen. See coverage.json")


if __name__ == "__main__":
    if sys.argv[1] == "prepare":
        prepare()
    elif sys.argv[1] == "merge":
        merge()
    elif sys.argv[1] == "batch":
        Path("results").mkdir(exist_ok=True)
        Path("results/ids.txt").write_text("\n".join(BATCHES[int(sys.argv[2])]) + "\n")
    else:
        raise SystemExit("Expected prepare, batch or merge")
