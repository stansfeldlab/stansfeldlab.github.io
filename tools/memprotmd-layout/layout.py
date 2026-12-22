"""Create or verify a local mirror of the PDB-first MemProtMD layout."""
import argparse
import hashlib
import json
from pathlib import Path
import re

DATASETS = {
    "mempro": ("oriented.pdb", ["input"], []),
    "memprod": ("deformed.pdb", ["mempro"], ["analysis", "Membrane_Data"]),
    "memprotmd/dppc": ("structure.pdb", ["input"], ["contacts", "analysis"]),
    "ccd2md/dppc": ("structure.pdb", ["mempro", "memprod"], ["topology", "parameters"]),
    "ccd2md/physiological": ("structure.pdb", ["mempro", "memprod"], ["topology", "parameters"]),
}


def canonical(value):
    key = value.lower()
    if re.fullmatch("[1-9][a-z0-9]{3}", key):
        return "pdb_0000" + key
    if not re.fullmatch("pdb_[a-z0-9]{8}", key):
        raise ValueError("Invalid PDB identifier: " + value)
    return key


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1048576), b""):
            sha.update(block)
    return {"bytes": path.stat().st_size, "sha256": sha.hexdigest()}


def documents(key, raw):
    short = key[8:] if re.fullmatch("pdb_0000[1-9][a-z0-9]{3}", key) else key
    root = {"schema_version": 1, "pdb_id": key, "prefix": f"pdb/{key}/",
            "input": {"path": f"input/{short}.cif", "status": "pending"},
            "datasets": {}}
    if raw is not None:
        if not re.search(rb"(?im)^_entry\.id\s+['\"]?" + re.escape(short.encode()) +
                         rb"['\"]?\s*$", raw):
            raise ValueError("CIF _entry.id does not match " + key)
        root["input"].update(status="staged", bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())
    docs = {"metadata.json": root}
    for name, (model, upstream, _) in DATASETS.items():
        rel = name + "/metadata.json"
        root["datasets"][name] = {"metadata": rel, "status": "pending"}
        docs[rel] = {"schema_version": 1, "pdb_id": key, "dataset": name,
                     "status": "pending", "coordinate_target": model,
                     "planned_inputs": upstream, "software": {}, "files": [],
                     "validation": "pending"}
        if "/" in name:
            docs[rel]["membrane"] = {"preset": "dppc" if name.endswith("/dppc") else None,
                                     "leaflets": {}, "localisation_evidence": []}
    return docs


def init(base, value, source=None):
    key = canonical(value)
    raw = source.read_bytes() if source else None
    docs = documents(key, raw)
    entry = base / "pdb" / key
    entry.mkdir(parents=True, exist_ok=False)
    (entry / "input").mkdir()
    for name, (_, _, dirs) in DATASETS.items():
        (entry / name).mkdir(parents=True)
        for sub in dirs:
            (entry / name / sub).mkdir()
    if source:
        with (entry / docs["metadata.json"]["input"]["path"]).open("xb") as f:
            f.write(raw)
    for rel, doc in docs.items():
        with (entry / rel).open("x") as f:
            json.dump(doc, f, indent=2)
            f.write("\n")
    return entry


def check(base, value):
    """Check staging structure and integrity, never certify simulation quality."""
    key = canonical(value)
    entry = base / "pdb" / key
    def require(ok, message):
        if not ok:
            raise ValueError(f"{key}: {message}")
    require(not entry.is_symlink() and not any(p.is_symlink() for p in entry.rglob("*")), "symlink")
    root = json.loads((entry / "metadata.json").read_text())
    expected = documents(key, None)["metadata.json"]
    for field in ("schema_version", "pdb_id", "prefix"):
        require(root[field] == expected[field], field)
    require(set(root["datasets"]) == set(DATASETS), "dataset set")
    require(root["input"]["path"] == expected["input"]["path"], "input path")
    source = entry / root["input"]["path"]
    # folders are not objects in S3 (and artifacts drop empty ones): a folder is required only once it holds files
    if source.exists():
        require(root["input"] == documents(key, source.read_bytes())["metadata.json"]["input"], "source integrity")
    else:
        require(root["input"] == expected["input"], "missing input")
    for name in DATASETS:
        ref = root["datasets"][name]
        require(ref["metadata"] == name + "/metadata.json", name)
        meta = json.loads((entry / ref["metadata"]).read_text())
        require(meta["status"] == ref["status"], name)
        check_dataset(entry, key, name, meta, source.exists())
    return entry


def check_dataset(entry, key, name, meta, have_source):
    """Check one dataset's metadata and files under ENTRY/NAME (also used alone, to add a dataset to a published entry)."""
    def require(ok, message):
        if not ok:
            raise ValueError(f"{key}: {message}")
    model, upstream, dirs = DATASETS[name]
    require(meta["schema_version"] == 1 and meta["pdb_id"] == key and meta["dataset"] == name, name)
    require(meta["planned_inputs"] == upstream and meta["coordinate_target"] == model, name)
    # a staged or validated dataset has all its folders; a failed one may keep only the records of its build
    require(meta["status"] not in ("staged", "validated") or not meta["files"]
            or all((entry / name / sub).is_dir() for sub in dirs), name)
    require(meta["status"] in ("pending", "failed", "staged", "validated"), name)
    paths = set()
    for item in meta["files"]:
        rel = item["path"]
        require(rel not in paths and re.fullmatch(r"[A-Za-z0-9_.-]+(?:/[A-Za-z0-9_.-]+)*", rel)
                and not {".", ".."}.intersection(rel.split("/")), "invalid file path")
        paths.add(rel)
        require(item == {"path": rel, **digest(entry / name / rel)} and item["bytes"] > 0, rel)
    if meta["status"] == "validated":
        require(model in paths and meta["validation"] == "passed" and meta["software"], name)
        require(have_source, "missing experimental input")
        if name == "ccd2md/physiological":
            m = meta["membrane"]
            require(m["preset"] and m["leaflets"] and m["localisation_evidence"], "physiological assignment")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["init", "check"])
    parser.add_argument("id")
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--cif", type=Path)
    args = parser.parse_args()
    if args.action == "init":
        init(args.root, args.id, args.cif)
    elif args.cif:
        parser.error("--cif is only used by init")
    print(check(args.root, args.id))
