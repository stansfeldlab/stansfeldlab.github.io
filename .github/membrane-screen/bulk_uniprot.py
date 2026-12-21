"""Build one shared feature index and look up only worker cache misses."""
import gzip
import hashlib
from pathlib import Path
import json
import subprocess
import time
from urllib.parse import urlencode

SIFTS = "https://ftp.ebi.ac.uk/pub/databases/msd/sifts/flatfiles/tsv/pdb_chain_uniprot.tsv.gz"
INDEX = "uniprot-features.json.gz"


def fetch(url):
    # curl respects Retry-After on 429 and backs off on transient failures.
    return subprocess.check_output(["curl", "-fsSL", "--retry", "5",
                                    "--retry-connrefused", "--connect-timeout", "15", "--max-time", "120", url])


def tm_features(entry):
    return [f for f in entry.get("features", []) if f["type"] in ("Transmembrane", "Intramembrane")]


def obsolete(acc, entry=None, get=None):
    """Resolve a deleted UniProtKB accession without treating it as a lookup failure.

    Returns {"features": [...], "obsolete": {...}} where features come from an active
    UniProtKB entry with the identical UniParc sequence, or are empty when none exists.
    Returns None when the entry is not inactive or carries no UniParc sequence, so the
    caller still reports a genuine failure.
    """
    get = get or fetch
    base = "https://rest.uniprot.org/"
    entry = entry or json.loads(get(f"{base}uniprotkb/{acc}.json"))
    reason = entry.get("inactiveReason") or {}
    upi = entry.get("extraAttributes", {}).get("uniParcId", "")
    if entry.get("entryType") != "Inactive" or not upi:
        return None
    info = dict(reason=reason.get("inactiveReasonType", ""), detail=reason.get("deletedReason", ""),
                uniparc=upi, replacement="")
    rows = json.loads(get(f"{base}uniparc/{upi}/databases?format=json&size=500"))["results"]
    # Identical sequence, so SIFTS residue numbering carries over; prefer Swiss-Prot.
    active = sorted((r["database"] != "UniProtKB/Swiss-Prot", r["id"]) for r in rows
                    if r.get("active") and r["database"].startswith("UniProtKB") and r["id"] != acc)
    for _, candidate in active:
        data = json.loads(get(f"{base}uniprotkb/{candidate}.json"))
        if data.get("sequence"):
            info["replacement"] = candidate
            return dict(features=tm_features(data), obsolete=info)
    return dict(features=[], obsolete=info)


def split(value):
    """Cache values are a feature list, or a dict for an obsolete accession."""
    return (value["features"], value["obsolete"]) if isinstance(value, dict) else (value, None)


def accessions(ids, mapping):
    wanted = set(ids)
    return sorted({a for line in mapping.splitlines() if not line.startswith("#")
                   for p, _, a, *_ in [line.split("\t")] if p.upper() in wanted})


def mapped_keys(ids):
    try:
        mapping = gzip.decompress(fetch(SIFTS)).decode()
        keys = accessions(ids, mapping)
        if keys:
            return keys, mapping.splitlines()[0]
    except (subprocess.CalledProcessError, gzip.BadGzipFile, EOFError, ValueError) as exc:
        print("SIFTS download failed", exc, flush=True)
    # Derived from the SIFTS pdb_chain_uniprot table at the URL above.
    snapshot = Path(__file__).with_name("sifts-accessions.txt")
    release, digest, *keys = snapshot.read_text().splitlines()
    if hashlib.sha256("\n".join(ids).encode()).hexdigest() != digest:
        raise ValueError("SIFTS fallback does not match the PDB manifest")
    print("::warning::Using bundled SIFTS accessions", release, len(keys), flush=True)
    return keys, "bundled " + release


def build(ids, base):
    keys, source = mapped_keys(ids)
    if not keys:
        raise ValueError("No SIFTS matches")
    index = {}
    for start in range(0, len(keys), 100):
        group = keys[start:start+100]
        params = urlencode(dict(query="accession:(" + " OR ".join(group) + ")",
                                size=500, format="json",
                                fields="accession,ft_transmem,ft_intramem,sequence"))
        rows = json.loads(fetch("https://rest.uniprot.org/uniprotkb/search?" + params))
        for row in rows["results"]:
            key = row["primaryAccession"]
            if key in group and row.get("sequence"):
                index[key] = tm_features(row)
        if start % 2000 == 0:
            print("UniProt cached", len(index), "of", len(keys), flush=True)
        time.sleep(0.3)
    retired = {}
    for key in sorted(set(keys) - index.keys()):
        try:
            value = obsolete(key)
        except (subprocess.CalledProcessError, ValueError, KeyError) as exc:
            print("Obsolete lookup failed", key, exc, flush=True)
            continue
        if value:
            index[key] = value
            retired[key] = value["obsolete"]
        time.sleep(0.3)
    missing = sorted(set(keys) - index.keys())
    report = dict(sifts=source, requested=len(keys), cached=len(index), missing=missing,
                  obsolete=len(retired),
                  obsolete_replaced=sum(bool(v["replacement"]) for v in retired.values()))
    (base / "uniprot-coverage.json").write_text(json.dumps(report, indent=2))
    print("UniProt cached", len(index), "obsolete", len(retired), "missing", len(missing))
    if len(index) < 0.95 * len(keys):
        raise ValueError("Low coverage would flood the per-worker fallback")
    with gzip.open(base / INDEX, "wt") as out:
        json.dump(index, out, separators=(",", ":"))


def resolve(keys, cache, cached_many, lookup, required=False):
    path = cache / INDEX
    hits = {}
    if required or path.exists():
        with gzip.open(path, "rt") as source:
            index = json.load(source)
        hits = {k: index[k] for k in keys if k in index}
        print("Shared UniProt hits", len(hits), "of", len(keys), flush=True)
    extra, failures = cached_many(set(keys) - hits.keys(), lookup, cache / "uniprot", 1)
    hits.update(extra)
    features, retired = {}, {}
    for key, value in hits.items():
        features[key], info = split(value)
        if info:
            retired[key] = info
    return features, failures, retired
