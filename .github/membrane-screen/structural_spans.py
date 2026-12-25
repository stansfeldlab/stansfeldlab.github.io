"""Measure uninterrupted DSSP helices and strands overlapping a proposed TM span."""
import json
import math
import os
import shutil
import subprocess
import tempfile
from functools import lru_cache

import gemmi

MIN_LENGTH = {"helix": 14, "strand": 8}
MIN_DISTANCE = 20.0


def needs_geometry(evidence):
    if evidence["source"] == "DeepTMHMM2":
        return True
    codes = {e.get("evidenceCode") for e in evidence.get("uniprot_evidence", [])}
    return not codes or codes <= {"ECO:0000255", "ECO:0000256"}


def dssp_runs(raw, pdb):
    block = gemmi.cif.read_string(raw).sole_block()
    if block.find_value("_entry.id").upper() != pdb.upper():
        raise ValueError("DSSP entry ID mismatch")
    table = block.find("_dssp_struct_summary.", [
        "label_asym_id", "label_seq_id", "secondary_structure", "x_ca", "y_ca", "z_ca"])
    if not table:
        raise ValueError("Missing DSSP residue assignments")
    authors = {cid: author for cid, author in
               block.find("_pdbx_poly_seq_scheme.", ["asym_id", "pdb_strand_id"])}
    runs = {}
    for chain, pos, code, x, y, z in table:
        if code not in ("H", "G", "I", "E"):
            continue
        kind = "strand" if code == "E" else "helix"
        xyz = [float(x), float(y), float(z)]
        pos = int(pos)
        segments = runs.setdefault(chain, [])
        if (not segments or segments[-1]["kind"] != kind
                or pos != segments[-1]["start"] + len(segments[-1]["ca"])
                or math.dist(segments[-1]["ca"][-1], xyz) > 4.5):
            segments.append({"author": authors.get(chain), "kind": kind, "start": pos, "ca": []})
        segments[-1]["ca"].append(xyz)
    return runs


def local_dssp(raw, pdb):
    """DSSP of an mmCIF run here (mkdssp 4.4 or later: $MKDSSP, or on the path); None if there is no mkdssp. Version
    4.6.1 gave the same runs as PDBe's files for 8 of 8 entries compared."""
    exe = os.environ.get("MKDSSP") or shutil.which("mkdssp")
    if not exe:
        return None
    with tempfile.TemporaryDirectory() as d:
        source, out = os.path.join(d, pdb.lower() + ".cif"), os.path.join(d, "out.cif")
        with open(source, "wb") as f:
            f.write(raw)
        subprocess.run([exe, "--quiet", "--output-format", "mmcif", source, out], check=True, capture_output=True,
                       timeout=900)
        with open(out) as f:
            return dssp_runs(f.read(), pdb)


class GeometryCheck:
    def __init__(self, download, cache, structure_file=None):
        self.download = download
        self.structure_file = structure_file
        self.cache = cache
        cache.mkdir(parents=True, exist_ok=True)

    @lru_cache(maxsize=3)
    def assignments(self, pdb):
        path = self.cache / (pdb + ".json")
        url = f"https://www.ebi.ac.uk/pdbe/entry-files/download/{pdb.lower()}_dssp.cif"
        try:
            if path.exists():
                return json.loads(path.read_text()), None
            runs = None
            if self.structure_file:
                try:
                    runs = local_dssp(self.structure_file(pdb), pdb)
                except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as exc:
                    print("Local DSSP failed for", pdb, exc, flush=True)
            if runs is None:
                runs = dssp_runs(self.download(url), pdb)
            tmp = path.with_suffix(".tmp")
            tmp.write_text(json.dumps(runs, separators=(",", ":")))
            tmp.replace(path)
            return runs, None
        except (OSError, ValueError, RuntimeError) as exc:
            return {}, str(exc)

    def check(self, pdb, cid, chain, span):
        result = {"method": "DSSP C-alpha end-to-end distance", "label_asym_id": cid,
                  "minimum_distance_exclusive_angstrom": MIN_DISTANCE}
        ranges = span["observed_label_seq_id_ranges"]
        if len(ranges) != 1:
            return dict(result, status="discontinuous construct span")
        first, last = ranges[0]
        runs, error = self.assignments(pdb)
        if error:
            return dict(result, status="DSSP unavailable", error=error)
        description = (span["kind"] + " " + span.get("description", "")).lower()
        expected = ("helix" if "heli" in description else
                    "strand" if "strand" in description or "beta" in description else None)
        measured = []
        for run in runs.get(cid, []):
            kind, start, ca = run["kind"], run["start"], run["ca"]
            end = start + len(ca) - 1
            lo, hi = max(first, start), min(last, end)
            if lo > hi or (expected and expected != kind):
                continue
            # Score the intersection so a short overlap with a long soluble helix cannot pass.
            dist = math.dist(ca[lo-start], ca[hi-start])
            passed = hi-lo+1 >= MIN_LENGTH[kind] and dist > MIN_DISTANCE
            measured.append(dict(kind=kind, dssp_range=[start, end],
                                 dssp_distance_angstrom=round(math.dist(ca[0], ca[-1]), 2),
                                 overlap_range=[lo, hi], overlap_distance_angstrom=round(dist, 2),
                                 passes=passed))
        return dict(result, segments=measured, status="geometry supported" if
                    any(m["passes"] for m in measured) else "geometry unconfirmed")
