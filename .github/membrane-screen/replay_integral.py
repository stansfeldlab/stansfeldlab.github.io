"""Replay a list of experimental PDB entries. Requires gemmi. All positions are 1-based."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from itertools import groupby
import gzip
import hashlib
from http.client import HTTPException
import json
from pathlib import Path
import re
import time
from urllib.error import HTTPError
from urllib.parse import urlencode
from urllib.request import urlopen
from datetime import date, timedelta

import gemmi

from structural_spans import GeometryCheck, needs_geometry

SITE = "https://stansfeldlab.github.io/memprotmd/data/"


def download(url, attempts=5):
    for attempt in range(attempts):
        try:
            with urlopen(url, timeout=90) as handle:
                return handle.read()
        except HTTPError as exc:
            if exc.code == 404 or attempt == attempts - 1:
                raise
        except (OSError, HTTPException) as exc:    # HTTPException: a download cut short (IncompleteRead) is not an OSError
            if attempt == attempts - 1:
                raise OSError(f"{url}: {type(exc).__name__}: {exc}") from exc
        time.sleep(2 ** attempt)


def release_ids(day, days=1):
    """Experimental entries first released on day, or in the days up to and including it."""
    tomorrow = day + timedelta(days=1)
    since = tomorrow - timedelta(days=days)
    query = {
        "query": {"type": "terminal", "service": "text", "parameters": {
            "attribute": "rcsb_accession_info.initial_release_date", "operator": "range",
            "value": {"from": since.isoformat(), "to": tomorrow.isoformat(),
                      "include_lower": True, "include_upper": False}}},
        "return_type": "entry", "request_options": {"return_all_hits": True}}
    raw = download("https://search.rcsb.org/rcsbsearch/v2/query?" + urlencode({"json": json.dumps(query)}))
    if not raw and days > 1:
        return []               # the first decades have weeks without a release
    if not raw:
        raise ValueError(f"No experimental entries found on {day}")
    result = json.loads(raw)
    ids = sorted(set(r["identifier"] for r in result["result_set"]))
    if len(ids) != result["total_count"]:
        raise ValueError("Incomplete RCSB release response")
    return ids


def external_reference_ids(resource):
    query = {"query": {"type": "terminal", "service": "text", "parameters": {
        "attribute": "rcsb_polymer_entity_annotation.type", "operator": "exact_match",
        "value": resource}}, "return_type": "entry", "request_options": {"return_all_hits": True}}
    result = json.loads(download("https://search.rcsb.org/rcsbsearch/v2/query?" +
                                 urlencode({"json": json.dumps(query)})))
    ids = sorted({r["identifier"].upper() for r in result["result_set"]})
    if len(ids) != result["total_count"]:
        raise ValueError(f"Incomplete RCSB {resource} reference list")
    return ids


def structure_file(pid):
    """The entry's mmCIF with SIFTS mappings: wwPDB NextGen, or PDBe's updated file. The two gave the same chains,
    observed residues and mappings for 9 of 9 entries compared; NextGen is served far faster."""
    p = pid.lower()
    try:
        raw = download(f"https://files-nextgen.wwpdb.org/pdb_nextgen/data/entries/divided/{p[1:3]}/pdb_0000{p}/"
                       f"pdb_0000{p}_xyz-enrich.cif.gz", 3)
        return gzip.decompress(raw)
    except (OSError, EOFError):         # HTTPError and a damaged gzip are OSErrors
        return gzip.decompress(download(f"https://www.ebi.ac.uk/pdbe/entry-files/download/{p}_updated.cif.gz"))


def structure(pid):
    block = gemmi.cif.read_string(structure_file(pid)).sole_block()
    if block.find_value("_entry.id").upper() != pid.upper():
        raise ValueError("Wrong structure")
    assembly = set()
    for aid, chains in block.find("_pdbx_struct_assembly_gen.", ["assembly_id", "asym_id_list"]):
        if aid == "1":
            assembly.update(chains.split(","))
    if not assembly:
        raise ValueError("Assembly 1 missing")
    sequences = {eid: "".join(gemmi.cif.as_string(seq).split()) for eid, kind, seq in
                 block.find("_entity_poly.", ["entity_id", "type", "pdbx_seq_one_letter_code_can"])
                 if gemmi.cif.as_string(kind).startswith("polypeptide")}
    chains = {chain: {"sequence": sequences[eid], "observed": [], "mapping": {}}
              for chain, eid in block.find("_struct_asym.", ["id", "entity_id"])
              if chain in assembly and eid in sequences}
    atoms = block.find("_atom_site.", ["label_asym_id", "label_atom_id", "label_seq_id",
                                      "pdbx_PDB_model_num", "occupancy", "auth_asym_id"])
    for chain, atom, seq, model, occ, author in atoms:
        if chain in chains and atom == "CA" and model == "1" and seq.isdigit() and float(occ) > 0:
            chains[chain]["observed"].append(int(seq))
            chains[chain]["author"] = author
    for row in block.find("_pdbx_sifts_xref_db.", ["asym_id", "seq_id", "unp_acc", "unp_num"]):
        chain, seq, acc, num = row
        if chain in chains and seq.isdigit() and num.isdigit() and acc not in ("?", "."):
            chains[chain]["mapping"].setdefault(acc, {})[num] = int(seq)
    for chain in chains.values():
        chain["observed"] = sorted(set(chain["observed"]))
    return {"title": gemmi.cif.as_string(block.find_value("_struct.title") or "''"), "chains": chains}


def uniprot(acc):
    data = json.loads(download(f"https://rest.uniprot.org/uniprotkb/{acc}.json"))
    from bulk_uniprot import obsolete, tm_features
    if "sequence" not in data:
        retired = obsolete(acc, data, download)
        if retired:
            return retired
        raise ValueError(f"Missing sequence for {acc}")
    return tm_features(data)


def cached_many(keys, fetch, directory, workers):
    directory.mkdir(parents=True, exist_ok=True)

    def one(key):
        path = directory / (key + ".json")
        try:
            if not path.exists():
                data = fetch(key)
                path.write_text(json.dumps(data, separators=(",", ":")))
            return key, json.loads(path.read_text()), None
        except Exception as exc:
            return key, None, str(exc)

    with ThreadPoolExecutor(workers) as pool:
        rows = list(pool.map(one, sorted(keys)))
    return ({k: value for k, value, err in rows if err is None},
            {k: err for k, value, err in rows if err is not None})


def seq_id(seq):
    return hashlib.sha256(seq.encode()).hexdigest()


def span(source, kind, start, end, observed, mapping=None):
    mapped = [mapping.get(str(p)) if mapping is not None else p for p in range(start, end+1)]
    positions = sorted({p for p in mapped if p in observed})
    ranges = []
    for _, group in groupby(enumerate(positions), key=lambda item: item[1] - item[0]):
        run = [position for _, position in group]
        ranges.append([run[0], run[-1]])
    return dict(source=source, kind=kind, start=start, end=end, observed=len(positions),
                length=end-start+1, observed_label_seq_id_ranges=ranges)


def read_predictions(paths):
    predictions = {}
    seconds = 0.0
    for path in paths:
        records = json.loads(path.read_text())
        batch_count = 0
        for record in records:
            if "metadata" in record:
                continue
            key = record["id"]
            if key in predictions:
                raise ValueError(f"Duplicate prediction for {key}")
            predictions[key] = record
            batch_count += 1
        for record in records:
            if "metadata" in record:
                metadata = record["metadata"]
                if metadata["num_sequences"] != batch_count:
                    raise ValueError(f"Incomplete prediction file: {path}")
                seconds += metadata["total_time_seconds"]
    return predictions, seconds


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("ids", type=Path)
    ap.add_argument("--release", type=date.fromisoformat, help="Discover entries first released on this date")
    ap.add_argument("--days", type=int, default=1, help="With --release: take the days up to that date too")
    ap.add_argument("--require-bulk", action="store_true")
    ap.add_argument("--cache", required=True, type=Path)
    ap.add_argument("--predictions", type=Path, nargs="+", default=[], help="DeepTMHMM2 predictions.json for pending.fasta")
    args = ap.parse_args()
    directory = args.ids.parent
    if args.release:
        directory.mkdir(parents=True, exist_ok=True)
        args.ids.write_text("".join(pid+"\n" for pid in release_ids(args.release, args.days)))
        if not args.ids.read_text():
            print("No entries in the", args.days, "days to", args.release)
            return
    ids = args.ids.read_text().split()
    structures, errors = cached_many(ids, structure, args.cache / "structures", 6)
    accs = {acc for r in structures.values() for c in r["chains"].values() for acc in c["mapping"]}
    from bulk_uniprot import resolve
    features, failures, retired = resolve(accs, args.cache, cached_many, uniprot, args.require_bulk)
    print("Structures", len(structures), "errors",errors,"accessions",len(accs),"lookup errors",failures,
          "obsolete",len(retired),flush=True)
    refs = {}
    for name in ("index", "status"):
        p = args.cache / (name + ".json")
        if not p.exists():
            p.write_bytes(download(SITE + name + ".json"))
        refs[name] = json.loads(p.read_text())
    reference = {r[0] for r in refs["index"]["pdb"]}
    jobs = {j["id"]:(group, j["status"]) for group in ["jobs","stalled"] for j in refs["status"][group]}
    predictions, inference_seconds = read_predictions(args.predictions)
    external = {}
    for resource in ("PDBTM",):
        path = args.cache / (resource + ".json")
        if not path.exists():
            path.write_text(json.dumps(external_reference_ids(resource)))
        external[resource] = set(json.loads(path.read_text()))
    geometry = GeometryCheck(download, args.cache / "dssp-v1", structure_file)
    pending = {}
    decisions_path = directory / "adjudications.tsv"
    decisions = {}
    if decisions_path.exists():
        with decisions_path.open() as handle:
            decisions = {r["pdb"]: r["reviewed_call"]
                         for r in csv.DictReader(handle, delimiter="\t")}
    output = []
    chains_out = []
    for pid in ids:
        result = structures.get(pid, {})
        chains = {}
        for cid, chain in result.get("chains", {}).items():
            observed = set(chain["observed"])
            evidence = []
            notes = []
            for acc, mapping in chain["mapping"].items():
                if acc in failures:
                    notes.append(f"UniProt {acc}: {failures[acc]}")
                for feat in features.get(acc, []):
                    start,end = [feat["location"][k].get("value") for k in ("start","end")]
                    if not start or not end:
                        notes.append(f"Uncertain {acc} feature bounds")
                        continue
                    feature_span = span(acc, feat["type"], start, end, observed, mapping)
                    feature_span["description"] = feat.get("description", "")
                    feature_span["uniprot_evidence"] = feat.get("evidences", [])
                    evidence.append(feature_span)
            uid = seq_id(chain["sequence"])
            def qualifies(e):
                return e["kind"] != "Intramembrane" and e["observed"] == e["length"]
            prediction = None
            if not any(map(qualifies,evidence)) and observed:
                if uid in predictions:
                    prediction = {"method": "DeepTMHMM2", "type": predictions[uid]["type"]}
                    topology = predictions[uid]["topology_string"]
                    if len(topology) != len(chain["sequence"]):
                        raise ValueError(f"Topology length mismatch for {pid} {cid}")
                    for s in re.finditer("M+|B+",topology):
                        evidence.append(span("DeepTMHMM2","helix" if s[0][0]=="M" else "beta strand",
                                             s.start()+1,s.end(),observed))
                else:
                    pending[uid] = chain["sequence"]
            supported = False
            for feature in evidence:
                if not qualifies(feature):
                    continue
                if needs_geometry(feature):
                    check = geometry.check(pid, cid, chain, feature)
                    feature["structural_check"] = check
                    if check["status"] == "geometry supported":
                        supported = True
                    else:
                        note = "Predicted span: " + check["status"]
                        if note not in notes:
                            notes.append(note)
                else:
                    supported = True
            if supported:
                call = "integral candidate"
            elif notes or any(e["observed"] for e in evidence):
                call = "needs review"
            elif not observed:
                call = "no observed CA"
            elif uid not in predictions:
                call = "awaiting prediction"
            else:
                call = "no qualifying span"
            chains[cid] = dict(author=chain.get("author"), call=call, accessions=list(chain["mapping"]),
                               sequence_id=uid, observed_residues=len(observed),
                               prediction=prediction, evidence=evidence, notes=notes,
                               obsolete_accessions={a: retired[a] for a in chain["mapping"] if a in retired})
        calls = {c["call"] for c in chains.values()}
        verdict = next((x for x in ["integral candidate","needs review","awaiting prediction",
                                    "no qualifying span","no observed CA"] if x in calls),"no protein chains")
        key = pid.lower() if pid.lower().startswith("pdb_") else "pdb_0000"+pid.lower()
        row = dict(pdb=pid, call="input failure" if pid in errors else verdict,
                   published=key in reference, pipeline=jobs.get(key, ("",""))[1],
                   pipeline_group=jobs.get(key, ("",""))[0], title=result.get("title",""),
                   rcsb_pdbtm=pid in external["PDBTM"],
                   error=errors.get(pid,""))
        row["reviewed_call"] = decisions.get(pid, "")
        output.append(row)
        chains_out.append(dict(**row,chains=chains))
    with (directory/"entries.tsv").open("w") as f:
        w=csv.DictWriter(f,fieldnames=output[0],delimiter="\t");w.writeheader();w.writerows(output)
    (directory/"chain_evidence.jsonl").write_text("".join(json.dumps(r)+"\n" for r in chains_out))
    with (directory/"review.tsv").open("w") as f:
        fields = ["pdb", "reason", "call", "chains", "source", "published", "pipeline", "pipeline_group", "title"]
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for r in chains_out:
            if r["reviewed_call"]:
                continue
            listed = r["published"] or bool(r["pipeline"])
            if r["call"] == "integral candidate" and not listed:
                reason = "Candidate outside public MemProtMD lists"
            elif listed and r["call"] != "integral candidate":
                reason = "MemProtMD entry without qualifying span"
            elif r["call"] in ("needs review", "input failure"):
                reason = r["call"]
            else:
                continue
            candidates = {cid: c for cid, c in r["chains"].items()
                          if c["call"] in ("integral candidate", "needs review")}
            sources = {e["source"] for c in candidates.values() for e in c["evidence"]
                       if e["observed"] and (r["call"] != "integral candidate" or
                          (e["observed"] == e["length"] and e["kind"] != "Intramembrane"))}
            writer.writerow(dict(pdb=r["pdb"], reason=reason, call=r["call"],
                                 chains=",".join(candidates), source=",".join(sorted(sources)),
                                 published=r["published"], pipeline=r["pipeline"],
                                 pipeline_group=r["pipeline_group"], title=r["title"]))
    (args.cache/"pending.fasta").write_text("".join(f">{k}\n{v}\n" for k,v in pending.items()))
    (directory/"snapshot.json").write_text(json.dumps({
        "input": args.ids.name, "entries": len(output), "assembly": "1",
        "memprotmd_release": refs["index"]["built"],
        "memprotmd_index_updated": refs["index"]["updated"],
        "memprotmd_status_written": refs["status"]["written"],
        "protein_chains": sum(len(r["chains"]) for r in chains_out),
        "uniprot_accessions": len(accs), "predicted_sequences": len(predictions),
        "predictor_inference_seconds": round(inference_seconds, 1),
        "published_entries": sum(r["published"] for r in output),
        "production_status_entries": sum(bool(r["pipeline"]) for r in output),
        "production_status_candidates": sum(bool(r["pipeline"]) and r["call"] == "integral candidate"
                                            for r in output),
        "additional_candidates": sum(r["call"] == "integral candidate" and not r["pipeline"]
                                     and not r["published"] for r in output),
        "reviewed_calls": dict(Counter(r["reviewed_call"] for r in output if r["reviewed_call"])),
        "structural_span_checks": dict(Counter(
            e["structural_check"]["status"] for r in chains_out for c in r["chains"].values()
            for e in c["evidence"] if "structural_check" in e)),
        "remaining_unique_sequences": len(pending), "structure_errors": errors,
        "uniprot_errors": failures,
        "uniprot_obsolete": {"accessions": len(retired),
                             "replaced": sum(bool(v["replacement"]) for v in retired.values()),
                             "by_reason": dict(Counter(v["detail"] or v["reason"] for v in retired.values()))},
        "decisions": dict(Counter(r["call"] for r in output)),
    }, indent=2) + "\n")
    print(Counter(r["call"] for r in output),"pending unique sequences",len(pending),
          "index",refs["index"]["updated"],"status",refs["status"]["written"],flush=True)


if __name__ == "__main__":
    main()
