#!/usr/bin/env python3
"""Detect crystallography and cryo-EM helper proteins in a structure.

Usage: python helpers.py STRUCTURE.cif [sifts_segments.json]

Chains are reported with author chain IDs (auth_asym_id), the same IDs
Biopython uses, so the output lines up with classify.py.

sifts_segments.json (optional): {auth_chain: [{"start": n, "end": n,
"accession": "...", "name": "..."}]}, residue numbers in author numbering.
"""
import json
import os
import re
import sys

from Bio.PDB.MMCIF2Dict import MMCIF2Dict

_HERE = os.path.dirname(os.path.abspath(__file__))
# The class list is shared with the site's viewer: memprotmd/data/components/classes.json
_CLASSES = os.environ.get("MPM_CLASSES") or os.path.join(
    _HERE, "..", "..", "..", "memprotmd", "data", "components", "classes.json")
with open(_CLASSES) as _fh:
    CLASSES = {k: v for k, v in json.load(_fh).items() if not k.startswith("_")}

# Keyword lists, matched as whole words against lowercased entity description,
# common name and gene names. Checked in this order: G protein, fusion, antibody,
# so that Nb35 and scFv16 count as G-protein stabilisers, not generic binders.
G_PROTEIN_WORDS = ("mini-gs", "mini gs", "mini-gi", "mini-gq", "mini-go",
                   "guanine nucleotide-binding protein", "gbeta", "ggamma",
                   "g(i)", "g(s)", "g(q)", "g(o)", "nb35", "nanobody 35",
                   "nanobody-35", "scfv16", "scfv 16")
FUSION_WORDS = ("bril", "cytochrome b562", "soluble cytochrome b562",
                "apocytochrome b562", "t4 lysozyme", "t4l", "endolysin",
                "lysozyme", "rubredoxin", "flavodoxin", "maltose-binding",
                "maltose binding", "maltodextrin-binding", "mbp",
                "glycogen synthase", "pgs")
ANTIBODY_WORDS = ("fab", "nanobody", "antibody", "immunoglobulin", "scfv",
                  "heavy chain", "light chain", "vhh", "single-chain variable",
                  "megabody", "legobody", "sybody", "monobody", "darpin")

# Antibody framework and constant-domain motifs
VH_FRAMEWORK = re.compile(r"[EQ]VQLV[EQ]SGG|QVQLQESG|EVQLQQSG|QVQLQQSG|EVKLVESGG")
VL_FRAMEWORK = re.compile(r"DIQMTQSP|DIVMTQ|EIVLTQSP|DIVLTQSP|QSVLTQPP|QSALTQP")
CONSTANT = re.compile(r"ASTKGPSVFPLAP|AKTTPPSVYPLAP|RTVAAPSVFIFPPS|RADAAPTVSIFPPS|GQPKAAPSVTLFPPS")

# Reference sequences. WRITTEN FROM MEMORY: check against UniProt before use
# (BRIL: P0ABE7 with the thermostabilising mutations; T4L: P00720, cysteine-free).
# Matching is by shared 8-mers, so point mutations and truncations still hit.
REFERENCES = {
    "BRIL": "ADLEDNWETLNDNLKVIEKADNAAQVKDALTKMRAAALDAQKATPPKLEDKSPDSPEMKDFRHGFDILVGQIDDALKLANEGKVKEAQAAAEQLKTTRNAYIQKYL",
    "T4 lysozyme": "NIFEMLRIDEGLRLKIYKDTEGYYTIGIGHLLTKSPSLNAAKSELDKAIGRNTNGVITKDEAEKLFNQDVDAAVRGILRNAKLKPVYDSLDAVRRAAINMVFQMGETGVAGFTNSLRMLQQKRWDEAAVNLAKSRWYNQTPNRAKRVITTFRTGTWDAYKNL",
}
KMER = 8
MIN_FRACTION = 0.3   # fraction of the reference's 8-mers that must be present
CHIMERA_MARGIN = 40  # residues beyond the helper length that make a chain a chimera


def as_list(value):
    """MMCIF2Dict normally returns lists, but be safe with single values."""
    if value is None:
        return []
    return value if isinstance(value, list) else [value]


def word_match(words, text):
    return [w for w in words
            if re.search(r"(?<![a-z0-9])" + re.escape(w) + r"(?![a-z0-9])", text)]


def find_reference(sequence):
    """Return (name, start, end) of the best reference hit, 0-based inclusive."""
    best = None
    for name, ref in REFERENCES.items():
        ref_kmers = {ref[i:i + KMER] for i in range(len(ref) - KMER + 1)}
        hits = [i for i in range(len(sequence) - KMER + 1) if sequence[i:i + KMER] in ref_kmers]
        found = {sequence[i:i + KMER] for i in hits}
        fraction = len(found) / len(ref_kmers)
        if fraction >= MIN_FRACTION and (best is None or fraction > best[3]):
            best = (name, hits[0], hits[-1] + KMER - 1, fraction)
    return best


def is_antibody_sequence(sequence):
    if not (VH_FRAMEWORK.search(sequence) or VL_FRAMEWORK.search(sequence)):
        return False
    # Nanobody: one variable domain on its own. Fab chain: variable plus constant domain.
    # scFv: heavy and light variable domains joined by a linker.
    if len(sequence) < 150 or CONSTANT.search(sequence):
        return True
    return bool(VH_FRAMEWORK.search(sequence) and VL_FRAMEWORK.search(sequence)
                and len(sequence) < 300)


def looks_chimeric(text, sequence):
    """Long chain, or a description naming a fusion: helper and target in one chain.
    Longest free-standing helper is MBP (about 370 residues)."""
    return len(sequence) > 420 or bool(word_match(("chimera", "chimeric", "fusion"), text))


def classify_entity(text, sequence):
    """Return (class, confidence, reasons, region) for one polymer entity.
    region is None for the whole chain, or (start, end) 0-based in the entity sequence."""
    hit = word_match(G_PROTEIN_WORDS, text)
    if hit:
        return "stabilising_g_protein", "high", [f"description matches G protein list: {hit[0]}"], None

    ref = find_reference(sequence) if sequence else None
    if ref:
        name, start, end, fraction = ref
        reason = f"sequence matches {name} reference ({fraction:.0%} of 8-mers)"
        ref_len = len(REFERENCES[name])
        if len(sequence) > ref_len + CHIMERA_MARGIN:
            return "fusion_partner", "high", [reason + "; fused into a longer chain"], (start, end)
        return "fusion_partner", "high", [reason], None

    hit = word_match(FUSION_WORDS, text)
    if hit:
        # A long chain named after a fusion partner is probably a chimera with the target:
        # do not label the whole chain, flag it for the region to be found.
        if looks_chimeric(text, sequence):
            return "fusion_partner", "low", [f"description mentions {hit[0]} but chain is long; "
                                             "region not located, check SIFTS"], "unknown"
        return "fusion_partner", "medium", [f"description matches fusion list: {hit[0]}"], None

    hit = word_match(ANTIBODY_WORDS, text)
    if hit:
        return "antibody_binder", "high", [f"description matches antibody list: {hit[0]}"], None
    if sequence and is_antibody_sequence(sequence):
        return "antibody_binder", "medium", ["sequence has antibody framework motifs"], None
    return None, None, [], None


def read_entities(cif):
    """entity_id -> (search text, canonical one-letter sequence) for polymer entities."""
    ids = as_list(cif.get("_entity.id"))
    descs = as_list(cif.get("_entity.pdbx_description"))
    types = as_list(cif.get("_entity.type"))
    seq_by_entity = dict(zip(as_list(cif.get("_entity_poly.entity_id")),
                             as_list(cif.get("_entity_poly.pdbx_seq_one_letter_code_can"))))
    extra = {}
    for key_id, key_text in (("_entity_name_com.entity_id", "_entity_name_com.name"),
                             ("_entity_src_gen.entity_id", "_entity_src_gen.pdbx_gene_src_gene"),
                             ("_entity_src_gen.entity_id", "_entity_src_gen.gene_src_common_name")):
        for e, t in zip(as_list(cif.get(key_id)), as_list(cif.get(key_text))):
            if t not in ("?", "."):
                extra.setdefault(e, []).append(t)
    out = {}
    for i, desc, typ in zip(ids, descs, types):
        if typ == "polymer":
            text = " ".join([desc] + extra.get(i, [])).lower()
            seq = re.sub(r"\s", "", seq_by_entity.get(i, ""))
            out[i] = (text, desc, seq)
    return out


def residue_map(cif):
    """entity_id -> {auth_chain: [(auth_seq_num, ins_code) per entity seq position]}, and auth_chain -> label_asym_id."""
    out, label = {}, {}
    cols = [as_list(cif.get("_pdbx_poly_seq_scheme." + k)) for k in
            ("entity_id", "pdb_strand_id", "seq_id", "pdb_seq_num", "pdb_ins_code", "asym_id")]
    for ent, chain, seq_id, num, ins, asym in zip(*cols):
        ins = "" if ins in ("?", ".") else ins
        out.setdefault(ent, {}).setdefault(chain, {})[int(seq_id)] = (num, ins)
        label.setdefault(chain, asym)
    return {e: {c: [m[k] for k in sorted(m)] for c, m in chains.items()} for e, chains in out.items()}, label


def detect_helpers(path, sifts_segments=None):
    cif = MMCIF2Dict(path)
    entities = read_entities(cif)
    resmap, label = residue_map(cif)
    records = []
    for ent, (text, desc, seq) in entities.items():
        cls, conf, reasons, region = classify_entity(text, seq)
        if not cls:
            continue
        for chain, numbering in resmap.get(ent, {}).items():
            rec = {"chain": chain, "entity": ent, "description": desc, "class": cls,
                   "colour": CLASSES[cls]["colour"], "confidence": conf, "reason": reasons}
            if region is None:
                rec["whole_chain"] = True
            elif region == "unknown":
                rec["whole_chain"] = False
                rec["flag"] = "fusion region not located"
            else:
                start, end = region
                rec["whole_chain"] = False
                end = min(end, len(numbering) - 1)
                # the reference can run a residue or two into the target at a join (2RH1: T4L ...1161, then the
                # receptor's K263): stop where the author numbering jumps back
                def num(i):
                    try:
                        return int(numbering[i][0])
                    except ValueError:
                        return None
                while end > start and num(end) is not None and num(end - 1) is not None and num(end) < num(end - 1):
                    end -= 1
                while start < end and num(start) is not None and num(start + 1) is not None and num(start + 1) < num(start):
                    start += 1
                rec["start"] = "".join(numbering[start])
                rec["end"] = "".join(numbering[end])
                # positions in the entity sequence (label_seq_id): always increasing, unlike author numbers, which
                # jump for a fusion (2RH1: receptor ...231, T4L 1002-1161, receptor 263...)
                rec["label_asym_id"] = label.get(chain)
                rec["label_seq"] = [start + 1, end + 1]
            records.append(rec)

    # Fusions inside a target chain from a SIFTS style segment table
    for chain, segs in (sifts_segments or {}).items():
        if len(segs) < 2:
            continue
        for s in segs:
            hit = word_match(FUSION_WORDS, s.get("name", "").lower())
            if hit:
                records.append({"chain": chain, "start": str(s["start"]), "end": str(s["end"]),
                                "description": s.get("name", ""), "class": "fusion_partner",
                                "colour": CLASSES["fusion_partner"]["colour"], "confidence": "high",
                                "whole_chain": False,
                                "reason": [f"separate UniProt segment ({s.get('accession', '?')}) "
                                           "within the chain"]})
    return records


if __name__ == "__main__":
    cif_path = sys.argv[1]
    sifts = None
    if len(sys.argv) > 2:
        with open(sys.argv[2]) as fh:
            sifts = json.load(fh)
    recs = detect_helpers(cif_path, sifts)
    with open(cif_path.rsplit(".", 1)[0] + "_helpers.json", "w") as fh:
        json.dump(recs, fh, indent=2)
    for r in recs:
        if r["whole_chain"]:
            where = "whole chain"
        elif "start" in r:
            where = f"{r['start']}-{r['end']}"
        else:
            where = "region unknown"
        print(r["chain"], r["class"], r["colour"], r["confidence"], where, "-", r["description"])
