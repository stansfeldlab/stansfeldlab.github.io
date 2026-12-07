#!/usr/bin/env python3
"""Classify the components of a deposited structure for the MemProtMD viewer's experimental-structure overlay.

  python classify.py STRUCTURE.cif [--entry web_vis.pdb] [--assembly 1] [--half-thickness 17] [--sifts SEG.json]

STRUCTURE.cif is the deposited mmCIF (the asymmetric unit, as files.rcsb.org serves it). With --assembly the
biological assembly is built from the file's own operators, as Mol* builds it in the viewer (MemProtMD's rule:
assembly 1 where it exists, else the asymmetric unit). With --entry the assembly is superposed onto the MemProtMD
entry (its web_vis.pdb snapshot), the bilayer's centre and thickness are read from the snapshot's lipid phosphorus
atoms (normal along z), the slab check is done in that frame, and the transform is written for the viewer
("centre_membrane_frame" is then relative to the bilayer centre). Without --entry the structure is taken to be in
that frame already.

Writes STRUCTURE_components.json: {pdb_id, assembly_id, transform, flags, water_count, components: [...]}, each
component with its class, confidence, reason and an MVS selector the viewer uses as it stands. Copies made by the
assembly operators share their residue IDs, so one selector covers every copy.
"""
import argparse
import json
import re

import numpy as np
from Bio import Align
from Bio.PDB import MMCIFParser
from Bio.PDB.Atom import Atom
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.Superimposer import Superimposer

from helpers import as_list, detect_helpers

VERSION = 7   # bump to rebuild every entry's file
WATER = {"HOH", "WAT", "DOD", "H2O", "SOL", "TIP3"}
IONS = {"NA", "K", "CA", "MG", "ZN", "CL", "MN", "MN3", "FE", "FE2", "CU", "CU1",
        "CO", "NI", "CD", "RB", "CS", "BA", "SR", "LI", "BR", "IOD", "F", "TL", "HG"}
# Starter lists: extend from LIPID MAPS and the PDB lipid and detergent annotations
LIPIDS = {"POPC", "POPE", "POPG", "POPS", "DPPC", "DOPC", "DMPC", "PC1", "PEE", "PGW",
          "PTY", "CDL", "CL4", "PIO", "PI2", "PIP", "CLR", "Y01", "OLC", "OLA", "PLM",
          "MYR", "LPP", "D10", "3PE", "LHG", "PGV", "PEF", "PCW", "SPH", "LMG", "DGD"}
DETERGENTS = {"LMT", "LMU", "DDM", "BOG", "LDA", "C8E", "C10", "HTO", "DMU", "LMN",
              "UDM", "NG3", "DXC", "CPS", "CHD", "BNG", "OTG", "GDN", "SDS", "TWT"}
ADDITIVES = {"GOL", "PEG", "PGE", "PG4", "P6G", "1PE", "EDO", "SO4", "PO4", "ACT",
             "ACY", "TRS", "MES", "EPE", "CIT", "FMT", "DMS", "MPD", "BME", "IPA", "IMD",
             # more polyethylene glycols and small diols, alcohols and buffers
             "12P", "15P", "2PE", "7PE", "P33", "PE4", "PE5", "PE8", "PG0", "PG5", "PGO", "XPE", "BU1", "BU3",
             "PDO", "MRD", "EOH", "MOH", "NO3", "NH4", "SCN", "AZI", "TLA", "MLI", "HEZ", "1BO"}
MODIFICATIONS = {"NAG", "MAN", "BMA", "FUC", "GAL", "SEP", "TPO", "PTR", "MLY",
                 "CSO", "PCA", "MSE"}
AA1 = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
       'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
       'HSD': 'H', 'HSE': 'H', 'HSP': 'H', 'HID': 'H', 'HIE': 'H', 'HIP': 'H', 'CYX': 'C', 'MSE': 'M'}
LARGE_MOLECULE = 12  # heavy atoms; at or above this a molecule counts as chain-like


def nul(x):
    return "" if x in ("?", ".") else x


# ---------------------------------------------------------------- mmCIF tables

def polymer_residues(cif):
    """(auth_chain, auth_seq_num, ins_code) of polymer residues, modified ones (MSE) included."""
    cols = [as_list(cif.get("_pdbx_poly_seq_scheme." + k)) for k in ("pdb_strand_id", "pdb_seq_num", "pdb_ins_code")]
    return {(c, n, nul(i)) for c, n, i in zip(*cols)}


def atom_site_maps(cif):
    """Per residue: summed formal charge, and its label_asym_id (what assembly operators act on)."""
    charges, asym = {}, {}
    cols = [as_list(cif.get("_atom_site." + k)) for k in
            ("auth_asym_id", "auth_seq_id", "pdbx_PDB_ins_code", "pdbx_formal_charge", "label_asym_id")]
    if not cols[3]:
        cols[3] = ["?"] * len(cols[0])
    for chain, num, ins, q, la in zip(*cols):
        key = (chain, num, nul(ins))
        asym.setdefault(key, la)
        try:
            charges[key] = charges.get(key, 0) + int(q)
        except ValueError:
            charges.setdefault(key, 0)
    return charges, asym


def component_types(cif):
    return {i: t.lower() for i, t in zip(as_list(cif.get("_chem_comp.id")), as_list(cif.get("_chem_comp.type")))}


def covalently_attached(cif, polymer):
    """Non-polymer residues covalently linked to the polymer, directly or through other attached residues."""
    links = []
    cols = [as_list(cif.get("_struct_conn." + k)) for k in (
        "conn_type_id", "ptnr1_auth_asym_id", "ptnr1_auth_seq_id", "pdbx_ptnr1_PDB_ins_code",
        "ptnr2_auth_asym_id", "ptnr2_auth_seq_id", "pdbx_ptnr2_PDB_ins_code")]
    for typ, c1, n1, i1, c2, n2, i2 in zip(*cols):
        if typ.lower() == "covale":
            links.append(((c1, n1, nul(i1)), (c2, n2, nul(i2))))
    attached, changed = set(), True
    while changed:
        changed = False
        for a, b in links:
            for x, y in ((a, b), (b, a)):
                if (x in polymer or x in attached) and y not in polymer and y not in attached:
                    attached.add(y)
                    changed = True
    return attached


def _expand(expr):
    """'1', '1,2', '1-4', '(1-60)' -> ['1', ...]; products such as '(1-60)(61)' -> None."""
    groups = re.findall(r"\(([^)]*)\)", expr) or [expr]
    if len(groups) > 1:
        return None
    out = []
    for part in groups[0].split(","):
        part = part.strip()
        m = re.fullmatch(r"(\d+)-(\d+)", part)
        out += [str(i) for i in range(int(m.group(1)), int(m.group(2)) + 1)] if m else [part]
    return out


def assembly_ops(cif, assembly_id):
    """[(matrix 3x3, vector 3, set of label_asym_ids)] for the assembly, or None if it cannot be built here."""
    ids = as_list(cif.get("_pdbx_struct_assembly_gen.assembly_id"))
    exprs = as_list(cif.get("_pdbx_struct_assembly_gen.oper_expression"))
    asyms = as_list(cif.get("_pdbx_struct_assembly_gen.asym_id_list"))
    opers = {}
    oid = as_list(cif.get("_pdbx_struct_oper_list.id"))
    for n, i in enumerate(oid):
        m = np.array([[float(as_list(cif["_pdbx_struct_oper_list.matrix[%d][%d]" % (r, c)])[n]) for c in (1, 2, 3)] for r in (1, 2, 3)])
        v = np.array([float(as_list(cif["_pdbx_struct_oper_list.vector[%d]" % r])[n]) for r in (1, 2, 3)])
        opers[i] = (m, v)
    out = []
    for a, e, s in zip(ids, exprs, asyms):
        if a != assembly_id:
            continue
        names = _expand(e)
        if names is None or any(n not in opers for n in names):
            return None
        for n in names:
            out.append((opers[n][0], opers[n][1], set(s.split(","))))
    return out or None


# ------------------------------------------------------------------ geometry

def res_key(chain_id, res):
    return (chain_id, str(res.id[1]), res.id[2].strip())


def segments(model, ops=None, asym=None, polymer=None):
    """Ordered [(name, [(CA coord, one-letter)])], one segment per chain (per copy with assembly operators)."""
    out = []
    for k, (m, v, keep) in enumerate(ops or [(np.eye(3), np.zeros(3), None)]):
        for chain in model:
            seg = []
            for res in chain:
                key = res_key(chain.id, res)
                if "CA" not in res or (polymer is not None and key not in polymer):
                    continue
                if polymer is None and res.get_resname() not in AA1:
                    continue
                if keep is not None and asym.get(key) not in keep:
                    continue
                seg.append((m @ res["CA"].coord + v, AA1.get(res.get_resname(), "X")))
            if seg:
                out.append(("%s/%d" % (chain.id, k) if ops else chain.id, seg))
    return out


def split_breaks(segs, gap=4.5):
    """Cut segments where consecutive CA atoms are more than `gap` apart: the snapshot often runs every chain into
    one blank-ID chain, and the breaks recover the chains (and any missing loops) from the geometry."""
    out = []
    for name, seg in segs:
        cur, k = [seg[0]], 0
        for prev, x in zip(seg, seg[1:]):
            if np.linalg.norm(x[0] - prev[0]) > gap:
                out.append(("%s#%d" % (name, k), cur))
                cur, k = [], k + 1
            cur.append(x)
        out.append(("%s#%d" % (name, k), cur))
    return [o for o in out if len(o[1]) >= 5]


def fit(pairs):
    fixed = [Atom("CA", e[0], 0, 1, " ", " CA ", i, "C") for i, (_, e) in enumerate(pairs)]
    moving = [Atom("CA", d[0], 0, 1, " ", " CA ", i, "C") for i, (d, _) in enumerate(pairs)]
    sup = Superimposer()
    sup.set_atoms(fixed, moving)
    rot, tran = sup.rotran
    return rot, tran, float(sup.rms)


def superpose(dep_segs, entry_path):
    """Transform taking the (assembly) coordinates onto the entry's frame, from CA atoms paired by sequence
    alignment. Pairing by residue number is not used: a numbering offset on a helix gives a near-perfect but wrong
    fit.

    1. Each deposited chain (each copy, in an assembly) is aligned to every chain piece of the snapshot (pieces cut at
       chain breaks, since the snapshot's chain IDs and numbering cannot be trusted), and the pairs are matched
       one to one, best alignment first. Chains with no partner (Fabs and nanobodies removed before simulation) drop
       out.
    2. A first fit is made from those pairs.
    3. Copies with the same sequence (homo-oligomers) are then re-matched by position: each deposited copy goes to
       the snapshot piece it lies closest to after the fit, so the copies need not come in the same order in both
       files. Then refit; repeated until the matching settles.
    If matching finds too few pairs, the chains are joined in file order on both sides and aligned once."""
    if entry_path.lower().endswith(".pdb"):
        ent_segs, p_z = read_snapshot(entry_path)
    else:
        ent_model = MMCIFParser(QUIET=True).get_structure("e", entry_path)[0]
        ent_segs = segments(ent_model)
        p_z = [a.coord[2] for a in ent_model.get_atoms()
               if re.fullmatch(r"P(O4|\d*)", a.get_id()) and a.get_parent().get_resname() not in AA1]
    ent_pieces = split_breaks(ent_segs)
    aligner = Align.PairwiseAligner(mode="global", open_gap_score=-5, extend_gap_score=-0.5,
                                    end_gap_score=0, match_score=1, mismatch_score=-1)

    memo = {}

    def pair(a, b):
        sa, sb = "".join(x for _, x in a), "".join(x for _, x in b)
        if (sa, sb) not in memo:   # copies share sequences, so each distinct pair is aligned once
            aln = aligner.align(sa, sb)[0]
            memo[(sa, sb)] = [ij for (s1, e1), (s2, e2) in zip(*aln.aligned) for ij in zip(range(s1, e1), range(s2, e2))]
        return [(a[i], b[j]) for i, j in memo[(sa, sb)]]

    def idx(a, b):
        pair(a, b)
        return memo[("".join(x for _, x in a), "".join(x for _, x in b))]

    def good(a, b, ij):
        same = sum(a[i][1] == b[j][1] for i, j in ij)
        return same if len(ij) >= 5 and same >= 0.8 * len(ij) and len(ij) >= 0.5 * min(len(a), len(b)) else 0

    carved = []
    # 0. carve: two chains' ends can lie within a bond length of each other in the snapshot (1BL8: one KcsA chain ends
    #    3.5 A from where the next begins), so a piece may hold more than one chain. Each deposited chain takes the
    #    stretch of a piece it aligns to, best first; what is left of the piece stays available to the others.
    pieces, todo = [seg for _, seg in ent_pieces], set(range(len(dep_segs)))
    while todo:
        best = None
        for i in todo:
            for j, b in enumerate(pieces):
                if b is None:
                    continue
                ij = idx(dep_segs[i][1], b)
                sc = good(dep_segs[i][1], b, ij)
                if sc and (best is None or sc > best[0]):
                    best = (sc, i, j, ij)
        if best is None:
            break
        _, i, j, ij = best
        b, lo, hi = pieces[j], ij[0][1], ij[-1][1]
        if lo < 5 and len(b) - hi - 1 < 5:
            pieces[j] = None   # the whole piece is this chain
        else:
            pieces[j] = None
            pieces += [x for x in (b[:lo], b[hi + 1:]) if len(x) >= 5]
        carved.append(b[lo:hi + 1])
        todo.discard(i)
    ent_pieces = [("piece%d" % k, x) for k, x in enumerate(carved + [x for x in pieces if x])]

    # 1. sequence matching: score = identical pairs; accept if most of the shorter partner is paired and identity is high
    cand = {}
    for i, (_, a) in enumerate(dep_segs):
        for j, (_, b) in enumerate(ent_pieces):
            pr = pair(a, b)
            same = sum(x[1] == y[1] for x, y in pr)
            if len(pr) >= 5 and same >= 0.8 * len(pr) and len(pr) >= 0.5 * min(len(a), len(b)):
                cand[(i, j)] = (same, pr)

    def assign(order):
        used_i, used_j, got = set(), set(), {}
        for i, j in order:
            if i in used_i or j in used_j:
                continue
            used_i.add(i)
            used_j.add(j)
            got[i] = j
        return got
    match = assign(sorted(cand, key=lambda k: -cand[k][0]))
    route = "chains matched by sequence"
    pairs = [p for i, j in match.items() for p in cand[(i, j)][1]]

    def refine(match):
        """Fit, re-match copies by position, refit, until the matching settles. Returns (rms, match)."""
        for _ in range(6):
            prs = [p for i, j in match.items() for p in cand[(i, j)][1]]
            if len(prs) < 3:
                return float("inf"), match
            rot, tran, rms = fit(prs)
            dist = {}
            for (i, j), (_, pr) in cand.items():
                d = np.array([x[0] for x, _ in pr]) @ rot + tran - np.array([y[0] for _, y in pr])
                dist[(i, j)] = float(np.sqrt((d ** 2).sum(axis=1).mean()))
            new = assign(sorted(cand, key=lambda k: (dist[k], -cand[k][0])))
            if new == match:
                return rms, match
            match = new
        return fit([p for i, j in match.items() for p in cand[(i, j)][1]])[2], match

    if len(pairs) >= 20:
        # 2-3. Identical copies can be matched in the wrong order and the refinement can stay stuck there (a C4
        # channel matched as A-B-D-C), so start again from each possible partner of one copy, placed by that one
        # pair alone, and keep the best end point.
        best_rms, best = refine(match)
        multi = [i for i in range(len(dep_segs)) if sum(1 for (a, _) in cand if a == i) > 1]
        if multi:
            i0 = max(multi, key=lambda i: len(dep_segs[i][1]))
            for (i, j) in [k for k in cand if k[0] == i0]:
                rot, tran, _ = fit(cand[(i, j)][1])
                dist = {}
                for (a, b), (_, pr) in cand.items():
                    d = np.array([x[0] for x, _ in pr]) @ rot + tran - np.array([y[0] for _, y in pr])
                    dist[(a, b)] = float(np.sqrt((d ** 2).sum(axis=1).mean()))
                rms, m = refine(assign(sorted(cand, key=lambda k: (dist[k], -cand[k][0]))))
                if rms < best_rms - 1e-6:
                    best_rms, best = rms, m
        if best != match:
            route = "chains matched by sequence, copies by position"
        match = best
        pairs = [p for i, j in match.items() for p in cand[(i, j)][1]]
    if len(pairs) < 20:
        route = "chains joined in file order and aligned"
        pairs = pair([x for _, s in dep_segs for x in s], [x for _, s in ent_pieces for x in s])
    if len(pairs) < 20:
        return None
    rot, tran, rms = fit(pairs)
    ident = sum(d[1] == e[1] for d, e in pairs) / len(pairs)
    matched = sorted("%s>%s" % (dep_segs[i][0], ent_pieces[j][0]) for i, j in match.items()) if "matched" in route else []
    # rotation as Mol*/MVS takes it: column-major 3x3 of R in x' = R x + t, which is Biopython's rot read row by row
    out = {"rotation": [round(float(x), 6) for x in rot.flatten()], "translation": [round(float(x), 4) for x in tran],
           "rmsd": round(rms, 3), "pairs": len(pairs), "identity": round(ident, 3), "route": route,
           "chains_matched": len(matched), "chains_unmatched": len(dep_segs) - len(matched) if matched else None}
    out.update(bilayer(p_z))
    return out


def read_snapshot(path):
    """The two things the fit needs from a PDB snapshot, read line by line rather than parsing every atom (the
    snapshot holds every lipid and often the water): protein CA atoms in file order, cut into chains where the
    chain ID changes, and the z of lipid phosphorus atoms."""
    segs, p_z, cur, chain = [], [], None, None
    with open(path, errors="replace") as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            name, resn = line[12:16].strip(), line[17:21].strip()
            if name == "CA" and resn in AA1:
                if line[21] != chain or cur is None:
                    chain, cur = line[21], []
                    segs.append((chain.strip() or "_%d" % len(segs), cur))
                cur.append((np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]), AA1[resn]))
            elif resn not in AA1 and re.fullmatch(r"P(O4|\d*)", name):
                p_z.append(float(line[46:54]))
    return segs, p_z


def bilayer(z):
    """The snapshot's bilayer from its lipid phosphorus atoms' z: centre and half thickness (phosphate to phosphate).
    The snapshot is in the simulation box, so the centre is not at z = 0."""
    z = sorted(z)
    if len(z) < 20:
        return {}
    mid = float(np.mean(z))
    for _ in range(20):   # two leaflets: split at the midpoint of their medians until it settles
        up, lo = [x for x in z if x > mid], [x for x in z if x <= mid]
        if not up or not lo:
            return {}
        new = float(np.median(up) + np.median(lo)) / 2
        if abs(new - mid) < 1e-3:
            break
        mid = new
    return {"membrane_centre_z": round(mid, 2), "membrane_half_thickness": round(float(np.median(up) - np.median(lo)) / 2, 2)}


def apply(transform, xyz):
    if not transform:
        return np.asarray(xyz)
    return np.asarray(xyz) @ np.array(transform["rotation"]).reshape(3, 3) + np.array(transform["translation"])


# ------------------------------------------------------------ classification

def chain_like(elements):
    """An alkane, fatty acid or other lipid tail: carbon and oxygen only, mostly carbon. A drug in the membrane
    (carazolol in 2RH1, say) has nitrogen or rings of other atoms and is not counted, so it stays a ligand."""
    els = [e.upper() for e in elements if e.upper() not in ("H", "D")]
    return bool(els) and set(els) <= {"C", "O"} and els.count("C") >= 0.75 * len(els)


def classify_residue(name, natoms, charge, ctype, attached, z, half, elements=()):
    """Steps 3 to 8 for one non-polymer, non-water residue."""
    if natoms == 1 and (name in IONS or charge != 0):
        return "ion", "high", "single atom with formal charge" if charge else "single atom, ion list"
    if attached:
        return "modification", "high", "covalently attached to the polymer"
    if name in LIPIDS:
        return "lipid", "high", "curated lipid list"
    if name in DETERGENTS:
        return "detergent", "high", "curated detergent list"
    if name in ADDITIVES:
        return "additive", "high", "curated additive list"
    if name in MODIFICATIONS or "saccharide" in ctype:
        return "modification", "medium", "glycan or modification by component type or list"
    in_slab = z is not None and abs(z) <= half
    if natoms >= LARGE_MOLECULE and in_slab and chain_like(elements):
        return "lipid", "low", "unmatched chain of carbon atoms inside the membrane slab (lipid or detergent)"
    if natoms < LARGE_MOLECULE and z is not None and not in_slab:
        return "additive", "low", "small unmatched molecule in the soluble region"
    if natoms == 1:
        return "unclassified", "low", "single uncharged atom not in ion list"
    # Step 8 (ChEMBL and PDB ligand-of-interest checks) is not wired in yet
    return "ligand", "low", "unmatched by curated lists (drug or cofactor candidate)"


def seq_num(s):
    m = re.match(r"-?\d+", str(s))
    return int(m.group(0)) if m else None


def classify_structure(path, entry=None, half=17.0, assembly_id=None, sifts=None):
    cif = MMCIF2Dict(path)
    model = MMCIFParser(QUIET=True).get_structure("s", path)[0]
    polymer = polymer_residues(cif)
    charges, asym = atom_site_maps(cif)
    ctypes = component_types(cif)
    attached = covalently_attached(cif, polymer)
    flags = []

    ops = assembly_ops(cif, assembly_id) if assembly_id else None
    if assembly_id and ops is None:
        flags.append("assembly %s could not be built here; asymmetric unit used" % assembly_id)
        assembly_id = None
    copies = ops or [(np.eye(3), np.zeros(3), None)]

    transform = None
    if entry:
        transform = superpose(segments(model, ops, asym, polymer), entry)
        if transform is None:
            flags.append("no usable match to the MemProtMD entry; slab check skipped")
        else:
            if transform["rmsd"] > 2.0:
                flags.append("high superposition RMSD (%.1f A); check the match" % transform["rmsd"])
            if transform["identity"] < 0.9:
                flags.append("low sequence identity in the match (%d%%)" % round(100 * transform["identity"]))
    use_slab = transform is not None or not entry
    z0 = 0.0
    if transform:
        if "membrane_centre_z" in transform:
            z0, half = transform["membrane_centre_z"], transform["membrane_half_thickness"]
        else:
            flags.append("no lipid phosphorus atoms in the snapshot; bilayer taken at z = 0")

    def placed(key, xyz):
        """Every copy of a point, in the membrane frame."""
        return [apply(transform, m @ xyz + v) - [0, 0, z0] for m, v, keep in copies if keep is None or asym.get(key) in keep]

    components, polymer_ca, n_water = [], [], 0
    for chain in model:
        first = last = None
        for res in chain:
            key = res_key(chain.id, res)
            name = res.get_resname().strip()
            if name in WATER:
                n_water += 1
                continue
            if key in polymer:
                first = first or key
                last = key
                if "CA" in res:
                    polymer_ca += placed(key, res["CA"].coord)
                continue
            pts = placed(key, np.array([a.coord for a in res]).mean(axis=0))
            if not pts:
                continue   # not part of the assembly
            best = min(pts, key=lambda p: abs(p[2]))   # the copy nearest the bilayer centre
            cls, conf, why = classify_residue(name, len(res), charges.get(key, 0), ctypes.get(name, ""),
                                              key in attached, best[2] if use_slab else None, half,
                                              [a.element or a.get_id()[:1] for a in res])
            components.append({"class": cls, "confidence": conf, "reason": why, "chain": chain.id,
                               "resname": name, "resseq": key[1] + key[2], "copies": len(pts),
                               "centre_membrane_frame": [round(float(v), 2) for v in best],
                               "selector": {"auth_asym_id": chain.id, "auth_seq_id": seq_num(key[1]), "label_comp_id": name}})
        if first and any(keep is None or asym.get(first) in keep for _, _, keep in copies):
            components.append({"class": "experimental_protein", "confidence": "high", "reason": "polymer chain",
                               "chain": chain.id, "residue_range": "%s%s-%s%s" % (first[1], first[2], last[1], last[2]),
                               "whole_chain": True, "selector": {"auth_asym_id": chain.id},
                               "label_asym_id": asym.get(first)})

    present = {c["chain"] for c in components if c["class"] == "experimental_protein"}
    for h in detect_helpers(path, sifts):
        if h["chain"] not in present:
            continue   # not part of the assembly
        if h["whole_chain"]:
            for c in components:
                if c["chain"] == h["chain"] and c["class"] == "experimental_protein":
                    c.update({"class": h["class"], "confidence": h["confidence"],
                              "reason": "; ".join(h["reason"]), "description": h["description"]})
        elif "start" in h:
            components.append({"class": h["class"], "confidence": h["confidence"], "reason": "; ".join(h["reason"]),
                               "description": h["description"], "chain": h["chain"],
                               "residue_range": "%s-%s" % (h["start"], h["end"]), "whole_chain": False,
                               "selector": {"label_asym_id": h["label_asym_id"], "beg_label_seq_id": h["label_seq"][0],
                                            "end_label_seq_id": h["label_seq"][1]}
                               if h.get("label_asym_id") else {"auth_asym_id": h["chain"], "beg_auth_seq_id": seq_num(h["start"]),
                                                               "end_auth_seq_id": seq_num(h["end"])}})
        else:
            flags.append("chain %s: %s" % (h["chain"], h.get("flag", "helper region unknown")))

    # Crude selectivity filter test: an ion near the protein's axis, mid-membrane. Replace with the UniProt pore
    # annotation or the Kir selectivity region.
    if polymer_ca and use_slab:
        axis = np.mean(polymer_ca, axis=0)[:2]
        for c in components:
            if c["class"] == "ion":
                x, y, z = c["centre_membrane_frame"]
                if np.hypot(x - axis[0], y - axis[1]) < 8.0 and abs(z) < 15:
                    c["flags"] = ["possible selectivity filter ion"]

    return {"version": VERSION, "pdb_id": as_list(cif.get("_entry.id", ["?"]))[0], "assembly_id": assembly_id,
            "copies": len(copies), "membrane_half_thickness": half, "membrane_centre_z": z0,
            "transform": transform, "flags": flags, "water_count": n_water, "components": components}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("structure", help="deposited mmCIF (asymmetric unit)")
    ap.add_argument("--entry", help="MemProtMD entry structure in the membrane frame (web_vis.pdb)")
    ap.add_argument("--assembly", default=None, help="biological assembly to build, e.g. 1 (default: asymmetric unit)")
    ap.add_argument("--half-thickness", type=float, default=17.0, help="membrane half thickness in angstrom (default 17)")
    ap.add_argument("--sifts", help="SIFTS style segment table, see helpers.py")
    args = ap.parse_args()
    sifts = json.load(open(args.sifts)) if args.sifts else None
    out = classify_structure(args.structure, args.entry, args.half_thickness, args.assembly, sifts)
    with open(args.structure.rsplit(".", 1)[0] + "_components.json", "w") as fh:
        json.dump(out, fh, indent=1)
    counts = {}
    for c in out["components"]:
        counts[c["class"]] = counts.get(c["class"], 0) + 1
    print(out["pdb_id"], "assembly", out["assembly_id"] or "none", counts)
    for f in out["flags"]:
        print("flag:", f)


if __name__ == "__main__":
    main()
