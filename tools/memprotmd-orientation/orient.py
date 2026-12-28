#!/usr/bin/env python3
"""Which way up each MemProtMD snapshot is: the evidence for showing an entry turned over by default (auto-flip).

The snapshot (web_vis.pdb) sits in a DPPC bilayer with its normal along z, so the side rules apply to it directly,
without orienting it again. A baseline entry has no simulation yet and so no snapshot: its CCD2MD DPPC system stands
in, built in the pose MemPrO chose and kept, which is the pose the snapshot would be run from. Where that pose was
already turned over at build time (tools/memprotmd-weekly/sidedness.py --apply), the system is the right way up and
the decision here comes out 'keep': the flip is never applied twice. Both rules are MemPrO's own (mempro >= 0.9.6), unchanged:

  UniProt   mempro.uniprot_side.map_depths and score: a chain is matched to one UniProt entry by exact, unique
            7-residue anchors, and each annotated topological domain's median height is compared with the side its
            label gives (cytoplasmic below; extracellular, lumenal or periplasmic above: MemPrO's convention).
            Snapshots often number several chains straight through under one chain ID, so chains are found here,
            not from the chain column: the backbone is cut wherever consecutive CA are over 4.3 A apart (chain ends,
            missing residues, periodic wrapping), each piece is matched on its own, and consecutive pieces matched
            to the same entry at increasing positions are one chain again.
  rules     mempro.MemPrO.membrane_side: positive-inside for helical proteins; lipid anchors, the C-terminal strand
            and loop lengths for beta-barrels; with MemPrO's default hydrophobic thickness (38 A, half = 19 A).

Decision, strongest evidence first:
  1. UniProt, when at least two domains are scored, all of them agree (snapshot as it is) or all conflict
     (snapshot upside down), and the matched chains hold at least half of the protein's residues within the
     membrane (6F34: a 31-residue partner, MgtS, must not decide for the transporter it binds). Where MemPrO's
     rules decide the other way, the entry is flagged for review;
  2. otherwise the ligand-binding domain of a Cys-loop receptor, as UniProt marks it: it is outside the cell;
  3. otherwise MemPrO's rules, when they decide without a low-confidence warning;
  4. otherwise none: the entry is shown as the snapshot is.
'flip' is true when the snapshot shows the cytoplasmic (or periplasmic, for the outer membrane) side at +z.

Usage: orient.py ENTRY_JSON STORAGE OUT.json      (ENTRY_JSON: memprotmd/data/entries/pdb_0000<id>.json)
"""
import gzip
import json
import math
import os
import re
import sys
import time
import urllib.request

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'memprotmd-views'))
import physiological  # noqa: E402  (UniProt and RCSB access, with retries)
from mempro import uniprot_side  # noqa: E402
from mempro.topology import AA_RESNAMES as AA  # noqa: E402
from mempro.MemPrO import membrane_side  # noqa: E402

HALF = 19.0
UNANIMOUS_DOMAINS = 8   # domains that all agree may decide on their own, whatever the coverage
LIGAND_DOMAIN = 'Neurotransmitter-gated ion-channel ligand-binding'
LIGAND_RESIDUES = 60    # of it matched, at least, with their median outside the membrane
SNAPSHOT = 'https://memprotmd.bioch.ox.ac.uk/data/memprotmd/simulations/{}_default_dppc/files/structures/web_vis.pdb'
# A baseline entry has no MemProtMD simulation yet, so no snapshot: its CCD2MD DPPC system stands in. The system is
# built in the pose MemPrO chose and kept, the same pose the snapshot would be run from, so the side rules apply to it
# unchanged. It is coarse-grained: the phosphate is the PO4 bead and the backbone the BB bead (named below for
# read_snapshot and the UniProt matching, which both read atomistic names).
BUCKET = 'https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/'
BUILT = 'ccd2md/dppc'
LIPIDS = {'DPP', 'DPPC'}
NOT_PROTEIN = LIPIDS | {'W', 'SOL', 'HOH', 'TIP3', 'NA', 'CL', 'ION', 'NA+', 'CL-', 'K', 'SOD', 'CLA'}


def fetch_text(url):
    req = urllib.request.Request(url, headers={'User-Agent': 'memprotmd-orientation'})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                b = r.read()
            if b[:2] == b'\x1f\x8b':        # file storage keeps the systems gzipped
                b = gzip.decompress(b)
            return b.decode('utf-8', 'replace')
        except urllib.error.HTTPError as e:
            if e.code == 404:                # missing, not flaky: no point retrying
                raise
            if attempt == 3:
                raise
        except Exception:
            if attempt == 3:
                raise


def read_snapshot(text):
    box, protein, p_z = None, [], []
    for l in text.splitlines():
        if l.startswith('CRYST1'):
            box = float(l[24:33])
        if not l.startswith(('ATOM', 'HETATM')):
            continue
        res = l[17:21].strip()
        try:
            xyz = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
        except ValueError:          # a damaged line (blank or shifted coordinates): skip it
            continue
        if res in LIPIDS or res[:3] in LIPIDS:
            # the phosphorus: P in some snapshots, P8 in others; the element column where it is written
            name, element = l[12:16].strip(), l[76:78].strip()
            if element == 'P' or (not element and re.fullmatch(r'P\d*', name)):
                p_z.append(xyz[2])
        elif res not in NOT_PROTEIN:
            protein.append((l[12:16].strip(), res, int(l[22:26]), l[21], xyz))
    return box, protein, np.array(p_z)


def built_system(entry):
    """(text, url) of the entry's CCD2MD DPPC system, with the coarse-grained beads named as read_snapshot and the
    UniProt matching expect them. Raises when the entry has no validated system."""
    base = BUCKET + entry + '/'
    root = json.loads(fetch_text(base + 'metadata.json'))
    ref = (root.get('datasets') or {}).get(BUILT)
    if not ref:
        raise LookupError('no %s dataset' % BUILT)
    meta = json.loads(fetch_text(base + ref['metadata']))
    path = (meta.get('viewer') or {}).get('path')
    if not path or meta.get('status') != 'validated':
        raise LookupError('no validated %s system' % BUILT)
    url = base + BUILT + '/' + path
    out = []
    for l in fetch_text(url).splitlines():
        if l.startswith(('ATOM', 'HETATM')):
            name = l[12:16].strip()
            if name == 'PO4':
                l = l[:12] + ' P  ' + l[16:]
            elif name == 'BB':
                l = l[:12] + ' CA ' + l[16:]
        out.append(l)
    return '\n'.join(out), url


def midplane(p_z, box):
    """The bilayer centre: the height that puts most phosphates 14-26 A away on either side (nearest periodic image
    when the box is known), refined as the mean of the two leaflets' phosphate heights about it."""
    lo, hi = p_z.min(), p_z.max()
    cands = np.arange(lo, hi + 0.5, 0.5)

    def offsets(c):
        d = p_z - c
        if box:
            d = d - box * np.round(d / box)
        return d
    score = [np.sum((np.abs(offsets(c)) > 14) & (np.abs(offsets(c)) < 26)) for c in cands]
    c = cands[int(np.argmax(score))]
    d = offsets(c)
    up, down = d[(d > 10) & (d < 30)], d[(d < -10) & (d > -30)]
    if len(up) < 5 or len(down) < 5:
        return None
    return c + (up.mean() + down.mean()) / 2, up.mean() - down.mean()


def accessions(entry_path):
    """{UniProt accession: record} for every chain of the entry (the website's and RCSB's). Every chain, not only
    those the website marks membrane-spanning: that mark can be wrong (6F34's transporter is 'no membrane'), and
    the sequence matching decides which chains are in the snapshot."""
    d = json.load(open(entry_path))
    accs = set()
    for e in d.get('ref', {}).get('entities', []):
        accs.update(r['accession'] for r in e.get('refs', []) if r.get('db') == 'UniProt')
    rcsb = physiological.rcsb_uniprot(os.path.basename(entry_path)[-9:-5].upper())
    for found in (rcsb or {}).values():
        accs.update(found)
    # the full records (sequence and topological domains), as MemPrO fetches them
    records = {}
    for a in sorted(accs):
        for attempt in range(3):
            try:
                records[a] = uniprot_side.fetch(a)
                break
            except Exception:  # network, or an obsolete or merged accession
                time.sleep(2 * (attempt + 1))
    return records, rcsb is not None


def ligand_domain(chains, records):
    """(residues, median height) of the Cys-loop receptors' ligand-binding domain, over all chains. UniProt names the
    domain even where it gives no topology (Alka, DEG-3/DES-2, RDL, ELIC), and it is always outside the cell."""
    z = [h for c in chains for f in records[c['accession']].get('features', [])
         if f.get('type') == 'Domain' and str(f.get('description', '')).startswith(LIGAND_DOMAIN)
         for p, h in c['depths'].items()
         if (f['location']['start'].get('value') or 0) <= p <= (f['location']['end'].get('value') or 0)]
    return len(z), round(float(np.median(z)), 1) if z else None


def uniprot_chains(protein, xyz, records):
    """[(chain summary)], {agree, conflict, excluded}: MemPrO's UniProt scoring over the chains found in the backbone."""
    residues = []                       # (aa, z, CA xyz) in file order, one per residue
    seen = set()
    for (atom, res, num, ch, _), p in zip(protein, xyz):
        if atom == 'CA' and (ch, num) not in seen:
            seen.add((ch, num))
            residues.append((AA.get(res, 'X'), round(float(p[2]), 3), p))
    pieces, cur = [], []
    for r in residues:
        if cur and np.linalg.norm(r[2] - cur[-1][2]) > 4.3:
            pieces.append(cur)
            cur = []
        cur.append(r)
    if cur:
        pieces.append(cur)
    chains = []                          # {accession, depths: {uniprot position: z}, last}
    in_membrane = sum(abs(r[1]) < HALF for r in residues)
    for piece in pieces:
        found = {}
        for key, data in records.items():
            d = uniprot_side.map_depths([(aa, z) for aa, z, _ in piece], data['sequence']['value'])
            if d:
                found[key] = d
        if len(found) != 1:
            continue                     # short, unmatched or ambiguous piece: no evidence
        key, d = next(iter(found.items()))
        tm = sum(abs(r[1]) < HALF for r in piece)
        if chains and chains[-1]['accession'] == key and min(d) > chains[-1]['last']:
            chains[-1]['depths'].update(d)
            chains[-1]['tm'] += tm
        else:
            chains.append({'accession': key, 'depths': dict(d), 'tm': tm})
        chains[-1]['last'] = max(d)
    out, rows = [], []
    scored_in_membrane = 0               # membrane residues of chains whose topology was scored
    for c in chains:
        r = uniprot_side.score(records[c['accession']], c['depths'])
        rows += r
        if any(x['result'] in ('agree', 'conflict') for x in r):
            scored_in_membrane += c['tm']
        out.append({'accession': c['accession'], 'mapped': len(c['depths']),
                    'domains': [{'label': x['feature'].get('description'), 'expected_sign': x['expected_sign'],
                                 'median_z': x['median_z'], 'result': x['result']} for x in r]})
    counts = {k: sum(x['result'] == k for x in rows) for k in ('agree', 'conflict', 'excluded')}
    counts['membrane_coverage'] = round(scored_in_membrane / in_membrane, 2) if in_membrane else 0.0
    counts['ligand_domain'] = ligand_domain(chains, records)
    return out, counts


def membrane_evidence(records, chains):
    """Lineage and subcellular locations of the proteins whose topology was scored, for the membrane's name
    (compartments.py)."""
    scored = {c['accession'] for c in chains if any(d['result'] in ('agree', 'conflict') for d in c['domains'])}
    return [{'uniprot': a, 'lineage': (records[a].get('organism') or {}).get('lineage') or [],
             'locations': physiological.locations(records[a])} for a in sorted(scored)]


def orient(entry_path, storage):
    out = {'entry': os.path.basename(entry_path)[:-5], 'snapshot': SNAPSHOT.format(storage)}
    try:
        text = fetch_text(out['snapshot'])
    except urllib.error.HTTPError as e:
        if e.code != 404:
            raise
        try:                             # a baseline entry: decide from the system that was built instead
            text, out['snapshot'] = built_system(out['entry'])
        except Exception as err:
            return {**out, 'flip': None, 'source': None,
                    'reason': 'no simulation snapshot and no built system (%s)' % err}
        out['built'] = True
    box, protein, p_z = read_snapshot(text)
    m = midplane(p_z, box) if len(p_z) >= 10 else None
    if not protein or m is None:
        return {**out, 'flip': None, 'source': None, 'reason': 'no protein or no bilayer in the snapshot'}
    centre, pp = m
    xyz = np.array([a[4] for a in protein]) - [0, 0, centre]
    if box:
        xyz[:, 2] -= box * np.round(xyz[:, 2] / box)
    out['bilayer'] = {'centre_z': round(float(centre), 2), 'phosphate_separation': round(float(pp), 2)}

    records, rcsb_ok = accessions(entry_path)
    chains, counts = uniprot_chains(protein, xyz, records)
    out['uniprot'] = {'accessions': sorted(records), 'rcsb_checked': rcsb_ok, 'counts': counts, 'chains': chains,
                      'evidence': membrane_evidence(records, chains)}
    side, reasons, warning = membrane_side(xyz, [a[0] for a in protein], [a[1] for a in protein],
                                           [a[2] for a in protein], [a[3] for a in protein], HALF)
    out['rules'] = {'side': int(side), 'reasons': reasons, 'warning': warning}

    agree, conflict, cover = counts['agree'], counts['conflict'], counts['membrane_coverage']
    # UniProt decides when its domains all agree with one another and either they were scored on chains holding at
    # least half the residues inside the membrane, or there are at least UNANIMOUS_DOMAINS of them. The coverage rule
    # keeps a small partner subunit from deciding for the protein it binds; in a large complex most chains carry no
    # topology at all, so coverage stays low however good the evidence is (7TNK and 8WX4: 16 and 14 domains agreeing,
    # coverage 0.49). The same rule decides a new entry before it is built (tools/memprotmd-weekly/sidedness.py).
    total = agree + conflict
    if total >= 2 and not (agree and conflict) and (cover >= 0.5 or total >= UNANIMOUS_DOMAINS):
        flip = bool(conflict)
        if side and not warning and (side < 0) != flip:
            out['review'] = "MemPrO's rules decide the other way: " + '; '.join(reasons)
        return {**out, 'flip': flip, 'source': 'uniprot',
                'reason': f'UniProt topology: {agree} domain(s) agree with the snapshot, {conflict} conflict; '
                          f'the scored chains hold {cover:.0%} of the residues within the membrane'}
    n, height = counts['ligand_domain']
    if n >= LIGAND_RESIDUES and abs(height) > HALF:
        return {**out, 'flip': height < 0, 'source': 'uniprot',
                'reason': f'ligand-binding domain of a Cys-loop receptor ({n} residues) at {height} A: it is outside the cell'}
    if side and not warning:
        return {**out, 'flip': side < 0, 'source': 'rules', 'reason': '; '.join(reasons)}
    why = ('UniProt domains disagree' if agree and conflict else
           f'UniProt covers {cover:.0%} of the residues within the membrane' if total >= 2 else
           'no UniProt topology for these chains')
    return {**out, 'flip': None, 'source': None,
            'reason': f"{why}; MemPrO's rules: {warning or 'no decision'}"}


if __name__ == '__main__':
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    r = orient(sys.argv[1], sys.argv[2])
    json.dump(r, open(sys.argv[3], 'w'), indent=1)
    print(json.dumps({k: r[k] for k in ('entry', 'flip', 'source', 'reason')}))
