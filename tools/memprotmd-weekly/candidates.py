#!/usr/bin/env python3
"""Entries from a weekly membrane screen (.github/membrane-screen/replay_integral.py --release) to test with MemPrO.

Reads the screen's chain_evidence.jsonl and writes:
  candidates.tsv   smallest first, 'integral candidate' and 'needs review' entries not already on the MemProtMD site, with whether
                   each is a beta-barrel (run with MemPrO's outer-membrane thickness), its observed residues (in
                   the screen's assembly) and whether it is in Oxford's queue;
  incomplete.tsv   entries the screen could not finish ('awaiting prediction', 'input failure'): never counted as
                   negatives, for the next run to retry.

An entry holds a beta-barrel when it has at least half as many qualifying beta-strand spans as helical ones: the TOM
complexes have a barrel (Tom40) and as many helices, and need the thinner membrane too. A qualifying span is a
Transmembrane span (not Intramembrane), fully observed, whose structural check (if it needed one) passed; beta-strand
spans are UniProt's 'Beta stranded' and DeepTMHMM2's 'beta strand'. On the published entries of the full-PDB screen
this picks out all 324 beta-barrels of the MemPrO calibration set. Of 11,838 candidates in the weekly screens to
30 December 2026, 402 have any beta-strand span: 385 have more strands than helices, and of the other 17 this adds 12 TOM
complexes (8B4I and 8HCO were built at 28 A) and 8ZAR. The four left out are TolC-type pumps that cross both membranes, with
2.5 to 3 helices per strand: they need MemPrO's -dm rather than either thickness.

Usage: candidates.py CHAIN_EVIDENCE.jsonl OUTDIR
"""
import csv
import json
import os
import sys


def spans(record):
    helix = beta = 0
    for chain in record['chains'].values():
        for e in chain['evidence']:
            if e['kind'] == 'Intramembrane' or e['observed'] != e['length'] or not e['observed']:
                continue
            if e.get('structural_check', {}).get('status', 'geometry supported') != 'geometry supported':
                continue
            if e['kind'] == 'beta strand' or e.get('description', '').startswith('Beta'):
                beta += 1
            elif e['kind'] in ('helix', 'Transmembrane'):
                helix += 1
    return helix, beta


def fragment(record):
    """'needs review' only for part of a membrane span, on chains DeepTMHMM2 calls globular: 31AM's Abeta42 holds 8 of
    the 21 residues of the amyloid precursor's helix, and MemPrO inserts the fibril's greasy surface all the same."""
    weak = [c for c in record['chains'].values() if c['call'] == 'needs review']
    return record['call'] == 'needs review' and bool(weak) and all(
        (c.get('prediction') or {}).get('type') == 'Globular' for c in weak)


def main(evidence, outdir):
    os.makedirs(outdir, exist_ok=True)
    rows, incomplete = [], []
    for line in open(evidence):
        r = json.loads(line)
        if r['call'] in ('awaiting prediction', 'input failure'):
            incomplete.append(dict(pdb=r['pdb'].lower(), call=r['call'], error=r.get('error', '')))
            continue
        if r['call'] not in ('integral candidate', 'needs review') or r['published']:
            continue
        helix, beta = spans(r)
        residues = sum(c.get('observed_residues', 0) for c in r['chains'].values())
        rows.append(dict(pdb=r['pdb'].lower(), call=r['call'], barrel=int(beta > 0 and helix <= 2 * beta), helical_spans=helix,
                         beta_spans=beta, residues=residues, oxford_queue=r['pipeline'], title=r['title'],
                         fragment=int(fragment(r))))
    rows.sort(key=lambda r: (r['residues'], r['pdb']))      # smallest first: the screen and the builds keep this order
    for name, data, fields in (('candidates.tsv', rows, ['pdb', 'call', 'barrel', 'helical_spans', 'beta_spans',
                                                          'residues', 'oxford_queue', 'title', 'fragment']),
                               ('incomplete.tsv', incomplete, ['pdb', 'call', 'error'])):
        with open(os.path.join(outdir, name), 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=fields, delimiter='\t')
            w.writeheader()
            w.writerows(data)
    print(f'{len(rows)} to test ({sum(r["call"] == "integral candidate" for r in rows)} integral candidates, '
          f'{sum(r["barrel"] for r in rows)} beta-barrels); {len(incomplete)} incomplete')


if __name__ == '__main__':
    main(*sys.argv[1:3])
