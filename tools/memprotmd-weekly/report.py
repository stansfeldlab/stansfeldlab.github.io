#!/usr/bin/env python3
"""Collect the weekly MemPrO insertion results into lists and a review table.

Reads candidates.tsv (candidates.py) and RESULTS/<id>/insertion.json or error.txt (mempro_one.sh). Writes
continue.txt, hold.txt, stop.txt and failed.txt (one ID per line), insertion.tsv, and a markdown table on stdout
(for the job summary).

Usage: report.py CANDIDATES.tsv INCOMPLETE.tsv RESULTS OUTDIR RELEASES
"""
import csv
import json
import os
import re
import sys


UNIT = r'(?:monomers?|protomers?|subunits?)'
EXPANDED = r'symmetry[- ]expan'


def title_hold(title):
    """Why an entry is left for a person whatever MemPrO says, from its title, or None."""
    if re.search(r'fibril', title, re.I):
        return 'a fibril (amyloid), not a membrane protein, by its title'      # 31AM
    if re.search(f'{UNIT}.*{EXPANDED}|{EXPANDED}.*{UNIT}', title, re.I):
        return 'one subunit of an oligomer (symmetry expansion), by its title'  # SthK, 35VD and nine others
    return None


def broken(rows):
    """The entries that failed in one of the pipeline's own steps, or None if that is not enough to call the run faulty. On 30
    December 2026 a file missing from the checkout failed every helical protein of two weeks, and the runs were green."""
    own = [r['pdb'] for r in rows if r['decision'] == 'failed' and r['reason'] in ('curved', 'insertion', 'sidedness', 'ptm residues', 'prepare')]
    return own if len(own) >= 2 or own and len(own) == len(rows) else None


def main(candidates, incomplete, results, outdir, releases):
    os.makedirs(outdir, exist_ok=True)
    rows = []
    for c in csv.DictReader(open(candidates), delimiter='\t'):
        d = os.path.join(results, c['pdb'])
        r = dict(c)
        if os.path.isfile(os.path.join(d, 'insertion.json')):
            ins = json.load(open(os.path.join(d, 'insertion.json')))
            r.update(decision=ins['call'], reason=ins['reason'], setting=ins['setting'],
                     membrane_residues=ins['membrane_residues'], energy=ins['potential_energy'],
                     energy_per_residue=ins['energy_per_membrane_residue'], crossings=ins['crossings'])
        ready = os.path.join(d, 'prepared.pdb')
        if os.path.isfile(ready):      # the assembly that is built
            r['built_residues'] = sum(line[:4] == 'ATOM' and line[12:16] == ' CA ' for line in open(ready))
        sd = os.path.join(d, 'sidedness.json')
        if os.path.isfile(sd):
            s = json.load(open(sd))
            r.update(sidedness=('turned over' if s['flip'] else 'kept') + ' (' + s['side_evidence'] + ')',
                     sidedness_review=s.get('review', ''))
        else:
            err = os.path.join(d, 'error.txt')
            r.update(decision='failed', reason=open(err).readline().strip() if os.path.isfile(err) else 'no result')
        why = title_hold(r['title'])
        if not why and r.get('fragment') == '1':
            why = 'only part of a membrane span in the structure, and predicted globular'
        # the screen's weak calls that MemPrO passed, November-December 2026: 31AM (a fibril) +0.09 and 24HO (a phage
        # baseplate) +0.23 per membrane residue; the membrane proteins 38AQ, 38FE, 45IA and 45IB -0.13 to -0.38
        if not why and r['call'] == 'needs review' and float(r.get('energy_per_residue') or 0) >= 0:
            why = 'weak evidence in the screen, and MemPrO energy not below zero'
        if why and r['decision'] == 'continue':
            r.update(decision='hold', reason=why)
        rows.append(r)
    fields = ['pdb', 'call', 'decision', 'reason', 'barrel', 'setting', 'membrane_residues', 'energy',
              'energy_per_residue', 'crossings', 'sidedness', 'sidedness_review', 'built_residues', 'oxford_queue', 'title']
    with open(os.path.join(outdir, 'insertion.tsv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)
    for decision in ('continue', 'hold', 'stop', 'failed'):
        with open(os.path.join(outdir, decision + '.txt'), 'w') as f:
            f.writelines(r['pdb'] + '\n' for r in rows if r['decision'] == decision)
    carried = list(csv.DictReader(open(incomplete), delimiter='\t')) if os.path.isfile(incomplete) else []
    count = lambda d: sum(r['decision'] == d for r in rows)
    print(f'### Weekly new membrane proteins: release {releases}\n')
    print(f'{len(rows)} entries tested with MemPrO: **{count("continue")} continue**, **{count("hold")} hold for '
          f'review**, {count("stop")} stop, {count("failed")} failed. {len(carried)} entries the screen could not '
          f'finish (retried next run).\n')
    order = {'hold': 0, 'continue': 1, 'failed': 2, 'stop': 3}
    print('| Entry | Screen | MemPrO | Why | Barrel | Which way up | Oxford queue | Title |')
    print('|---|---|---|---|---|---|---|---|')
    for r in sorted(rows, key=lambda r: (order[r['decision']], r['pdb'])):
        link = f'[{r["pdb"].upper()}](https://www.rcsb.org/structure/{r["pdb"].upper()})'
        title = r['title'].replace('|', '/')[:90]
        print(f'| {link} | {r["call"]} | **{r["decision"]}** | {r["reason"]} | {"yes" if r["barrel"] == "1" else ""} '
              f'| {r.get("sidedness", "")}{" (review)" if r.get("sidedness_review") else ""} '
              f'| {r["oxford_queue"]} | {title} |')
    if carried:
        print('\nNot finished by the screen: ' + ', '.join(f'{c["pdb"].upper()} ({c["call"]})' for c in carried))
    if broken(rows):
        print('::error::the pipeline itself failed for ' + ', '.join(broken(rows)), file=sys.stderr)
        sys.exit(1)


if __name__ == '__main__':
    main(*sys.argv[1:6])
