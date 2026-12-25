#!/usr/bin/env python3
"""Which entries on the site were simulated with fewer subunits than the structure was deposited with.

For each entry the deposited biological assembly (assembly 1 at the RCSB PDB) says how many copies of each protein
the authors meant; the site's record says how many chains were simulated. An entry simulated with fewer is reported.
Antibody-type partners (Fab, nanobody and the rest, by the same pattern the builds use) are left out of the count,
as the builds leave them out.

Both comparisons are reported, because neither alone is enough. An entry can be short of its own deposited assembly
(bacteriorhodopsin 1C8R, deposited as the trimer and simulated as one chain), and an entry can match its deposition
and still be smaller than the protein's usual state (KcsA 6BY2, whose assembly 1 is one chain with its antibody).
The second list is a judgement for a person: a monomer can be deliberate.

Writes a TSV of every entry checked and a JSON summary; prints a markdown table of what it found.

Usage: sweep.py ENTRIES.tsv ENTRIES_DIR OUT_DIR [--limit N] [--only ID,ID]
"""
import argparse
import csv
import json
import os
import re
import statistics
import sys
import time
import urllib.error
import urllib.request
from collections import Counter, defaultdict

GRAPHQL = 'https://data.rcsb.org/graphql'
BINDER = re.compile(r'(?i)\b(?:fab|fv|scfv|nanobod(?:y|ies)|sybod(?:y|ies)|megabod(?:y|ies)|antibod(?:y|ies)|'
                    r'immunoglobulin|vhh|igg\d?)\b|(?<![A-Za-z])Nb(?=[0-9_\-])')
QUERY = '''query($ids: [String!]!) { entries(entry_ids: $ids) {
  rcsb_id
  polymer_entities { rcsb_id
    rcsb_polymer_entity { pdbx_description }
    rcsb_entity_source_organism { ncbi_scientific_name }
    rcsb_polymer_entity_container_identifiers { uniprot_ids } }
  assemblies { rcsb_id
    rcsb_assembly_info { polymer_entity_instance_count }
    polymer_entity_instances { rcsb_polymer_entity_instance_container_identifiers { entity_id } } } }
}'''
BATCH = 40


def fetch(ids, attempts=5):
    body = json.dumps({'query': QUERY, 'variables': {'ids': [i.upper() for i in ids]}}).encode()
    for attempt in range(attempts):
        try:
            req = urllib.request.Request(GRAPHQL, data=body, headers={'Content-Type': 'application/json',
                                                                      'User-Agent': 'memprotmd-assembly-sweep'})
            with urllib.request.urlopen(req, timeout=120) as r:
                d = json.load(r)
            if d.get('errors'):
                raise ValueError(str(d['errors'])[:200])
            return {e['rcsb_id'].upper(): e for e in d['data']['entries'] if e}
        except Exception:
            if attempt == attempts - 1:
                raise
            time.sleep(3 * (attempt + 1))


def expected(entry):
    """(protein chains in assembly 1 that are not an antibody-type partner, what each entity is), or (None, kinds).

    polymer_entity_instances lists the asymmetric unit's chains, while rcsb_assembly_info counts the assembly's, so
    the assembly repeats the asymmetric unit assembly_count / asu_count times (1K4C: 12 chains for 3, so 4 copies of
    one KcsA chain and two Fab chains). Where that is not a whole number the entities are not all repeated the same
    way and the count is left out rather than guessed.
    """
    kinds = {}
    for e in entry.get('polymer_entities') or []:
        eid = e['rcsb_id'].split('_')[-1]
        desc = ((e.get('rcsb_polymer_entity') or {}).get('pdbx_description') or '')
        accs = ((e.get('rcsb_polymer_entity_container_identifiers') or {}).get('uniprot_ids') or [])
        kinds[eid] = {'description': desc, 'uniprot': accs, 'binder': bool(BINDER.search(desc))}
    assemblies = entry.get('assemblies') or []
    if not assemblies:
        return None, kinds
    first = assemblies[0]
    asu = Counter()
    for inst in first.get('polymer_entity_instances') or []:
        eid = ((inst.get('rcsb_polymer_entity_instance_container_identifiers') or {}).get('entity_id'))
        if eid:
            asu[str(eid)] += 1
    total = (first.get('rcsb_assembly_info') or {}).get('polymer_entity_instance_count')
    if not asu or not total:
        return None, kinds
    copies, left = divmod(int(total), sum(asu.values()))
    if left or copies < 1:
        return None, kinds
    return copies * sum(n for eid, n in asu.items() if not kinds.get(eid, {}).get('binder')), kinds


def main(table, entries_dir, out_dir, limit=None, only=None):
    os.makedirs(out_dir, exist_ok=True)
    rows = list(csv.DictReader(open(table), delimiter='\t'))
    if only:
        want = {o.strip().upper() for o in only.split(',')}
        rows = [r for r in rows if r['pdb_code'].upper() in want]
    if limit:
        rows = rows[:limit]
    accessions = {}
    for r in rows:
        path = os.path.join(entries_dir, r['pdb_id'] + '.json')
        ref = json.load(open(path)).get('ref', {}) if os.path.exists(path) else {}
        accessions[r['pdb_code']] = tuple(sorted({x['accession'] for e in (ref.get('entities') or [])
                                                  for x in (e.get('refs') or []) if x.get('db') == 'UniProt'}))
    out, failed = [], {}
    codes = [r['pdb_code'] for r in rows]
    for i in range(0, len(codes), BATCH):
        chunk = codes[i:i + BATCH]
        try:
            got = fetch(chunk)
        except Exception as exc:
            failed.update({c: f'{type(exc).__name__}: {str(exc)[:80]}' for c in chunk})
            continue
        for r in rows[i:i + BATCH]:
            e = got.get(r['pdb_code'].upper())
            if not e:
                failed[r['pdb_code']] = 'not at the RCSB'
                continue
            want, kinds = expected(e)
            simulated = int(r['n_chains'] or 0)
            out.append({'pdb': r['pdb_code'], 'simulated_chains': simulated, 'assembly_chains': want,
                        'residues': int(r['n_protein_residues'] or 0),
                        'uniprot': ','.join(accessions.get(r['pdb_code'], ())),
                        'short_by': (want - simulated) if (want and simulated) else '',
                        'title': r['title'][:80]})
        if (i // BATCH) % 25 == 0:
            print(f'{i + len(chunk)}/{len(codes)}', flush=True)
    # fewer chains than the deposition: the objective list
    short = [r for r in out if isinstance(r['short_by'], int) and r['short_by'] > 0]
    # smaller than other entries of the same protein: a judgement, not an error
    by_acc = defaultdict(list)
    for r in out:
        if r['uniprot'] and r['residues']:
            by_acc[r['uniprot']].append(r)
    siblings = []
    for acc, members in by_acc.items():
        if len(members) < 3:
            continue
        med = statistics.median(m['residues'] for m in members)
        for m in members:
            ratio = med / m['residues']
            if ratio >= 1.6 and abs(ratio - round(ratio)) < 0.25 and round(ratio) <= 8 and m not in short:
                siblings.append({**m, 'factor': round(ratio), 'median_residues': int(med), 'entries_of_this_protein': len(members)})
    with open(os.path.join(out_dir, 'assembly_sweep.tsv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=['pdb', 'simulated_chains', 'assembly_chains', 'short_by', 'residues',
                                          'uniprot', 'title'], delimiter='\t')
        w.writeheader()
        w.writerows(out)
    json.dump({'checked': len(out), 'could_not_check': failed, 'short_of_the_deposited_assembly': short,
               'smaller_than_its_siblings': siblings},
              open(os.path.join(out_dir, 'assembly_sweep.json'), 'w'), indent=1)
    print(f'### Assembly sweep\n\n{len(out)} entries checked, {len(failed)} could not be checked.\n')
    print(f'**{len(short)} simulated with fewer chains than the deposited assembly.**\n')
    print('| Entry | Simulated | Deposited assembly | Short by | Title |\n|---|---|---|---|---|')
    for r in sorted(short, key=lambda r: -r['short_by'])[:60]:
        print(f"| [{r['pdb']}](https://www.rcsb.org/structure/{r['pdb']}) | {r['simulated_chains']} | "
              f"{r['assembly_chains']} | {r['short_by']} | {r['title'].replace('|', '/')} |")
    print(f"\n{len(siblings)} more are smaller than other entries of the same protein, which can be the authors' "
          f"choice (bacteriorhodopsin): see assembly_sweep.json.\n")
    print('| Protein | Entries | Factor |\n|---|---|---|')
    for acc, n in Counter(r['uniprot'] for r in siblings).most_common(15):
        print(f"| {acc} | {n} | {sorted({r['factor'] for r in siblings if r['uniprot'] == acc})} |")


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('table')
    ap.add_argument('entries')
    ap.add_argument('out')
    ap.add_argument('--limit', type=int)
    ap.add_argument('--only')
    a = ap.parse_args()
    main(a.table, a.entries, a.out, a.limit, a.only)
