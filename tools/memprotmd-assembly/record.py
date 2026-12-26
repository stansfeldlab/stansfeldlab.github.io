#!/usr/bin/env python3
"""Turn a sweep's result (sweep.py's assembly_sweep.json) into a dated table to keep in the repository.

The point is a record to work from later: which entries were simulated with fewer subunits than the structure was
deposited with, sorted into what is worth rebuilding and what is not. Groups:

  rebuild        the deposited assembly has at most GROUP_SMALL chains and at least 2 are missing: AcrB simulated as
                 one chain of the trimer, KcsA as one of four
  check first    exactly one chain missing, which is often a partner the builds drop on purpose, or an assembly that
                 only software defined, which can be crystal packing
  too large      more than GROUP_SMALL chains in the assembly: virus capsids, filamentous phage, photosystem
                 supercomplexes, where simulating the whole assembly in one bilayer is not the point
  judgement      the entry matches its own deposition but is smaller than other structures of the same protein
                 (bacteriorhodopsin as a monomer): the depositors' choice, for a person to decide

Usage: record.py SWEEP.json OUTDIR DATE
"""
import collections
import json
import os
import sys

GROUP_SMALL = 12


def group(short, siblings):
    def author(r):      # an assembly only software found can be crystal packing
        return 'author' in r.get('defined_by', '')
    small = [r for r in short if (r['assembly_chains'] or 0) <= GROUP_SMALL]
    rebuild = [r for r in small if r['short_by'] >= 2 and author(r)]
    check = [r for r in small if not (r['short_by'] >= 2 and author(r))]
    large = [r for r in short if (r['assembly_chains'] or 0) > GROUP_SMALL]
    return [('rebuild', rebuild), ('check first', check), ('too large', large), ('judgement', siblings)]


def main(path, outdir, date):
    d = json.load(open(path))
    os.makedirs(outdir, exist_ok=True)
    groups = group(d['short_of_the_deposited_assembly'], d['smaller_than_its_siblings'])
    rows = []
    for name, members in groups:
        for r in members:
            rows.append({'group': name, 'pdb': r['pdb'], 'simulated_chains': r['simulated_chains'],
                         'assembly_chains': r.get('assembly_chains') or '',
                         'usual_for_this_protein': r.get('median_residues', ''), 'short_by': r.get('short_by', ''),
                         'factor': r.get('factor', ''), 'defined_by': r.get('defined_by', ''), 'uniprot': r['uniprot'], 'title': r['title']})
    import csv
    with open(os.path.join(outdir, f'{date}-assembly-sweep.tsv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]) if rows else ['group'], delimiter='\t')
        w.writeheader()
        w.writerows(rows)
    out = [f'# Assembly sweep, {date}', '',
           f"{d['checked']} entries checked against the chains of their deposited biological assembly "
           f"(tools/memprotmd-assembly/sweep.py); {len(d['could_not_check'])} could not be checked.", '',
           '| Group | Entries | What it means |', '|---|---|---|']
    meaning = {'rebuild': 'at most %d chains in the assembly and 2 or more missing: worth rebuilding from a template'
                          % GROUP_SMALL,
               'check first': 'one chain missing (often a partner the builds drop on purpose), or an assembly only software defined',
               'too large': 'capsids, filamentous phage, photosystem supercomplexes: not one bilayer',
               'judgement': "matches its own deposition but smaller than other structures of the same protein"}
    for name, members in groups:
        out.append(f'| {name} | {len(members)} | {meaning[name]} |')
    for name, members in groups:
        if not members:
            continue
        out += ['', f'## {name} ({len(members)})', '']
        by = collections.Counter(r['uniprot'] for r in members)
        out += ['| Protein (UniProt) | Entries | Example | Simulated | Deposited assembly |', '|---|---|---|---|---|']
        for acc, n in by.most_common(40):
            e = next(r for r in members if r['uniprot'] == acc)
            out.append(f"| {acc or '-'} | {n} | [{e['pdb']}](https://www.rcsb.org/structure/{e['pdb']}) | "
                       f"{e['simulated_chains']} | {e.get('assembly_chains') or '-'} |")
        if len(by) > 40:
            out.append(f'| ... | {len(members) - sum(n for _, n in by.most_common(40))} more | | | |')
    out += ['', 'Every entry, with its counts, is in the TSV beside this file.', '']
    open(os.path.join(outdir, f'{date}-assembly-sweep.md'), 'w').write('\n'.join(out))
    print('\n'.join(out[:12]))
    print(f'\n{len(rows)} entries recorded in {outdir}')


if __name__ == '__main__':
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
