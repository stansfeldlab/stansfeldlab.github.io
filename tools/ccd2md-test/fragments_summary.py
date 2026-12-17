#!/usr/bin/env python3
"""Summarise fragments_audit.py results (one JSON per entry, as JSON lines): fragments by length and class,
and breaks CG2AT does not see. Writes markdown to stdout.  Usage: fragments_summary.py RESULTS.jsonl"""
import collections
import json
import sys

BINS = [(1, 1), (2, 5), (6, 10), (11, 20), (21, 30)]
rows = [json.loads(l) for l in open(sys.argv[1]) if l.strip()]
ok = [r for r in rows if 'short_fragments' in r]
print(f'## Short fragments in the physiological set\n\n{len(rows)} entries; {len(ok)} audited; '
      f'{len(rows) - len(ok)} not audited ({collections.Counter(r.get("error", "")[:60] for r in rows if "short_fragments" not in r).most_common()}).\n')
classes = ['non-polymer', 'short polymer entity (<=30)', 'fragment of a longer polymer', 'partly matched', 'unmatched']
table = collections.defaultdict(collections.Counter)
entries = collections.defaultdict(set)
for r in ok:
    for f in r['short_fragments']:
        b = next(b for b in BINS if b[0] <= f['length'] <= b[1])
        table[b][f['class']] += 1
        entries[b].add(r['id'])
print('| length | ' + ' | '.join(classes) + ' | fragments | entries |')
print('|---' * (len(classes) + 3) + '|')
for b in BINS:
    print(f'| {b[0]}–{b[1]} | ' + ' | '.join(str(table[b][c]) for c in classes)
          + f' | {sum(table[b].values())} | {len(entries[b])} |')
cum = 0
print('\nEntries touched by a cut-off of "remove fragments of at most N residues":')
for b in BINS:
    cum_ids = set().union(*(entries[x] for x in BINS if x[1] <= b[1]))
    print(f'- N = {b[1]}: {len(cum_ids)} entries')
desc = collections.Counter()
for r in ok:
    for f in r['short_fragments']:
        if f['class'] in ('non-polymer', 'short polymer entity (<=30)'):
            desc[(f['class'], next((h['description'] for h in f['deposited'] if h), None))] += 1
print('\nWhat the non-protein and short-entity fragments are:')
for (c, d), n in desc.most_common(40):
    print(f'- {n} × {d} ({c})')
q = [(r['id'], b) for r in ok for b in r['breaks_below_cg2at_split']]
step = collections.Counter('missing residues' if (b['label_seq_step'] or 0) > 1 else
                           'consecutive' if b['label_seq_step'] == 1 else 'unknown' for _, b in q)
print(f'\n## Breaks CG2AT does not see (2.0 < C–N ≤ 3.5 Å)\n\n{len(q)} breaks in {len({i for i, _ in q})} entries; '
      f'by deposited numbering: {dict(step)}.')
