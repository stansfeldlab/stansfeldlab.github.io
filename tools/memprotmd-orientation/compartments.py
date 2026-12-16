#!/usr/bin/env python3
"""The compartments either side of each entry's membrane, and the membrane's name, for the viewer's labels.

Only entries whose orientation UniProt decided (orient.py, source 'uniprot') are labelled. Their scored topological
domains say which compartment is on which side: MemPrO's convention puts cytoplasmic and mitochondrial-matrix
domains below, and extracellular, lumenal, periplasmic (inner membrane) and intermembrane-space domains above;
for an outer membrane the periplasm is below. A side is labelled only when domains on it were scored, so an entry
whose UniProt record annotates one side only gets one label.

The membrane's name comes from that pair and, where the pair alone does not tell (a lumen), from the chains' UniProt
subcellular locations (physiological.py's assignment manifest): a lumen is named after the organelle only when the
locations name exactly one organelle with a lumen. A cytoplasm-extracellular pair is the plasma membrane for
eukaryotes and the cell membrane for prokaryotes.

Output: {"about": ..., "entries": {entry: [snapshot -z label, snapshot +z label, membrane name]}}, in the
snapshot's own frame (before any flip), with '' for a side or name without evidence. The viewer turns the labels
over with the structure.

Usage: compartments.py ORIENTATION.jsonl ASSIGNMENTS.jsonl OUT.json
"""
import collections
import json
import sys

NAME = {'cytoplasmic': 'Cytoplasm', 'extracellular': 'Extracellular', 'periplasmic': 'Periplasm',
        'lumenal': 'Lumen', 'luminal': 'Lumen', 'mitochondrial matrix': 'Mitochondrial matrix',
        'mitochondrial intermembrane': 'Intermembrane space', 'mitochondrial intermembrane space': 'Intermembrane space'}
ORGANELLES = (('endoplasmic reticulum', 'ER'), ('golgi', 'Golgi'), ('lysosome', 'Lysosome'), ('endosome', 'Endosome'),
              ('vacuole', 'Vacuole'), ('thylakoid', 'Thylakoid'), ('melanosome', 'Melanosome'),
              ('peroxisome', 'Peroxisome'), ('vesicle', 'Vesicle'))


def sides(record):
    """(compartment below, compartment above) in UniProt's frame (cytoplasm down), from the scored domains."""
    count = {-1: collections.Counter(), 1: collections.Counter()}
    for chain in record['uniprot']['chains']:
        for d in chain['domains']:
            if d['result'] in ('agree', 'conflict') and d['expected_sign'] in count:
                name = NAME.get(str(d['label']).split(';')[0].strip().lower())
                if name:
                    count[d['expected_sign']][name] += 1
    pick = lambda c: c.most_common(1)[0][0] if c else ''
    return pick(count[-1]), pick(count[1])


def membrane(below, above, assignment):
    evidence = (assignment or {}).get('evidence') or []
    locations = [str(loc).lower() for e in evidence for loc in (e.get('locations') or [])]
    eukaryote = any('Eukaryota' in (e.get('lineage') or []) for e in evidence)
    pair = (below, above)
    if pair == ('Cytoplasm', 'Extracellular'):
        return below, above, 'Plasma membrane' if eukaryote else 'Cell membrane'
    if pair == ('Cytoplasm', 'Periplasm'):
        return below, above, 'Inner membrane'
    if pair == ('Periplasm', 'Extracellular'):
        return below, above, 'Outer membrane'
    if pair == ('Mitochondrial matrix', 'Intermembrane space'):
        return below, above, 'Mitochondrial inner membrane'
    if 'Lumen' in pair:
        found = {short for loc in locations if 'membrane' in loc for key, short in ORGANELLES if key in loc}
        if len(found) == 1:
            org = found.pop()
            lumen = org + ' lumen'
            return (lumen if below == 'Lumen' else below), (lumen if above == 'Lumen' else above), \
                (org + ' membrane' if below == 'Cytoplasm' or above == 'Cytoplasm' else '')
    return below, above, ''


def main(orientation, assignments, out):
    assign = {}
    for line in open(assignments):
        if line.strip():
            r = json.loads(line)
            assign[r['entry']] = r
    rows = {}
    for line in open(orientation):
        if line.strip():
            r = json.loads(line)
            rows[r['entry']] = r
    entries = {}
    for entry, r in sorted(rows.items()):
        if r.get('source') != 'uniprot' or r.get('flip') is None:
            continue
        below, above, name = membrane(*sides(r), assign.get(entry))
        if not (below or above):
            continue
        # into the snapshot's frame: an entry UniProt turns over has its 'below' compartment at the snapshot's +z
        lower, upper = (above, below) if r['flip'] else (below, above)
        entries[entry] = [lower, upper, name]
    json.dump({'about': "Compartments either side of the membrane, in each snapshot's own frame ([-z, +z, membrane]), "
                        "from the entry's UniProt topological domains (tools/memprotmd-orientation/compartments.py); "
                        "membrane names from the pair, and for a lumen from UniProt subcellular locations.",
               'entries': entries}, open(out, 'w'), separators=(',', ':'))
    print(f'{len(entries)} entries labelled')
    print(collections.Counter(tuple(sorted(v[:2])) + (v[2],) for v in entries.values()).most_common(25))


if __name__ == '__main__':
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
