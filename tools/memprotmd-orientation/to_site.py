#!/usr/bin/env python3
"""Turn an orientation manifest into the site's data/orientation.json, merging with what is already there.

Usage: to_site.py ORIENT.jsonl SITE_ORIENTATION.json [--note TEXT] [--side-note TEXT]

The site turns an entry over only on UniProt's topology: MemPrO's rules alone decide too little too often to move a
published picture, so a rules-sourced flip is recorded in the manifest and ignored here. 'side' (which side of the
snapshot is cytoplasmic, for the amino acid depth profiles) is written wherever UniProt decided without MemPrO's rules
contradicting it, flip or no flip.

Written as one line, as the file has always been. Entries not in the manifest are left exactly as they are, so a
sweep over part of the database (orient_sweep.py's ONLY) updates its own entries and touches nothing else.
"""
import json
import sys


def merge(rows, site):
    flip = dict(site.get('flip') or {})
    side = dict(site.get('side') or {})
    counts = {'flip added': 0, 'flip removed': 0, 'side added': 0, 'side changed': 0, 'side removed': 0}
    for r in rows:
        if r['flip'] is None and r['reason'].startswith(('error', 'no simulation snapshot')):
            continue                     # not read this time (a network failure, say): keep the decision there is
        e, uniprot = r['entry'], r['source'] == 'uniprot'
        want_flip = 'u' if (uniprot and r['flip']) else None
        if want_flip and e not in flip:
            counts['flip added'] += 1
        elif not want_flip and e in flip:
            counts['flip removed'] += 1
        flip[e] = want_flip
        want_side = ('+' if r['flip'] else '-') if (uniprot and not r.get('review')) else None
        if want_side and e not in side:
            counts['side added'] += 1
        elif want_side and side[e] != want_side:
            counts['side changed'] += 1
        elif not want_side and e in side:
            counts['side removed'] += 1
        side[e] = want_side
    return ({k: v for k, v in sorted(flip.items()) if v},
            {k: v for k, v in sorted(side.items()) if v}, counts)


if __name__ == '__main__':
    args = sys.argv[1:]
    note = side_note = None
    for k in ('--note', '--side-note'):
        if k in args:
            i = args.index(k)
            v = args[i + 1]
            del args[i:i + 2]
            if k == '--note':
                note = v
            else:
                side_note = v
    if len(args) != 2:
        sys.exit(__doc__)
    rows = [json.loads(l) for l in open(args[0]) if l.strip()]
    site = json.load(open(args[1]))
    flip, side, counts = merge(rows, site)
    out = {'about': note or site.get('about'), 'flip': flip,
           'side_about': side_note or site.get('side_about'), 'side': side}
    with open(args[1], 'w') as f:
        json.dump(out, f, separators=(',', ':'))
        f.write('\n')
    print(json.dumps({'manifest entries': len(rows), 'flip records': len(flip), 'side records': len(side), **counts}))
