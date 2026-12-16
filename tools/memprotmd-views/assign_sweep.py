#!/usr/bin/env python3
"""Run physiological.py's assignment over one shard of the website's entries.

Usage: assign_sweep.py ENTRIES_DIR SHARD SHARDS OUT.jsonl
Entries are taken in sorted file order; shard k of n gets every n-th entry from k. One JSON line per entry (the
assignment: status, preset, leaflets, source, evidence, reason). Only presets with a verified source are assigned
(physiological.SOURCES); everything else stays pending with its reason.
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import physiological  # noqa: E402

if __name__ == '__main__':
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    folder, k, n, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    files = sorted(f for f in os.listdir(folder) if f.startswith('pdb_') and f.endswith('.json'))[k::n]
    done = set()
    if os.path.exists(out):    # resume
        done = {json.loads(l)['entry'] for l in open(out) if l.strip()}
    t0 = time.time()
    with open(out, 'a') as f:
        for i, name in enumerate(files, 1):
            if name[:-5] in done:
                continue
            try:
                r = physiological.assign(os.path.join(folder, name))
            except Exception as e:
                r = {'entry': name[:-5], 'status': 'pending', 'preset': None, 'evidence': [],
                     'reason': f'error: {type(e).__name__}: {str(e)[:150]}'}
            f.write(json.dumps(r) + '\n')
            f.flush()
            if i % 100 == 0:
                print(f'{i}/{len(files)} in {time.time() - t0:.0f} s', flush=True)
    print(f'shard {k}/{n}: {len(files)} entries')
