#!/usr/bin/env python3
"""Run orient.py over one shard of the website's entries.

Usage: orient_sweep.py INDEX_JSON ENTRIES_DIR SHARD SHARDS OUT.jsonl
Entries are taken in sorted ID order; shard k of n gets every n-th entry from k. One JSON line per entry (orient.py's
result: flip, source, reason, the UniProt and rule evidence, and 'review' where they disagree). Resumes from OUT.
An entry that fails is written with flip null and the error, so it is shown as the snapshot is.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'memprotmd-ready'))
import orient  # noqa: E402
import sweep  # noqa: E402

if __name__ == '__main__':
    if len(sys.argv) != 6:
        sys.exit(__doc__)
    index, folder, k, n, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    todo = sweep.entries(index)[k::n]
    done = set()
    if os.path.exists(out):
        done = {json.loads(l)['entry'] for l in open(out) if l.strip()}
    t0 = time.time()
    with open(out, 'a') as f:
        for i, (pdb, storage) in enumerate(todo, 1):
            entry = f'pdb_0000{pdb}'
            if entry in done:
                continue
            try:
                r = orient.orient(os.path.join(folder, entry + '.json'), storage)
            except Exception as e:
                r = {'entry': entry, 'flip': None, 'source': None,
                     'reason': f'error: {type(e).__name__}: {str(e)[:150]}'}
            f.write(json.dumps(r) + '\n')
            f.flush()
            if i % 50 == 0:
                print(f'{i}/{len(todo)} in {time.time() - t0:.0f} s', flush=True)
    print(f'shard {k}/{n}: {len(todo)} entries')
