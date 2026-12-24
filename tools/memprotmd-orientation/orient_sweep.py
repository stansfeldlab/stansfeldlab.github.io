#!/usr/bin/env python3
"""Run orient.py over one shard of the website's entries.

Usage: orient_sweep.py INDEX_JSON ENTRIES_DIR SHARD SHARDS OUT.jsonl [ONLY]
ONLY narrows the sweep to some of the entries: the word 'pending' for the baseline entries (no MemProtMD simulation
yet, so orient.py reads the system that was built instead of a snapshot), or a list of four-character IDs.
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
    if len(sys.argv) not in (6, 7):
        sys.exit(__doc__)
    index, folder, k, n, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    todo = sweep.entries(index)
    only = sys.argv[6].strip() if len(sys.argv) == 7 else ''
    if only:
        if only == 'pending':
            want = {e[-4:] for e in json.load(open(index)).get('pending', [])}
        else:
            want = {w[-4:].lower() for w in only.replace(',', ' ').split()}
        todo = [t for t in todo if t[0].lower() in want]
        if not todo:
            sys.exit('none of the requested entries are in the index')
    todo = todo[k::n]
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
