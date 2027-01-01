#!/usr/bin/env python3
"""Experimental-structure overlay: classifies the components of each entry's deposited structure and places it in
the entry's simulated bilayer, for the 3D viewer's "Experimental structure" view.

For every entry it reads the deposited mmCIF from the PDB and the simulation's web_vis.pdb snapshot from file storage,
runs components/classify.py (biological assembly 1, superposed onto the snapshot) and writes:

  memprotmd/data/components/<entry>.json   transform into the snapshot's frame, flags, and every component with its
                                           class, confidence, reason and MVS selector
  memprotmd/data/components/<entry>.two.json   the same into the frame of its CCD2MD system in two membranes, for an entry
                                           simulated in one (tools/memprotmd-systems/lists/double.tsv)
  memprotmd/data/components/index.json     the entries that have one, so the viewer knows when to offer the view
  .github/memprotmd/components_state.json   which simulations went in, so a rebuild only runs when needed

Class names and colours: memprotmd/data/components/classes.json, shared with app.js.
A run stopped by --minutes writes OUT/partial; the workflow then starts itself again and carries on.

  python components.py SITE OUT [--force] [--limit=N] [--minutes=M] [--only=pdb_00001bl8,...]
"""
import gzip
import json
import os
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, 'components'))
import update as U  # noqa: E402  (base address, file naming, JSON helpers)
from residues import fetch, FOLDER  # noqa: E402  (download with a short timeout; entry -> storage folder)
import classify as C  # noqa: E402

RCSB = 'https://files.rcsb.org/download/%s.cif'
BUCKET = 'https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/'
BUILT = 'ccd2md/dppc'
TWO = '.two'
DOUBLE = os.path.join(HERE, '..', '..', 'tools', 'memprotmd-systems', 'lists', 'double.tsv')


def built_system(pid):
    """The entry's CCD2MD DPPC system as a PDB, with its beads named as the classifier expects (BB is the backbone,
    PO4 the lipid phosphate). For an entry with no MemProtMD simulation yet, this is the frame its files are in."""
    base = BUCKET + str(pid).lower() + '/'
    root = fetch(base + 'metadata.json')
    if not root:
        return None
    ref = (json.loads(root).get('datasets') or {}).get(BUILT)
    if not ref:
        return None
    meta = fetch(base + ref['metadata'])
    if not meta:
        return None
    meta = json.loads(meta)
    path = (meta.get('viewer') or {}).get('path')
    if not path or meta.get('status') != 'validated':
        return None
    raw = fetch(base + BUILT + '/' + path)
    if not raw:
        return None
    if raw[:2] == b'\x1f\x8b':
        raw = gzip.decompress(raw)
    out = []
    for line in raw.decode('utf-8', 'replace').splitlines():
        if line.startswith(('ATOM', 'HETATM')) and line[12:16].strip() == 'BB':
            line = line[:12] + ' CA ' + line[16:]
        out.append(line)
    return '\n'.join(out).encode()


def code(pid):
    p = str(pid).lower()
    return p[8:] if p.startswith('pdb_0000') else p


def build(pid, folder):
    """One entry's overlay file contents, or (None, reason)."""
    two = pid.endswith(TWO)
    pid = pid.removesuffix(TWO)
    snap = None if two else fetch(U.DATA + 'simulations/%s_default_dppc/files/structures/web_vis.pdb' % folder)
    kind = 'snapshot'
    if not snap or b'ATOM' not in snap:
        # an entry with no MemProtMD simulation yet (baseline, built by CCD2MD): its own built system is the frame
        snap, kind = built_system(pid), 'built system'
        if not snap or b'ATOM' not in snap:
            return None, 'no snapshot and no built system'
    cif = fetch(RCSB % code(pid))
    if not cif:
        return None, 'no mmCIF at the PDB'
    with tempfile.TemporaryDirectory() as tmp:
        s, e = os.path.join(tmp, 's.cif'), os.path.join(tmp, 'web_vis.pdb')
        open(s, 'wb').write(cif)
        open(e, 'wb').write(snap)
        asm = '1' if b'_pdbx_struct_assembly_gen' in cif else None
        try:
            out = C.classify_structure(s, e, 17.0, asm)
        except Exception as ex:   # one bad file must not stop the run
            return None, 'classifier failed: %s' % ex
    if not out.get('transform'):
        return None, 'no usable fit to the snapshot'   # nothing to lay over it, so no button
    out['entry'] = pid
    out['reference'] = kind
    return out, None


def work(args):
    pid, folder, deadline = args
    if deadline and time.time() > deadline:
        return pid, 'late', None
    out, why = build(pid, folder)
    return pid, out, why


def main(site, out, force=False, limit=None, minutes=None, only=None):
    idx = json.load(open(os.path.join(site, 'data', 'index.json')))
    pids, pending = sorted(r[0] for r in idx['pdb']), set(idx.get('pending') or [])
    with open(DOUBLE) as f:
        two = {U.site_id(line.split('	')[0]) for line in f if line.strip() and line[0] != '#'}
    pids += [p + TWO for p in pids if p in two and p not in pending]
    if only:
        pids = [p for p in pids if p.removesuffix(TWO) in only]
    if limit:
        pids = pids[:limit]
    FOLDER.update({U.site_id(c): c for c in (idx.get('shortFiles') or '').split()})
    base = os.path.join(site, 'data', 'components')
    state_path = os.path.join(HERE, 'components_state.json')
    state = U.load(state_path, {})
    stamp, builds = {}, (U.load(os.path.join(site, 'data', 'snapshot', 'index.json'), {}) or {}).get('entries') or {}
    for p in pids:
        if p in pending or p.endswith(TWO):        # its CCD2MD system, which can be built again
            stamp[p] = 'ccd2md %s|%s' % (builds.get(p.removesuffix(TWO), ''), C.VERSION)
            continue
        e = U.load(os.path.join(site, 'data', 'entries', p + '.json'), {}) or {}
        stamp[p] = '%s|%s' % (((e.get('sim') or {}).get('sim_complete_time')) or '', C.VERSION)
    todo = [p for p in pids if force or state.get(p) != stamp[p]]
    os.makedirs(out, exist_ok=True)
    for fn in ('partial', 'changed'):
        if os.path.exists(os.path.join(out, fn)):
            os.remove(os.path.join(out, fn))
    print('Components: %d of %d entries to build' % (len(todo), len(pids)), flush=True)
    if not todo:
        return False
    deadline = time.time() + minutes * 60 if minutes else None
    late, made, skipped = 0, 0, {}
    t0 = time.time()
    with ProcessPoolExecutor(12) as ex:   # mostly waiting on downloads, so more than the runner's cores
        for i, (p, res, why) in enumerate(ex.map(work, [(p, FOLDER.get(p, p), deadline) for p in todo], chunksize=4)):
            if res == 'late':
                late += 1
                continue
            path = os.path.join(base, p + '.json')
            if res is None:
                skipped[why] = skipped.get(why, 0) + 1
                if os.path.exists(path):
                    os.remove(path)
            else:
                U.dump(path, res)
                made += 1
            state[p] = stamp[p]
            if i % 200 == 0:
                print('Components: %d of %d done' % (i, len(todo)), flush=True)
    for p in list(state):   # entries no longer on the site
        if p not in stamp and not only and not limit:
            state.pop(p)
            if os.path.exists(os.path.join(base, p + '.json')):
                os.remove(os.path.join(base, p + '.json'))
    have = sorted(fn[:-5] for fn in os.listdir(base) if fn.startswith('pdb_') and fn.endswith('.json'))
    U.dump(os.path.join(base, 'index.json'), {'version': C.VERSION, 'entries': [p for p in have if not p.endswith(TWO)], 'two': [p.removesuffix(TWO) for p in have if p.endswith(TWO)]})
    with open(state_path, 'w') as f:
        json.dump(state, f, sort_keys=True, separators=(',', ':'))
    took = time.time() - t0
    print('Components: %d built, skipped %s; %.0f s for %d entries (%.1f s each)' % (
        made, skipped or 'none', took, len(todo) - late, took / max(1, len(todo) - late)))
    open(os.path.join(out, 'changed'), 'w').write(str(made))
    if late:
        open(os.path.join(out, 'partial'), 'w').write(str(late))
        print('Components: stopped at the time limit with %d entries still to build; the next run carries on' % late)
    return True


if __name__ == '__main__':
    a = [x for x in sys.argv[1:] if not x.startswith('--')]
    opt = dict(x[2:].split('=', 1) if '=' in x else (x[2:], '1') for x in sys.argv[1:] if x.startswith('--'))
    main(a[0], a[1], force='force' in opt, limit=int(opt['limit']) if 'limit' in opt else None,
         minutes=float(opt['minutes']) if 'minutes' in opt else None,
         only=set(opt['only'].split(',')) if 'only' in opt else None)
