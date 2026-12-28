#!/usr/bin/env python3
"""Select the entries of "MemProtMD systems" (or "systems assemble") runs that are ready to publish.

The baseline output of an entry is MemPrO, MemPrOD and CCD2MD in DPPC; a physiological system is added where a
verified preset applies. So an entry is selected when its DPPC build passed and was assembled ('staged'), whether
or not it has a physiological system. Every CCD2MD build that is staged must also pass the fit checks, as the
publish workflow validates every staged dataset of an entry:

  * the deposited structure: Calpha RMSD after superposition at most 1 A (sequence kept, chains where they belong);
  * the MemProtMD snapshot, where the entry has one: Calpha RMSD under 1 A. With --core, a build also passes when its
    core fit (pairs within 4 A of each other after a robust superposition) is under 1 A on at least 90% of residues,
    for entries whose old snapshot has a chain wrapped across the periodic box.

A physiological build that failed, or an entry with no verified preset, leaves the physiological dataset 'failed'
or 'pending': it can be added later (publish.py --add). An entry whose staged physiological build fails a fit check
is held back as a whole for review rather than published without it.

Usage: select_entries.py SYSTEMS_ROOT OUT.json [--core] [--exclude ID,ID]
SYSTEMS_ROOT holds one folder per systems run, each with plan/<id>-assemble.json and out/pdb/pdb_0000<id>/ as the
systems artifact has them. OUT.json gets {run: [ids]}; a reason for every entry left out is printed and written to
OUT.json's folder as held.tsv.
"""
import argparse
import collections
import glob
import json
import os

LIMIT = 1.0           # A
CORE_FRACTION = 0.9


def snapshot_ok(report, core):
    """(ok, value) for one build's fit to the MemProtMD snapshot; ok is None when the entry has no snapshot."""
    fit = report.get('snapshot_fit') or {}
    rmsd = fit.get('rmsd', report.get('ca_rmsd_to_snapshot'))
    if rmsd is None:
        return None, None
    if rmsd < LIMIT:
        return True, rmsd
    if core and fit.get('core_rmsd') is not None and fit['core_rmsd'] < LIMIT and \
            (fit.get('core_fraction') or 0) >= CORE_FRACTION:
        return True, f"{rmsd} (core {fit['core_rmsd']} on {round(100 * fit['core_fraction'], 1)}%)"
    return False, rmsd


def check_build(entry_dir, name, report, core):
    """None if the staged build NAME passes both fit checks, else the reason."""
    meta = json.load(open(os.path.join(entry_dir, name, 'metadata.json')))
    dep = ((meta.get('build') or {}).get('ccd2md') or {}).get('ca_rmsd_to_deposited')
    if dep is None:
        return f'{name}: no fit to the deposited structure'
    pose = ((meta.get('build') or {}).get('ccd2md') or {}).get('pose_check') or {}
    if pose.get('ok') is False:
        return f"{name}: pose: {'; '.join(pose.get('reasons', []))}"
    kin = ((meta.get('build') or {}).get('ccd2md') or {}).get('kin_check') or {}
    if kin.get('ok') is False:
        return f"{name}: the other way up to related builds ({' '.join(kin['disagree'])})"
    if dep > LIMIT:
        return f'{name}: deposited fit {dep} A'
    ok, value = snapshot_ok(report or {}, core)
    if ok is False:
        return f'{name}: snapshot fit {value} A'
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('root')
    ap.add_argument('out')
    ap.add_argument('--core', action='store_true', help='accept a core fit under 1 A on at least 90%% of residues')
    ap.add_argument('--exclude', default='', help='IDs to leave out, comma separated (with the reason in the review)')
    a = ap.parse_args()
    exclude = {x.strip().lower() for x in a.exclude.split(',') if x.strip()}
    sel, held, seen = collections.defaultdict(list), [], set()
    kinds = collections.Counter()
    # the newest run of an entry wins (a re-assembly replaces the original run's report)
    reports = sorted(glob.glob(os.path.join(a.root, '*', 'plan', '*-assemble.json')), key=lambda f: f.split(os.sep)[-3],
                     reverse=True)
    for f in reports:
        run = f.split(os.sep)[-3]
        e = os.path.basename(f).split('-')[0]
        if e in seen:
            continue
        seen.add(e)
        try:
            d = json.load(open(f))
        except ValueError:
            held.append((e, run, 'not assembled (the DPPC build did not pass)'))
            continue
        entry_dir = os.path.join(a.root, run, 'out', 'pdb', f'pdb_0000{e}')
        ds = d.get('datasets', {})
        if e in exclude:
            held.append((e, run, 'excluded'))
            continue
        # a physiological system for a published entry (assemble.py --saved): only that one is new, and only it is checked
        if ds.get('ccd2md/dppc') == 'published' and os.path.isdir(entry_dir):
            bad = (check_build(entry_dir, 'ccd2md/physiological', d.get('ccd2md_physiological'), a.core)
                   if ds.get('ccd2md/physiological') == 'staged' else 'physiological build not staged')
            if bad:
                held.append((e, run, bad))
            else:
                kinds['physiological, added to a published entry'] += 1
                sel[run].append(e)
            continue
        if not os.path.isdir(entry_dir) or ds.get('ccd2md/dppc') != 'staged':
            held.append((e, run, 'DPPC build not staged'))
            continue
        if ds.get('mempro') != 'staged' or ds.get('memprod') != 'staged':
            held.append((e, run, 'MemPrO or MemPrOD not staged'))
            continue
        problems = [p for p in (check_build(entry_dir, 'ccd2md/dppc', d.get('ccd2md_dppc'), a.core),
                                check_build(entry_dir, 'ccd2md/physiological', d.get('ccd2md_physiological'), a.core)
                                if ds.get('ccd2md/physiological') == 'staged' else None) if p]
        if problems:
            held.append((e, run, '; '.join(problems)))
            continue
        kinds['DPPC and physiological' if ds.get('ccd2md/physiological') == 'staged'
              else f"DPPC only (physiological {ds.get('ccd2md/physiological', 'pending')})"] += 1
        sel[run].append(e)
    sel = {r: sorted(v) for r, v in sorted(sel.items())}
    json.dump(sel, open(a.out, 'w'), indent=1)
    with open(os.path.join(os.path.dirname(os.path.abspath(a.out)), 'held.tsv'), 'w') as h:
        h.write('id\trun\treason\n')
        for row in sorted(held):
            h.write('\t'.join(row) + '\n')
    print(f'{len(seen)} entries with an assembly report; selected {sum(map(len, sel.values()))} from {len(sel)} runs')
    for k, n in kinds.most_common():
        print(f'  {n} {k}')
    reasons = collections.Counter(r.split(':')[0] if ':' in r else r for _, _, r in held)
    print(f'held back {len(held)}: ' + ', '.join(f'{n} {k}' for k, n in reasons.most_common()))


if __name__ == '__main__':
    main()
