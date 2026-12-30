#!/usr/bin/env python3
"""Choose the next batch of existing MemProtMD entries to give CCD2MD systems (memprotmd-fill.yml runs this on a timer).

There is no list to maintain. An entry is done when the bucket has its metadata.json, and it has been tried when its ID
is in the name of a "MemProtMD fill" run, so a missed or cancelled tick loses nothing. Each entry is tried once; those
tried and not published are counted in the summary, for a second pass once the reasons are known.

Nothing is started while
  * the pipeline for the latest Wednesday is running or queued: new structures come first. While past weeks are being
    screened (tools/memprotmd-backfill) the two share the machines: one batch goes alongside, whatever they build;
  * two batches are already going (one until the first has finished), or other builds leave no room for another:
    a batch builds SLOTS entries at a time, and all builds together keep to MACHINES of GitHub's 20;
  * fewer than half of the builds of the last two finished batches succeeded: that is a fault, not bad luck. The run
    then fails, and stays stopped until it is started by hand with 'resume'.

Newest releases first. Left out: entries listed as CCD2MD-only (baseline.json) or taken off the site (not_listed.json),
and those the newest assembly sweep puts under 'rebuild' or 'too large', whose MemProtMD protein is only part of the
deposited assembly, and those in hold.json: published systems are never overwritten, so they wait for the right
assembly. Entries that cross two membranes (memprotmd-systems/lists/double.tsv) are built from the deposited assembly,
in runs of their own: one of them here would stop its whole batch. Entries over LARGE residues wait too, for a local build or a later pass. The sweep's 'check first' and 'judgement'
groups go last, which leaves time for someone to look at those.

Usage: fill.py ENTRIES.tsv SITE_CONFIG_DIR FINDINGS_DIR OUT.json [--resume]     (GH_TOKEN and GITHUB_REPOSITORY set)
"""
import csv
import glob
import json
import os
import re
import subprocess
import sys
import urllib.error
import urllib.request

START = '2026-12-26'
BATCH = 20
LANES = 2
SLOTS = 7            # as max-parallel for a fill run in memprotmd-systems.yml
MACHINES = 18
WEEKLY_FROM = '2026-08-05'
LARGE = 2000
BUCKET = 'https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_0000%s/metadata.json'
TITLE = 'MemProtMD fill: '


def candidates(table, config, findings):
    """The IDs to build, in order, and {reason: number} of those left out."""
    skip = {}
    for e in json.load(open(os.path.join(config, 'baseline.json'))):
        skip[e.lower()] = 'already CCD2MD'
    for e in json.load(open(os.path.join(config, 'not_listed.json'))):
        skip[e.lower()] = 'off the site'
    newest = sorted(glob.glob(os.path.join(findings, '*-assembly-sweep.tsv')))[-1]
    for r in csv.DictReader(open(newest), delimiter='\t'):
        if r['group'] in ('rebuild', 'too large'):
            skip.setdefault(r['pdb'].lower(), 'part of its assembly')
    for e, why in json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'hold.json'))).items():
        skip.setdefault(e, 'on hold')
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'memprotmd-systems', 'lists', 'double.tsv')) as f:
        for r in csv.DictReader((l for l in f if l[0] != '#'), delimiter='\t'):
            skip.setdefault(r['id'], 'in two membranes')
    doubtful = {r['pdb'].lower() for r in csv.DictReader(open(newest), delimiter='\t')
                if r['group'] in ('check first', 'judgement')}
    rows, left = [], {}
    for r in csv.DictReader(open(table), delimiter='\t'):
        e = r['pdb_code'].lower()
        if e in skip:
            left[skip[e]] = left.get(skip[e], 0) + 1
        elif int(r['n_protein_residues'] or 0) > LARGE:
            left['over %d residues' % LARGE] = left.get('over %d residues' % LARGE, 0) + 1
        else:
            rows.append((e in doubtful, r['released'] or '', e))
    rows.sort(key=lambda x: x[2])
    rows.sort(key=lambda x: x[1], reverse=True)
    rows.sort(key=lambda x: x[0])
    return [e for _, _, e in rows], left


def decide(fill_runs, weekly, others, rates, resume, past=False):
    """(number of batches to start, why). fill_runs are the statuses of the fill runs, newest first; others is
    the number of builds going or waiting outside the fill batches; past: a past week is being screened."""
    active = sum(s != 'completed' for s in fill_runs)
    if weekly:
        return 0, 'waiting for the weekly pipeline'
    if len(rates) >= 1 and sum(ok for ok, _ in rates) * 2 < sum(n for _, n in rates) and not resume:
        return -1, 'stopped: fewer than half of the last builds succeeded'
    lanes = LANES if active < len(fill_runs) and not past else 1
    room = (1 if past else min(lanes, (MACHINES - others) // SLOTS)) - active
    return max(0, room), f'{active} of {lanes} batches running, {others} other builds'


def is_past(title):
    """Whether a weekly run is the backfill's: its name gives only release dates before the weekly pipeline's own. A rebuild
    of published entries (its 'again') shares the machines in the same way."""
    if title.startswith('MemProtMD rebuild'):
        return True
    dates = re.findall(r'\d{4}-\d{2}-\d{2}', title)
    return bool(dates) and max(dates) < WEEKLY_FROM


def api(path, jq):
    out = subprocess.run(['gh', 'api', '--paginate', f"repos/{os.environ['GITHUB_REPOSITORY']}/{path}", '--jq', jq],
                         capture_output=True, text=True, check=True).stdout
    return [line.split('\t') for line in out.splitlines()]


def months(start, today):
    """Date ranges for the run search, which returns at most 1,000 runs each."""
    y, m = int(start[:4]), int(start[5:7])
    while f'{y}-{m:02d}' <= today[:7]:
        yield f'{y}-{m:02d}-01..{y}-{m:02d}-31' if m in (1, 3, 5, 7, 8, 10, 12) else \
            f'{y}-{m:02d}-01..{y}-{m:02d}-{28 if m == 2 else 30}'
        y, m = (y + 1, 1) if m == 12 else (y, m + 1)


def published(e):
    try:
        urllib.request.urlopen(urllib.request.Request(BUCKET % e, method='HEAD'), timeout=60).close()
        return True
    except urllib.error.HTTPError as x:
        if x.code in (403, 404):
            return False
        raise


def main(table, config, findings, out, resume):
    import datetime
    today = datetime.date.today().isoformat()
    runs = []
    for span in months(START, today):
        runs += api(f'actions/workflows/memprotmd-systems.yml/runs?per_page=100&created={span}',
                    '.workflow_runs[]|[.id,.status,.created_at,.display_title]|@tsv')
    runs.sort(key=lambda r: r[2], reverse=True)
    fills = [r for r in runs if r[3].startswith(TITLE)]
    weekly = api('actions/workflows/memprotmd-weekly.yml/runs?per_page=10&created=%3E' + START, '.workflow_runs[]|[.id,.status,.display_title]|@tsv')
    others = 0
    for r in runs:
        if r[1] != 'completed' and not r[3].startswith(TITLE):
            jobs = [j for j in api(f'actions/runs/{r[0]}/jobs?per_page=100', '.jobs[]|[.name,.status]|@tsv')
                    if j[0].startswith('build ')]
            others += sum(j[1] != 'completed' for j in jobs) if jobs else SLOTS      # not planned yet: assume a full one
    going = [r[2] for r in weekly if r[1] != 'completed']
    past = [t for t in going if is_past(t)]
    busy = len(going) > len(past)
    rates = []
    for r in [r for r in fills if r[1] == 'completed'][:2]:
        jobs = [j for j in api(f'actions/runs/{r[0]}/jobs?per_page=100', '.jobs[]|[.name,.conclusion]|@tsv')
                if j[0].startswith('build (')]
        if jobs:
            rates.append((sum(j[1] == 'success' for j in jobs), len(jobs)))
    n, why = decide([r[1] for r in fills], busy, others, rates, resume, bool(past))
    todo, left = candidates(table, config, findings)
    tried = {e for r in fills for e in re.findall(r'\b[1-9][0-9a-z]{3}\b', r[3][len(TITLE):])}
    waiting = [e for e in todo if e not in tried]
    batches, i = [], 0
    for _ in range(max(0, n)):
        batch = []
        while i < len(waiting) and len(batch) < BATCH:
            if not published(waiting[i]):
                batch.append(waiting[i])
            i += 1
        if batch:
            batches.append(batch)
    json.dump(batches, open(out, 'w'))
    print(f'{why}. Starting {len(batches)} batch(es). {len(todo)} entries in scope, {len(tried)} tried by this driver, '
          f'{len(waiting)} not tried (some of them published before it). Left out: '
          + ', '.join(f'{v} {k}' for k, v in left.items()) + f'. Last builds: {rates}')
    if n < 0:
        sys.exit('::error::' + why)


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if a != '--resume']
    if len(args) != 4:
        sys.exit(__doc__)
    main(*args, '--resume' in sys.argv)
