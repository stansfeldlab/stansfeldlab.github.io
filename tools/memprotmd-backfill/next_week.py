#!/usr/bin/env python3
"""Choose the next past release date to screen (memprotmd-backfill.yml runs this on a timer).

The weekly pipeline covers 2026-08-05 onwards. This works backwards from the Wednesday before it, so that the years
with the most membrane proteins are done first, and stops at FIRST. The early years have few entries a week, so
several of their weeks share a run (together). Each week is screened with build=true, so the
entries that pass are built and published without anyone starting them.

Which weeks are done is read from the runs themselves: a "MemProtMD weekly" run's name carries its release dates
(weekly.yml's run-name). A week whose run failed is screened again, up to RETRIES times, as a run can lose its
machine part-way through.

Nothing is started while
  * SCREENS weekly runs are going. A run stuck for more than STALE hours (MemPrO occasionally hangs on one structure)
    is not counted, or hung screens would stop the backfill for good;
  * builds of new entries leave less than ROOM of GitHub's machines free. The CCD2MD fill (tools/memprotmd-fill) is
    not counted: it keeps to one batch while past weeks are screened, so the two share the machines.

Several weeks are started together when there is room (as_many): GitHub runs the timer late, up to 40 minutes, and
one week a check then left the machines idle (28 December 2026, two hours).

Usage: next_week.py OUT.txt [--first YYYY-MM-DD] [--weeks N]        (GH_TOKEN and GITHUB_REPOSITORY set)
Writes the dates to screen to OUT.txt, a line for each run (empty if none), and a line saying why to stdout.
"""
import argparse
import datetime
import os
import re
import subprocess

LAST = datetime.date(2026, 7, 29)      # the Wednesday before the weekly pipeline's own coverage
FIRST = datetime.date(1988, 1, 6)      # before the first membrane protein on the site (1989)
TOGETHER = (('2000-01-01', 8), ('2010-01-01', 4))      # weeks in one run, for release dates before each of these
MACHINES = 30                          # used at once; GitHub ran 28 of ours together with none waiting (28 Dec 2026)
ROOM = 2                               # free machines to start a screen: its first half hour or more needs only one
STALE = 4                              # hours after which a running screen no longer holds the backfill up
RETRIES = 2
SCREENS = 5                            # weeks under way at once, so that builds do not run dry while weeks are screened
EACH = 8                               # free machines for each week started in one check
SLOTS = 10                             # max-parallel of a build run in memprotmd-systems.yml
FILL = 'MemProtMD fill'
TITLE = 'MemProtMD weekly'


def api(path, jq):
    out = subprocess.run(['gh', 'api', '--paginate', f"repos/{os.environ['GITHUB_REPOSITORY']}/{path}", '--jq', jq],
                         capture_output=True, text=True, check=True).stdout
    return [line.split('\t') for line in out.splitlines()]


def wednesdays(first, last):
    """The release Wednesdays from last back to first, newest first."""
    d, out = last, []
    while d >= first:
        out.append(d.isoformat())
        d -= datetime.timedelta(7)
    return out


def tried(runs):
    """{date: [conclusions, newest first]} from the weekly runs' names."""
    out = {}
    for run in runs:
        for d in re.findall(r'\d{4}-\d{2}-\d{2}', run[2]):
            out.setdefault(d, []).append(run[1] or run[0])
    return out


def settle(run, api=api):
    """A run that failed or was cancelled but wrote its report lost single structures only: the week itself is done."""
    if run[1] in ('failure', 'cancelled'):
        jobs = api(f'actions/runs/{run[4]}/jobs?per_page=100', '.jobs[]|select(.name=="report")|[.conclusion//""]|@tsv')
        if jobs and jobs[0][0] == 'success':
            return [run[0], 'success', *run[2:]]
    return run


def machines(unfinished):
    """Machines one build run can hold: its queued builds wait for its own max-parallel, not for a machine."""
    return min(unfinished or SLOTS, SLOTS)          # no build listed yet: it is still planning


def running(runs, now):
    """How many weekly screens are going, not counting any that has hung."""
    return sum(status != 'completed' and (now - datetime.datetime.fromisoformat(started)).total_seconds() < STALE * 3600
               for status, started in runs)


def as_many(busy, free):
    """Weeks to start in one check: up to SCREENS under way, with EACH free machines for every one started."""
    return max(1, min(SCREENS - busy, free // EACH))


def together(d):
    """How many weeks a run that starts with this date takes."""
    return next((n for before, n in TOGETHER if d < before), 1)


def choose(dates, done, busy, free, weeks=None):
    weeks = weeks or as_many(busy, free)
    if busy >= SCREENS:
        return [], f'{busy} weekly screens are already running'
    if free < ROOM:
        return [], f'{free} machines free, waiting for {ROOM}'
    out = []            # one item a run: its dates, separated by spaces
    for d in dates:
        got = done.get(d, [])
        if any(c in ('success', 'in_progress', 'queued') for c in got) or len(got) >= RETRIES:
            continue
        # onto the last run while it has room; one that failed before is screened alone, in case it was to blame
        if out and not got and not done.get(out[-1].split()[0]) and len(out[-1].split()) < together(out[-1].split()[0]):
            out[-1] += ' ' + d
            continue
        if len(out) >= weeks:
            break
        out.append(d)
    return out, f'{sum(len(x.split()) for x in out)} week(s) to screen' if out else 'every week is screened'


def main(out, first, weeks):
    runs = api('actions/workflows/memprotmd-weekly.yml/runs?per_page=100',
               '.workflow_runs[]|[.status,(.conclusion//""),.display_title,.run_started_at,.id]|@tsv')
    runs = [settle(r) for r in runs]
    busy = running([(r[0], r[3]) for r in runs], datetime.datetime.now(datetime.timezone.utc))
    builds = api('actions/workflows/memprotmd-systems.yml/runs?per_page=30',
                 '.workflow_runs[]|select(.status!="completed")|[.id,.display_title]|@tsv')
    used = 0
    for b in builds:
        if b[1].startswith(FILL):
            continue
        jobs = api(f'actions/runs/{b[0]}/jobs?per_page=100', '.jobs[]|[.name,.status]|@tsv')
        mine = [j for j in jobs if j[0].startswith('build ')]
        left = sum(j[1] != 'completed' for j in mine)
        used += machines(left) if left or not mine else 0     # all built: only assembling or publishing
    dates = wednesdays(datetime.date.fromisoformat(first), LAST)
    picked, why = choose(dates, tried(runs), busy, MACHINES - used, weeks)
    done = sum(1 for d in dates if any(c == 'success' for c in tried(runs).get(d, [])))
    open(out, 'w').write('\n'.join(picked))
    print(f'{why}. {done} of {len(dates)} weeks from {first} to {LAST} screened; {used} machines busy with builds of new entries.')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('out')
    ap.add_argument('--first', default=FIRST.isoformat())
    ap.add_argument('--weeks', type=int, help='default: as many as there is room for')
    a = ap.parse_args()
    main(a.out, a.first, a.weeks)
