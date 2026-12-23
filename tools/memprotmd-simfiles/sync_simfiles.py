#!/usr/bin/env python3
"""Keep s3://memprotmd-data in step with Oxford as simulations complete or are rerun.

For every entry the site lists (memprotmd/data/index.json), the MemProtMD update records the simulation's Oxford time
stamp (last_update_time, else sim_complete_time) in .github/memprotmd/state.json. When an entry's files match a stamp,
a marker is created, pdb/<entry>/memprotmd/dppc/sync/<stamp>.json. Markers are create-only, like every write the
publishing role may make; a rerun adds a new marker beside the old ones. An entry with a marker for its current stamp
is left alone. The others:

  adopt  no marker, and the stamp is the one in BASELINE (state.json on 20 December 2026, before the bulk copy began):
         the files were copied by the bulk copy, so only the marker is written, and nothing is fetched from Oxford.
  new    no marker under sync/ and not in the baseline: all four sets (ready, structures, data, images;
         copy_simfiles.py) are fetched from Oxford, checked and stored create-only.
  rerun  the stamp has changed since the files were stored. Its files must be replaced, which the role allows only if
         it permits overwriting; so reruns are copied only with --replace (a stored file that differs is replaced,
         If-Match on the object just read; one Oxford no longer has is kept and reported). Without --replace they are
         only counted, and nothing is fetched.
The marker is written only when every file was verified or is missing at Oxford, so a failed or unfinished entry is
tried again by the next run.

Markers are read without credentials (the bucket is public), so --dry-run needs no AWS access: it reports the plan
and fetches and packs the files of up to --limit entries to copy, sending nothing.

Usage: sync_simfiles.py SITE STATE BASELINE RESULTS.tsv [--dry-run] [--replace] [--minutes=M] [--limit=N] [--ids=a,b]
  SITE      the site directory (memprotmd)
  STATE     .github/memprotmd/state.json
  BASELINE  tools/memprotmd-simfiles/baseline_state.json
  --replace copy reruns, replacing stored files that differ (needs a role that may overwrite)
  --minutes start no new entry after M minutes (the S3 session lasts an hour); the rest wait for the next run
  --limit   copy at most N entries this run (default 400), so a large Oxford batch is spread over several runs
  --ids     only these entries
Writes RESULTS.tsv (entry, action, file, bytes, sha256, stored bytes, result); exits 1 if any file had an error.
"""
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import copy_simfiles as cs  # noqa: E402
import copy_runs as cr  # noqa: E402

PUBLIC = 'https://%s.s3.eu-north-1.amazonaws.com/' % cs.BUCKET
ORDER = ['ready', 'structures', 'data', 'images']
OK = ('uploaded, verified', 'replaced, verified', 'unchanged, verified', 'already present, verified',
      'already present, verified when written', 'missing at Oxford', 'missing at Oxford, stored copy kept',
      'manifest uploaded, verified', 'manifest replaced, verified', 'manifest already present, verified')


def marker_key(sid, stamp):
    return 'pdb/%s/memprotmd/dppc/sync/%s.json' % (sid, stamp)


def public(url, method='GET', tries=5):
    """(status, body) of an anonymous request to the bucket: 200 or 404 (403 counts as 404: a missing key read
    anonymously, if listing is ever turned off); raises if the bucket cannot be reached."""
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, method=method), timeout=60) as r:
                return 200, r.read()
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                return 404, b''
            err = e
        except Exception as e:
            err = e
        time.sleep(2 ** k)
    raise RuntimeError('cannot read %s: %s' % (url, err))


def has_marker(sid, stamp):
    return public(PUBLIC + marker_key(sid, stamp), 'HEAD')[0] == 200


def earlier_markers(sid):
    """Whether the entry has a marker for any stamp (an anonymous listing of its sync/ folder)."""
    q = urllib.parse.urlencode({'list-type': '2', 'prefix': 'pdb/%s/memprotmd/dppc/sync/' % sid, 'max-keys': '1'})
    return b'<Key>' in public(PUBLIC + '?' + q)[1]


def write_marker(s3, sid, stamp, body):
    """Create the marker; one already there (an earlier run) is fine."""
    from botocore.exceptions import ClientError
    try:
        s3.put_object(Bucket=cs.BUCKET, Key=marker_key(sid, stamp), Body=json.dumps(body, indent=1, sort_keys=True).encode(),
                      ContentType='application/json', IfNoneMatch='*')
        return 'marker written'
    except ClientError as e:
        if e.response['Error']['Code'] in ('PreconditionFailed', 'ConditionalRequestConflict'):
            return 'marker already present'
        raise


def main(site, state_path, base_path, results, dry=False, minutes=None, limit=400, only=None, replace=False):
    t0 = time.time()
    cr.load_shared(site)
    idx = json.load(open(os.path.join(site, 'data', 'index.json')))
    state, base = json.load(open(state_path)), json.load(open(base_path))
    entries, pending = [], []
    for row in idx['pdb']:
        sid = row[0]
        if only and sid not in only:
            continue
        rec = json.load(open(os.path.join(site, 'data', 'entries', sid + '.json')))
        folder = rec.get('files') or ''
        if rec.get('pending') and not folder:     # a baseline entry: Oxford has no simulation of it yet
            pending.append(sid)
            continue
        if not re.fullmatch(r'[0-9a-z_]+_default_dppc', folder):
            sys.exit('%s: no simulation folder in its entry record' % sid)
        ox = folder[:-len('_default_dppc')]
        entries.append((sid, folder, ox, state.get(ox)))
    if pending:
        print('%d baseline entries with no simulation yet, skipped' % len(pending))
    with ThreadPoolExecutor(16) as pool:
        cur = dict(zip([e[0] for e in entries], pool.map(lambda e: e[3] is not None and has_marker(e[0], e[3]), entries)))
    plan = {'current': [], 'adopt': [], 'copy': [], 'rerun waiting': [], 'no stamp': []}
    rest = []
    for sid, folder, ox, stamp in entries:
        if stamp is None:
            plan['no stamp'].append(sid)
        elif cur[sid]:
            plan['current'].append(sid)
        elif ox in base and base[ox] == stamp:
            plan['adopt'].append((sid, ox, stamp))
        else:
            rest.append((sid, folder, ox, stamp))
    with ThreadPoolExecutor(16) as pool:
        seen = list(pool.map(lambda e: e[2] in base or earlier_markers(e[0]), rest))
    for e, old in zip(rest, seen):
        if not old:
            plan['copy'].append(e + ('new',))
        elif replace:
            plan['copy'].append(e + ('rerun',))
        else:
            plan['rerun waiting'].append(e[0])
    print('%d entries: %d current, %d to adopt, %d to copy (%d new, %d rerun), %d reruns waiting for --replace, '
          '%d with no stamp; markers read in %.0f s'
          % (len(entries), len(plan['current']), len(plan['adopt']), len(plan['copy']),
             sum(c[4] == 'new' for c in plan['copy']), sum(c[4] == 'rerun' for c in plan['copy']),
             len(plan['rerun waiting']), len(plan['no stamp']), time.time() - t0), flush=True)
    if plan['rerun waiting']:
        print('reruns waiting: ' + ' '.join(plan['rerun waiting'][:30]) + (' ...' if len(plan['rerun waiting']) > 30 else ''))
    if plan['no stamp']:
        print('no stamp in state.json: ' + ' '.join(plan['no stamp'][:20]))
    s3 = None
    if not dry:
        import boto3
        from botocore.config import Config
        s3 = boto3.client('s3', region_name='eu-north-1', config=Config(retries={'max_attempts': 8, 'mode': 'adaptive'}))
    rows = []
    run = os.environ.get('GITHUB_RUN_ID', 'local')
    now = time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())

    def adopt(a):
        sid, ox, stamp = a
        if s3 is not None:
            try:
                res = write_marker(s3, sid, stamp, {'oxford_stamp': stamp, 'oxford_id': ox, 'how': 'adopted: copied by the '
                                   'bulk copy of 20-21 December 2026', 'written': now, 'run': run})
            except Exception as e:
                return [sid, 'adopt', 'sync.json', '', '', '', 'error: %s: %s' % (type(e).__name__, str(e)[:150])]
            return [sid, 'adopt', 'sync.json', '', '', '', res]
        return [sid, 'adopt', 'sync.json', '', '', '', 'dry run']
    with ThreadPoolExecutor(16) as pool:
        rows += list(pool.map(adopt, plan['adopt']))
    todo = plan['copy'][:limit] if not dry else plan['copy'][:min(limit, 5)]
    left = len(plan['copy']) - len(todo)
    done = 0
    for n, (sid, folder, ox, stamp, why) in enumerate(todo):
        if minutes and time.time() - t0 > minutes * 60:
            left += len(todo) - n
            break
        jobs = [(s3, sid, folder) + f for st in ORDER for f in cs.SETS[st]]
        with ThreadPoolExecutor(4) as pool:   # gentle on Oxford's server
            got = list(pool.map(lambda j: cs.copy_file(*j, replace=why == 'rerun'), jobs))
            got += [r for zs in pool.map(lambda k: cr.copy_zip(s3, sid, folder, k, replace=why == 'rerun'), ('cg', 'at'))
                    for r in zs]
        ok = all(r[-1] in OK for r in got)
        rows += [[sid, why] + r[1:] for r in got]
        if s3 is not None and ok:
            try:
                res = write_marker(s3, sid, stamp, {'oxford_stamp': stamp, 'oxford_id': ox, 'how': why, 'written': now, 'run': run,
                                       'files': {r[1]: {'bytes': r[2], 'sha256': r[3], 'result': r[-1]} for r in got}})
                rows.append([sid, why, 'sync.json', '', '', '', res])
            except Exception as e:
                rows.append([sid, why, 'sync.json', '', '', '', 'error: %s: %s' % (type(e).__name__, str(e)[:150])])
        done += 1
        print('%s %s: %s' % (sid, why, ', '.join('%d %s' % (sum(r[-1] == k for r in got), k) for k in
                                                 sorted({r[-1] for r in got}))), flush=True)
    with open(results, 'w') as f:
        f.write('entry\taction\tfile\tbytes\tsha256\tstored_bytes\tresult\n')
        for r in rows:
            f.write('\t'.join(map(str, r)) + '\n')
    bad = [r for r in rows if r[-1].startswith('error')]
    count = lambda k: sum(r[-1].startswith(k) for r in rows)  # noqa: E731
    print('%d reruns waiting for --replace; adopted %d; copied %d entries (%d left for the next run): %d files uploaded, %d replaced, %d unchanged, '
          '%d already present, %d missing at Oxford, %d kept though Oxford no longer has them; %d errors; %.0f min'
          % (len(plan['rerun waiting']), len(plan['adopt']), done, left, count('uploaded'), count('replaced'), count('unchanged'),
             count('already present'), sum(r[-1] == 'missing at Oxford' for r in rows), count('missing at Oxford, stored'),
             len(bad), (time.time() - t0) / 60))
    for r in bad[:50]:
        print('ERROR', r[0], r[2], r[-1])
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    a = [x for x in sys.argv[1:] if not x.startswith('--')]
    opt = dict(x[2:].split('=', 1) for x in sys.argv[1:] if x.startswith('--') and '=' in x)
    if len(a) != 4:
        sys.exit(__doc__)
    ids = {cs.site_id(i) for i in re.split(r'[\s,]+', opt['ids']) if i} if opt.get('ids') else None
    main(*a, dry='--dry-run' in sys.argv, replace='--replace' in sys.argv, minutes=float(opt['minutes']) if 'minutes' in opt else None,
         limit=int(opt.get('limit', 400)), only=ids)
