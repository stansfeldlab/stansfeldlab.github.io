#!/usr/bin/env python3
"""Copy MemProtMD's published files from Oxford's website to the AWS Open Data bucket.

Everything the site publishes is public at https://memprotmd.bioch.ox.ac.uk/data/memprotmd/, so the bucket
can be filled over the web, with nothing run at Oxford. The bucket keeps Oxford's folder layout, so the site
only needs its base address changed. The list of files is built from the site's own index: a fixed set of
files in each simulation's folder, an image for each entry and each group, and a few shared files.

  python mirror.py SITE estimate [--sample=N]   ask Oxford for the sizes of N entries' files and scale up
  python mirror.py SITE copy [--minutes=M]      copy what the bucket lacks; stop after M minutes
  python mirror.py SITE weekly [--minutes=M]    copy new simulations, re-copy any rerun since last week, refresh shared files
  python mirror.py SITE catalog                 add the catalogue, README and licence, and write manifest.tsv

The bucket is read from MEMPROTMD_BUCKET (default memprotmd-data) and AWS_REGION (default eu-north-1), with
credentials from the usual AWS variables. Files already in the bucket are skipped, so copy can be stopped
and run again: when it stops at its time limit it writes OUT/partial (OUT is MIRROR_OUT, default build) for
the workflow to start the next run. Files Oxford does not have (404) are listed in OUT/missing.txt.

The weekly run keeps each simulation's completion time in the bucket (_mirror/state.json, left out of the
manifest), so a simulation Oxford reruns is copied again in full. The first weekly run after a bulk copy
(from Oxford's disk or the web) only records those times.
"""
import json
import mimetypes
import os
import random
import sys
import tempfile
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import update as U  # noqa: E402  (shares Oxford's base address and the request headers)

BUCKET = os.environ.get('MEMPROTMD_BUCKET', 'memprotmd-data')
REGION = os.environ.get('AWS_REGION', 'eu-north-1')
OUT = os.environ.get('MIRROR_OUT', 'build')
CACHE = 'public, max-age=86400'
THREADS = 12

SIM_FILES = (
    ['images/%s-distortions.jpg' % v for v in ('top', 'front', 'bottom')]
    + ['images/front-%s.jpg' % v for v in ('cg_lipids', 'at_lipids', 'cartoon')]
    + ['images/front-contacts-%s-%s.jpg' % (g, r) for g in ('head', 'tail', 'solvent') for r in ('cartoon', 'surface')]
    + ['images/thumb_%d.jpg' % n for n in (50, 100, 250)]
    + ['files/structures/%s.pdb' % n for n in ('ready', 'at', 'cg', 'web_vis', 'distortions')]
    + ['files/structures/group_%s.contacts.pdb' % g for g in ('head', 'tail', 'solvent')]
    + ['files/run/at.zip', 'files/run/cg.zip',
       'files/contacts/by_resid_postprocess.csv', 'files/contacts/relative_z_histogram.csv',
       'thinning.latest.yml', 'build_ss_topology.latest.yml', 'align_sim_structure.latest.yml'])
SHARED = ['databases/mpm/stats.csv', 'databases/cgdb/status.latest.yml',
          'ensembles/statistics/contact_scales.latest.yml', 'ensembles/statistics/resname_hists.latest.yml']
GROUP_DBS = ('mpm', 'TCDB', 'mpstruc', 'Pfam')   # the groups Oxford draws a montage for

LICENCE = """MemProtMD is licensed under the Creative Commons Attribution 4.0 International License (CC BY 4.0).
Full text: https://creativecommons.org/licenses/by/4.0/legalcode

You are free to share and adapt the data for any purpose, provided you give appropriate credit.
Please cite: Newport TD, Sansom MSP, Stansfeld PJ (2019). The MemProtMD database: a resource for
membrane-embedded protein structures and their lipid interactions. Nucleic Acids Research
47(D1):D390-D397. https://doi.org/10.1093/nar/gky1047
"""


def keys(site):
    """Every bucket key to copy, from the site's index: simulations first, then images and shared files."""
    idx = json.load(open(os.path.join(site, 'data', 'index.json')))
    pids = sorted(r[0] for r in idx['pdb'])
    out = ['simulations/%s_default_dppc/%s' % (p, f) for p in pids for f in SIM_FILES]
    out += ['databases/PDB/thumbs/%s%s.jpg' % (p, s) for p in pids for s in ('', '_100', '_250')]
    for db in GROUP_DBS:
        for c in idx['cols'].get(db, []):
            out += ['databases/%s/thumbs/%s%s.jpg' % (db, c[0], s) for s in ('', '_100')]
    return out + SHARED, pids


def url(key):
    return U.DATA + urllib.parse.quote(key)


def s3():
    import boto3
    from botocore.config import Config
    return boto3.client('s3', region_name=REGION, config=Config(max_pool_connections=THREADS * 2, retries={'max_attempts': 8, 'mode': 'adaptive'}))


def in_bucket(client):
    """Every key already in the bucket, with its size."""
    have = {}
    for page in client.get_paginator('list_objects_v2').paginate(Bucket=BUCKET):
        for o in page.get('Contents', []):
            have[o['Key']] = o['Size']
    return have


def content_type(key):
    ext = os.path.splitext(key)[1].lower()
    return {'.pdb': 'chemical/x-pdb', '.yml': 'text/yaml; charset=utf-8', '.csv': 'text/csv; charset=utf-8',
            '.tsv': 'text/tab-separated-values; charset=utf-8', '.md': 'text/markdown; charset=utf-8',
            '.txt': 'text/plain; charset=utf-8', '.parquet': 'application/vnd.apache.parquet'}.get(ext) \
        or mimetypes.guess_type(key)[0] or 'application/octet-stream'


def fetch(key, dest, tries=4):
    """Download one file from Oxford to dest; its size, or None if Oxford does not have it."""
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url(key), headers=U.UA), timeout=120) as r, open(dest, 'wb') as f:
                n = 0
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        return n
                    f.write(b)
                    n += len(b)
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                return None
        except Exception:
            pass
        time.sleep(5 * (i + 1))
    raise RuntimeError('could not download ' + key)


def size_of(key):
    """Oxford's size for one file, or None if it does not have it."""
    for i in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url(key), headers=U.UA, method='HEAD'), timeout=60) as r:
                return int(r.headers.get('Content-Length') or 0)
        except urllib.error.HTTPError as e:
            if e.code in (403, 404):
                return None
        except Exception:
            time.sleep(3 * (i + 1))
    return None


def human(n):
    for u in ('B', 'KB', 'MB', 'GB', 'TB'):
        if n < 1024 or u == 'TB':
            return '%.1f %s' % (n, u)
        n /= 1024


def estimate(site, sample):
    allkeys, pids = keys(site)
    pick = set(random.Random(1).sample(pids, min(sample, len(pids))))
    test = [k for k in allkeys if k.startswith('simulations/') and k.split('/')[1][:-len('_default_dppc')] in pick]
    with ThreadPoolExecutor(THREADS) as ex:
        sizes = dict(zip(test, ex.map(size_of, test)))
    by = {}
    for k, n in sizes.items():
        f = k.split('/', 2)[2]
        c, b, m = by.get(f, (0, 0, 0))
        by[f] = (c + (n is not None), b + (n or 0), m + (n is None))
    scale = len(pids) / len(pick)
    total = sum(b for _, b, _ in by.values()) * scale
    print('From %d of %d simulations, scaled up to all of them:' % (len(pick), len(pids)))
    for f, (c, b, m) in sorted(by.items(), key=lambda x: -x[1][1]):
        print('  %10s  %5.0f%% present  %s' % (human(b * scale), 100 * c / (c + m), f))
    print('Simulation files: about %s in %d files; plus images of entries and groups (a few GB at most).' % (
        human(total), int(sum(c for c, _, _ in by.values()) * scale)))


STATE = '_mirror/state.json'


def stamps(site, pids):
    """Each simulation's completion time, from the site's entry records."""
    out = {}
    for p in pids:
        e = U.load(os.path.join(site, 'data', 'entries', p + '.json'), {}) or {}
        out[p] = str(((e.get('sim') or {}).get('sim_complete_time')) or '')
    return out


def copy(site, minutes, weekly=False):
    allkeys, pids = keys(site)
    client = s3()
    have = in_bucket(client)
    todo = [k for k in allkeys if k not in have]
    if weekly:
        now = stamps(site, pids)
        try:
            old = json.loads(client.get_object(Bucket=BUCKET, Key=STATE)['Body'].read())
        except Exception:
            old = None
        if old is not None:
            rerun = {p for p in pids if p in old and old[p] != now[p]}
            todo += [k for k in allkeys if k in have and k.startswith('simulations/') and k.split('/')[1][:-len('_default_dppc')] in rerun]
            print('Mirror: %d simulations rerun since the last weekly copy' % len(rerun), flush=True)
        todo += [k for k in SHARED if k in have]      # status, statistics: refreshed every week
        copy.state = now
    os.makedirs(OUT, exist_ok=True)
    for f in ('partial', 'changed'):
        if os.path.exists(os.path.join(OUT, f)):
            os.remove(os.path.join(OUT, f))
    print('Mirror: %d files to copy, %d already in s3://%s' % (len(todo), len(allkeys) - len(todo), BUCKET), flush=True)
    deadline = time.time() + minutes * 60 if minutes else None
    lock = threading.Lock()
    stats = {'copied': 0, 'bytes': 0, 'missing': [], 'late': 0, 'failed': []}

    def one(key):
        if deadline and time.time() > deadline:
            with lock:
                stats['late'] += 1
            return
        fd, tmp = tempfile.mkstemp(dir=OUT)
        os.close(fd)
        try:
            n = fetch(key, tmp)
            if n is None:
                with lock:
                    stats['missing'].append(key)
                return
            client.upload_file(tmp, BUCKET, key, ExtraArgs={'ContentType': content_type(key), 'CacheControl': CACHE})
            with lock:
                stats['copied'] += 1
                stats['bytes'] += n
                if stats['copied'] % 2000 == 0:
                    print('Mirror: %d copied, %s' % (stats['copied'], human(stats['bytes'])), flush=True)
        except Exception as e:
            with lock:
                stats['failed'].append('%s\t%s' % (key, e))
        finally:
            os.remove(tmp)
    with ThreadPoolExecutor(THREADS) as ex:
        list(ex.map(one, todo))
    with open(os.path.join(OUT, 'missing.txt'), 'w') as f:
        f.write(''.join(k + '\n' for k in sorted(stats['missing'])))
    print('Mirror: copied %d files (%s); %d not at Oxford; %d failed; %d left for the next run' % (
        stats['copied'], human(stats['bytes']), len(stats['missing']), len(stats['failed']), stats['late']))
    for line in stats['failed'][:20]:
        print('  failed: ' + line)
    if stats['late'] or stats['failed']:
        open(os.path.join(OUT, 'partial'), 'w').write(str(stats['late'] + len(stats['failed'])))
        return False
    if weekly:
        client.put_object(Bucket=BUCKET, Key=STATE, Body=json.dumps(copy.state).encode(), ContentType='application/json', CacheControl='no-cache')
    return True


def catalog(site, residues):
    """The catalogue, README and licence, then manifest.tsv listing every object."""
    client = s3()
    here = os.path.dirname(os.path.abspath(__file__))
    repo = os.path.dirname(os.path.dirname(here))
    put = [('catalog/entries.tsv', os.path.join(site, 'data', 'entries.tsv')),
           ('README.md', os.path.join(repo, 'open-data', 'memprotmd', 'README.md'))]
    if residues:
        put.append(('catalog/residues.parquet', residues))
    for key, path in put:
        client.upload_file(path, BUCKET, key, ExtraArgs={'ContentType': content_type(key), 'CacheControl': CACHE})
        print('Mirror: wrote %s' % key)
    client.put_object(Bucket=BUCKET, Key='LICENSE.txt', Body=LICENCE.encode(), ContentType=content_type('LICENSE.txt'), CacheControl=CACHE)
    have = in_bucket(client)
    have.pop('manifest.tsv', None)
    have = {k: v for k, v in have.items() if not k.startswith('_mirror/')}
    body = 'size\tpath\n' + ''.join('%d\t%s\n' % (have[k], k) for k in sorted(have))
    client.put_object(Bucket=BUCKET, Key='manifest.tsv', Body=body.encode(), ContentType=content_type('manifest.tsv'), CacheControl=CACHE)
    print('Mirror: manifest.tsv lists %d objects, %s' % (len(have), human(sum(have.values()))))


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    opt = dict(a[2:].split('=', 1) for a in sys.argv[1:] if a.startswith('--') and '=' in a)
    site, mode = args[0], args[1]
    if mode == 'estimate':
        estimate(site, int(opt.get('sample', 200)))
    elif mode == 'copy':
        copy(site, float(opt['minutes']) if 'minutes' in opt else None)
    elif mode == 'weekly':
        copy(site, float(opt['minutes']) if 'minutes' in opt else None, weekly=True)
    elif mode == 'catalog':
        catalog(site, opt.get('residues'))
    else:
        sys.exit(__doc__)
