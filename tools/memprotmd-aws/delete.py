#!/usr/bin/env python3
"""Delete objects from s3://memprotmd-data in a controlled way (memprotmd-delete.yml).

  plan TARGETS MATCH PLAN.tsv
      Lists the objects to delete, without credentials (the bucket's listing is public). TARGETS are keys or prefixes
      (a prefix ends with /), separated by spaces or new lines, each under pdb/ or ccd2md/. MATCH, if not empty, is a
      regular expression a key must contain (re.search). Writes PLAN.tsv (key, bytes, etag) and prints a summary.
      Refuses more than MAX_OBJECTS objects.
  apply PLAN.tsv RESULTS.tsv
      Needs the MemProtMDDelete role. Checks that bucket versioning is enabled, so every deletion only hides the
      object behind a delete marker and the previous version stays recoverable (until the bucket's lifecycle rule
      expires it). For each planned key: skips it if it has changed since the plan (size or ETag), deletes it,
      checks that it is gone and that its previous version is still there. Writes RESULTS.tsv; exits 1 on any error.

Recover a deleted object by deleting its delete marker (versions are listed with list-object-versions), within the
lifecycle's retention period.
"""
import re
import sys
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor

BUCKET = 'memprotmd-data'
PUBLIC = 'https://%s.s3.eu-north-1.amazonaws.com/' % BUCKET
NS = '{http://s3.amazonaws.com/doc/2006-03-01/}'
MAX_OBJECTS = 100000
ROOTS = ('pdb/', 'ccd2md/')


def listing(prefix):
    token = None
    while True:
        q = {'list-type': '2', 'prefix': prefix, 'max-keys': '1000'}
        if token:
            q['continuation-token'] = token
        with urllib.request.urlopen(PUBLIC + '?' + urllib.parse.urlencode(q), timeout=120) as r:
            root = ET.fromstring(r.read())
        for c in root.iter(NS + 'Contents'):
            yield c.find(NS + 'Key').text, int(c.find(NS + 'Size').text), c.find(NS + 'ETag').text
        token = root.findtext(NS + 'NextContinuationToken')
        if root.findtext(NS + 'IsTruncated') != 'true' or not token:
            return


def plan(targets, match, out):
    targets = [t for t in re.split(r'\s+', targets.strip()) if t]
    if not targets:
        sys.exit('no targets')
    for t in targets:
        if not t.startswith(ROOTS) or '..' in t or t in ROOTS:
            sys.exit('refused target %r: must be a key or prefix inside pdb/ or ccd2md/, not the whole of either' % t)
    rx = re.compile(match) if match else None
    rows = {}
    for t in targets:
        for key, size, etag in listing(t):
            if (t.endswith('/') or key == t) and (rx is None or rx.search(key)):
                rows[key] = (size, etag)
                if len(rows) > MAX_OBJECTS:
                    sys.exit('more than %d objects: narrow the targets' % MAX_OBJECTS)
    with open(out, 'w') as f:
        f.write('key\tbytes\tetag\n')
        for k in sorted(rows):
            f.write('%s\t%d\t%s\n' % (k, rows[k][0], rows[k][1]))
    gb = sum(v[0] for v in rows.values()) / 1e9
    print('%d objects, %.2f GB, from %d targets%s' % (len(rows), gb, len(targets), ', matching %r' % match if match else ''))
    for k in sorted(rows)[:40]:
        print('  ' + k)
    if len(rows) > 40:
        print('  ... and %d more' % (len(rows) - 40))


def apply(plan_path, out):
    import boto3
    from botocore.config import Config
    from botocore.exceptions import ClientError
    s3 = boto3.client('s3', region_name='eu-north-1', config=Config(retries={'max_attempts': 8, 'mode': 'adaptive'}))
    if s3.get_bucket_versioning(Bucket=BUCKET).get('Status') != 'Enabled':
        sys.exit('bucket versioning is not enabled: refusing to delete anything (see tools/memprotmd-aws/README.md)')
    rows = [l.rstrip('\n').split('\t') for l in open(plan_path)][1:]

    def one(r):
        key, size, etag = r[0], int(r[1]), r[2]
        try:
            try:
                h = s3.head_object(Bucket=BUCKET, Key=key)
            except ClientError as e:
                if e.response['Error']['Code'] in ('404', 'NoSuchKey', 'NotFound'):
                    return [key, 'already gone']
                raise
            if h['ContentLength'] != size or h['ETag'] != etag:
                return [key, 'skipped: changed since the plan']
            vid = h.get('VersionId')
            s3.delete_object(Bucket=BUCKET, Key=key)
            try:
                s3.head_object(Bucket=BUCKET, Key=key)
                return [key, 'error: still present after delete']
            except ClientError as e:
                if e.response['Error']['Code'] not in ('404', 'NoSuchKey', 'NotFound'):
                    raise
            v = s3.list_object_versions(Bucket=BUCKET, Prefix=key, MaxKeys=10)
            kept = [x for x in v.get('Versions', []) if x['Key'] == key and (vid in (None, 'null') or x['VersionId'] == vid)]
            if not kept:
                return [key, 'error: deleted, but no earlier version found to recover from']
            return [key, 'deleted, previous version kept']
        except Exception as e:  # report and carry on; the run fails at the end
            return [key, 'error: %s: %s' % (type(e).__name__, str(e)[:150])]
    with ThreadPoolExecutor(16) as pool:
        res = list(pool.map(one, rows))
    with open(out, 'w') as f:
        f.write('key\tresult\n')
        for r in res:
            f.write('\t'.join(r) + '\n')
    kinds = {}
    for r in res:
        k = r[1] if not r[1].startswith('error') else 'error'
        kinds[k] = kinds.get(k, 0) + 1
    print('%d planned: %s' % (len(rows), ', '.join('%d %s' % (n, k) for k, n in sorted(kinds.items()))))
    for r in [r for r in res if r[1].startswith('error')][:50]:
        print('ERROR', r[0], r[1])
    sys.exit(1 if kinds.get('error') else 0)


if __name__ == '__main__':
    if len(sys.argv) == 5 and sys.argv[1] == 'plan':
        plan(*sys.argv[2:])
    elif len(sys.argv) == 4 and sys.argv[1] == 'apply':
        apply(*sys.argv[2:])
    else:
        sys.exit(__doc__)
