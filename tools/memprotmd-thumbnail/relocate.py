#!/usr/bin/env python3
"""Put each entry's Mol* picture with the rest of its data, and a small version for tiles and icons.

  databases/PDB/thumbs/<storage>-molstar.jpg   (as rendered: 1000 x 1000 JPEG)
    -> pdb/pdb_0000<id>/pdb_0000<id>-molstar.jpeg         the same bytes
    -> pdb/pdb_0000<id>/pdb_0000<id>-molstar-thumb.jpeg   240 x 240, made from it here

Uploads are create-only (If-None-Match) with a SHA-256 checksum, then checked: size and checksum as stored, and the
public copy byte for byte. A key that already exists is accepted only if it holds the same bytes. The old pictures
are left where they are (nothing here can delete). With --dry-run, nothing is uploaded.

Usage: relocate.py INDEX_JSON SHARD SHARDS OUT.jsonl [--limit N] [--dry-run]
"""
import argparse
import base64
import hashlib
import io
import json
import os
import re
import sys
import time
import urllib.request

from PIL import Image

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'memprotmd-ready'))
import sweep  # noqa: E402

BUCKET = 'memprotmd-data'
PUBLIC = f'https://{BUCKET}.s3.eu-north-1.amazonaws.com/'
OLD = 'databases/PDB/thumbs/{}-molstar.jpg'
FULL = 'pdb/pdb_0000{0}/pdb_0000{0}-molstar.jpeg'
THUMB = 'pdb/pdb_0000{0}/pdb_0000{0}-molstar-thumb.jpeg'
THUMB_PX = 240
CACHE = 'public, max-age=2592000'      # 30 days: create-only objects do not change in place


def get(url, tries=4):
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={'User-Agent': 'memprotmd-relocate'}), timeout=60) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            if attempt == tries - 1:
                raise
        except Exception:
            if attempt == tries - 1:
                raise
        time.sleep(2 * (attempt + 1))


def thumb(data):
    im = Image.open(io.BytesIO(data))
    im.load()
    im = im.convert('RGB').resize((THUMB_PX, THUMB_PX), Image.LANCZOS)
    out = io.BytesIO()
    im.save(out, 'JPEG', quality=85, optimize=True, progressive=True)
    return out.getvalue()


def put(s3, key, body):
    """'uploaded' or 'present' (same bytes already there); raises if it differs or does not verify."""
    from botocore.exceptions import ClientError
    sha = hashlib.sha256(body).digest()
    action = 'uploaded'
    try:
        s3.put_object(Bucket=BUCKET, Key=key, Body=body, IfNoneMatch='*', ChecksumAlgorithm='SHA256',
                      ChecksumSHA256=base64.b64encode(sha).decode(), ContentType='image/jpeg', CacheControl=CACHE)
    except ClientError as e:
        if e.response['Error']['Code'] not in ('PreconditionFailed', 'ConditionalRequestConflict'):
            raise
        action = 'present'
    h = s3.head_object(Bucket=BUCKET, Key=key, ChecksumMode='ENABLED')
    if h['ContentLength'] != len(body):
        raise ValueError(f'{key}: stored size {h["ContentLength"]}, expected {len(body)}')
    if action == 'uploaded' and h.get('ChecksumSHA256') != base64.b64encode(sha).decode():
        raise ValueError(f'{key}: stored checksum differs')
    public = get(PUBLIC + key + f'?v={int(time.time())}')
    if public != body:
        raise ValueError(f'{key}: public copy differs')
    return action


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('index'), ap.add_argument('shard', type=int), ap.add_argument('shards', type=int), ap.add_argument('out')
    ap.add_argument('--limit', type=int, default=0)
    ap.add_argument('--dry-run', action='store_true')
    a = ap.parse_args()
    todo = sweep.entries(a.index)[a.shard::a.shards]
    if a.limit:
        todo = todo[:a.limit]
    s3 = None
    if not a.dry_run:
        import boto3
        s3 = boto3.client('s3', region_name='eu-north-1')
    done = set()
    if os.path.exists(a.out):
        done = {json.loads(l)['id'] for l in open(a.out) if l.strip()}
    bad = 0
    with open(a.out, 'a') as f:
        for i, (pdb, storage) in enumerate(todo, 1):
            if pdb in done or not re.fullmatch(r'[1-9][0-9a-z]{3}', pdb):
                continue
            row = {'id': pdb, 'storage': storage}
            try:
                data = get(PUBLIC + OLD.format(storage))
                if data is None:
                    row['result'] = 'no picture'
                else:
                    im = Image.open(io.BytesIO(data))
                    if im.format != 'JPEG':
                        raise ValueError(f'not a JPEG: {im.format}')
                    small = thumb(data)
                    row.update(size=list(im.size), bytes=len(data), thumb_bytes=len(small),
                               sha256=hashlib.sha256(data).hexdigest())
                    if a.dry_run:
                        row['result'] = 'dry run'
                    else:
                        row['full'] = put(s3, FULL.format(pdb), data)
                        row['thumb'] = put(s3, THUMB.format(pdb), small)
                        row['result'] = 'ok'
            except Exception as e:
                row['result'] = f'error: {type(e).__name__}: {str(e)[:200]}'
                bad += 1
            f.write(json.dumps(row) + '\n')
            f.flush()
            if i % 100 == 0:
                print(f'{i}/{len(todo)}', flush=True)
    print(f'shard {a.shard}/{a.shards}: {len(todo)} entries, {bad} errors')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
