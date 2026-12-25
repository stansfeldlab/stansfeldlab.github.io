#!/usr/bin/env python3
"""The entries published in s3://memprotmd-data that the site does not list yet: a ccd2md/dppc dataset validated in the
bucket, but neither in the site's index nor in .github/memprotmd/baseline.json. memprotmd-baseline.yml lists them when
it is started without IDs. As it compares the two rather than being told what is new, a listing run that was
cancelled or failed loses nothing: the next one picks its entries up.

With --merge-evidence DIR OUT, joins the chain_evidence.jsonl files found under DIR (one folder per weekly run, named
by run ID) into OUT, keeping each entry's record from the newest run.

Usage: unlisted.py INDEX.json BASELINE.json   |   unlisted.py --merge-evidence DIR OUT.jsonl
"""
import json
import os
import re
import sys
import urllib.parse
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import baseline_ref  # noqa: E402

LIST = 'https://memprotmd-data.s3.eu-north-1.amazonaws.com/?list-type=2&prefix=pdb/pdb_0000&delimiter=/&max-keys=1000'
NS = {'s': 'http://s3.amazonaws.com/doc/2006-03-01/'}


def in_bucket(fetch=baseline_ref.fetch):
    """The four-character IDs with a folder in the bucket."""
    codes, token = set(), None
    while True:
        url = LIST + ('&continuation-token=' + urllib.parse.quote(token, safe='') if token else '')
        root = ET.fromstring(fetch(url))
        for p in root.findall('s:CommonPrefixes/s:Prefix', NS):
            m = re.fullmatch(r'pdb/pdb_0000([1-9][0-9a-z]{3})/', p.text)
            if m:
                codes.add(m[1])
        token = root.findtext('s:NextContinuationToken', None, NS)
        if not token:
            return codes


def on_site(index_text, baseline):
    """The IDs the site has: every pdb_0000xxxx named in its index, and those already in baseline.json."""
    return set(re.findall(r'pdb_0000([1-9][0-9a-z]{3})', index_text)) | set(baseline)


def merge_evidence(folder, out):
    rows = {}
    for f in sorted(Path(folder).rglob('chain_evidence.jsonl'), key=lambda p: int(p.relative_to(folder).parts[0])):
        for line in open(f):
            if line.strip():
                rows[json.loads(line)['pdb'].lower()] = line.strip()
    Path(out).write_text(''.join(l + '\n' for l in rows.values()))
    return len(rows)


if __name__ == '__main__':
    if len(sys.argv) == 4 and sys.argv[1] == '--merge-evidence':
        print(merge_evidence(sys.argv[2], sys.argv[3]), 'entries with chain evidence', file=sys.stderr)
    elif len(sys.argv) == 3:
        entries = Path(sys.argv[1]).parent / 'entries'
        site = on_site(open(sys.argv[1]).read(), json.load(open(sys.argv[2])))
        site |= {p.stem[-4:] for p in entries.glob('pdb_0000*.json')}
        new = sorted(in_bucket() - site - set(baseline_ref.not_listed(sys.argv[2])))
        # a folder without a validated DPPC system is still being uploaded, or was never published
        print(' '.join(c for c in new if baseline_ref.published(c)))
    else:
        sys.exit(__doc__)
