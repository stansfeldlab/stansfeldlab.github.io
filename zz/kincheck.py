#!/usr/bin/env python3
"""Is an outer-membrane build the same way up as the published builds of the same protein?

UniProt decides which way up only some entries are (tools/memprotmd-orientation). For the others the build rests on
MemPrO's own rules, and 6Y47 came out with its LPS on the opposite side to eight other builds of the same receptor.
Each related entry's published system (ccd2md/physiological/web.pdb) is superposed on the build, residues matched by
sequence, and the side its LPS is on is compared with the build's, whose LPS is at +z.

Usage: kincheck.py BUILT.pdb OUT.json ID [ID ...]
Writes {ok, agree, disagree, not_compared}: ok is false when more of the related builds are the other way up than the
same way up, or as many; null when none could be compared. A build that is not ok is held (select_entries.py).
"""
import gzip
import json
import os
import sys
import tempfile
import urllib.error
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sidecheck  # noqa: E402

BUCKET = 'https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_0000%s/ccd2md/physiological/web.pdb'
SHARED = 0.5        # of the smaller protein, matched by sequence


def median(v):
    v = sorted(v)
    return v[len(v) // 2]


def lps_side(text):
    """+1 when the LPS (KLA) is above the phospholipid leaflet, -1 below, None without LPS."""
    lps, other = [], []
    for l in text.splitlines():
        if l.startswith(('ATOM', 'HETATM')) and l[17:20] not in sidecheck.AA:
            if l[17:20] == 'KLA':
                lps.append(float(l[46:54]))
            elif l[12:16].strip()[:1] == 'P':
                other.append(float(l[46:54]))
    return (1 if median(lps) > median(other) else -1) if lps and other else None


def decide(agree, disagree):
    return None if not agree and not disagree else len(agree) > len(disagree)


def main(built, out, ids):
    agree, disagree, skipped = [], [], {}
    n = len(sidecheck.ca(built)[0])
    for i in ids:
        try:
            with urllib.request.urlopen(BUCKET % i, timeout=60) as r:
                data = r.read()
            text = (gzip.decompress(data) if data[:2] == b'\x1f\x8b' else data).decode('utf-8', 'replace')
        except (urllib.error.URLError, OSError) as e:
            skipped[i] = 'no published system' if getattr(e, 'code', None) in (403, 404) else str(e)[:80]
            continue
        side = lps_side(text)
        with tempfile.NamedTemporaryFile('w', suffix='.pdb') as f:
            f.write(text)
            f.flush()
            nz, matched = sidecheck.normal_z(built, f.name)
            m = len(sidecheck.ca(f.name)[0])
        if side is None or nz is None or matched < SHARED * min(n, m) or abs(nz) < 0.5:
            skipped[i] = f'LPS side {side}, {matched} residues matched, normal {nz if nz is None else round(nz, 2)}'
            continue
        (agree if nz * side > 0 else disagree).append(i)
    res = {'ok': decide(agree, disagree), 'agree': agree, 'disagree': disagree, 'not_compared': skipped}
    json.dump(res, open(out, 'w'), indent=1)
    print(json.dumps(res))


if __name__ == '__main__':
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
