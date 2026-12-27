#!/usr/bin/env python3
"""Is an outer-membrane build the same way up as the published builds of the same protein?

UniProt decides which way up only some entries are (tools/memprotmd-orientation). For the others the build rests on
MemPrO's own rules, and 6Y47 came out with its LPS on the opposite side to eight other builds of the same receptor.
Each related entry's published system (ccd2md/physiological/web.pdb) is superposed on the build, residues matched by
sequence, and the side its LPS is on is compared with the build's, whose LPS is at +z. One piece of one chain is
superposed at a time, never the whole oligomer: two trimers whose chains run round in opposite order fit best with
one of them upside down.

Usage: kincheck.py BUILT.pdb OUT.json ID [ID ...]
Writes {ok, agree, disagree, not_compared}: ok is false when more of the related builds are the other way up than the
same way up, or as many; null when none could be compared. A build that is not ok is held (select_entries.py).
"""
import difflib
import gzip
import json
import os
import sys
import tempfile
import urllib.error
import urllib.request

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sidecheck  # noqa: E402

BUCKET = 'https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_0000%s/ccd2md/physiological/web.pdb'
BREAK = 12.0        # A between consecutive CA: another chain, or a long gap
PIECE = 40          # residues, at least, in a piece
FIT = 3.0           # A, CA RMSD of a piece
LEAFLETS = 20       # A between the leaflets' phosphates along z, at least
SHARED = 60         # residues fitted, at least


def median(v):
    v = sorted(v)
    return v[len(v) // 2]


def lps_side(text):
    """+1 when the LPS (KLA) is above the phospholipid leaflet, -1 below, None when it cannot be told."""
    lps, other = [], []
    for l in text.splitlines():
        if l.startswith(('ATOM', 'HETATM')) and l[17:20] not in sidecheck.AA:
            if l[12:16].strip()[:1] == 'P':
                (lps if l[17:20] == 'KLA' else other).append(float(l[46:54]))
    if not lps or not other or abs(median(lps) - median(other)) < LEAFLETS:
        return None             # no LPS, or the two leaflets are not one above the other: a barrel on its side
    return 1 if median(lps) > median(other) else -1


def chain_normal(built, other):
    """(z of the other structure's +z after superposing it on the build, residues fitted) from pieces of single
    chains; (None, 0) without a piece that fits, or when the pieces do not agree."""
    sa, pa = sidecheck.ca(other)
    sb, pb = sidecheck.ca(built)
    votes, fitted = [], 0
    for m in difflib.SequenceMatcher(None, sa, sb, autojunk=False).get_matching_blocks():
        p, q = pa[m.a:m.a + m.size], pb[m.b:m.b + m.size]
        # cut where either structure breaks off (chain ends, long gaps)
        cuts = [0] + [k + 1 for k in range(m.size - 1)
                      if max(np.linalg.norm(p[k + 1] - p[k]), np.linalg.norm(q[k + 1] - q[k])) > BREAK] + [m.size]
        for a, b in zip(cuts, cuts[1:]):
            if b - a < PIECE:
                continue
            x, y = p[a:b] - p[a:b].mean(0), q[a:b] - q[a:b].mean(0)
            u, _, vt = np.linalg.svd(x.T @ y)
            r = u @ np.diag([1, 1, np.sign(np.linalg.det(u @ vt))]) @ vt
            if np.sqrt((((x @ r) - y) ** 2).sum(1).mean()) < FIT:
                votes.append((b - a, float(r[2][2])))
                fitted += b - a
    if not votes:
        return None, 0
    z = sum(n * v for n, v in votes) / fitted
    return (z, fitted) if sum(n for n, v in votes if v * z > 0) >= 0.9 * fitted else (None, fitted)


def decide(agree, disagree):
    return None if not agree and not disagree else len(agree) > len(disagree)


def main(built, out, ids):
    agree, disagree, skipped = [], [], {}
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
            nz, matched = chain_normal(built, f.name)
        if side is None or nz is None or matched < SHARED or abs(nz) < 0.5:
            skipped[i] = f'LPS side {side}, {matched} residues fitted, normal {nz if nz is None else round(nz, 2)}'
            continue
        (agree if nz * side > 0 else disagree).append(i)
    res = {'ok': decide(agree, disagree), 'agree': agree, 'disagree': disagree, 'not_compared': skipped}
    json.dump(res, open(out, 'w'), indent=1)
    print(json.dumps(res))


if __name__ == '__main__':
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
