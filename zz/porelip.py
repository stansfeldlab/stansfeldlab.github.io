"""Lipids that our builder has left inside a protein, and whether they belong there.

A lipid is INSIDE when, at its own height, protein surrounds it in the plane of the membrane (rays in 24 directions,
21 of which must meet protein). That needs no permeation path, so it works for two membranes and for a lumen our own
lipids would otherwise block. Whether it belongs is read off its contacts: a conduction pore is lined with polar and
charged side chains, a genuine lipid site is greasy.
"""
import sys, json, gzip, io, base64, urllib.request
sys.path.insert(0, '.github/memprotmd')
import numpy as np
from scipy.spatial import cKDTree
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

B = 'https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_0000%s/ccd2md/dppc/%s'
AA = set('ALA ARG ASN ASP CYS GLN GLU GLY HIS HSD HSE HSP ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())
POLAR = set('ARG ASP GLU LYS HIS HSD HSE HSP ASN GLN SER THR TYR'.split())
LIP = {'DPP', 'POP', 'CAR', 'CHO', 'KLA'}
RAYS, NEED, REACH = 24, 21, 30.0

def get(u):
    b = urllib.request.urlopen(u, timeout=120).read()
    return (gzip.decompress(b) if b[:2] == b'\x1f\x8b' else b).decode('utf-8', 'replace')

def read(t):
    pa, pn, pk, la, lk, ln = [], [], [], [], [], []
    for l in t.splitlines():
        if l[:6] not in ('ATOM  ', 'HETATM'):
            continue
        name, res = l[12:16].strip(), l[17:20].strip()
        if (l[76:78].strip() or name[0]).upper() == 'H':
            continue
        x = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
        if res in AA:
            pa.append(x); pn.append(res); pk.append(l[17:27])
        elif res in LIP:
            la.append(x); lk.append(l[17:27]); ln.append(res)
    return np.array(pa), pn, pk, np.array(la).reshape(-1, 3), lk, ln

def look(pid):
    meta = json.loads(get(B % (pid, 'metadata.json')))
    pa, pn, pk, la, lk, ln = read(get(B % (pid, meta['viewer']['path'])))
    if not len(la) or not len(pa):
        return print('RR', pid, 'nothing read')
    mols, order = {}, []
    for i, k in enumerate(lk):
        if k not in mols:
            mols[k] = []; order.append(k)
        mols[k].append(i)
    ang = np.arange(RAYS) * 2 * np.pi / RAYS
    dirs = np.c_[np.cos(ang), np.sin(ang)]
    tree = cKDTree(pa)
    rows = []
    for k in order:
        idx = mols[k]
        c = la[idx].mean(0)
        near = pa[np.abs(pa[:, 2] - c[2]) < 5.0]
        if len(near) < 20:
            continue
        v = near[:, :2] - c[:2]
        d = np.linalg.norm(v, axis=1)
        v = v[(d > 1) & (d < REACH)]
        if not len(v):
            continue
        u = v / np.linalg.norm(v, axis=1)[:, None]
        hit = int(((u @ dirs.T) > np.cos(np.pi / RAYS)).any(0).sum())
        if hit < NEED:
            continue
        # what it touches: protein residues with an atom within 5 A of any of its atoms
        res = {pk[j]: pn[j] for s in tree.query_ball_point(la[idx], 5.0) for j in s}
        pol = sum(1 for x in res.values() if x in POLAR)
        rows.append((k, len(res), pol / max(1, len(res))))
    inside = [r for r in rows]
    wet = [r for r in inside if r[2] >= 0.5 and r[1] >= 4]
    print('RR %s lipids %d, inside the protein %d, of those in a polar lumen %d (median polar contact %.2f)'
          % (pid, len(mols), len(inside), len(wet), float(np.median([r[2] for r in inside])) if inside else -1))
    sel = np.array([lk[i] in {r[0] for r in wet} for i in range(len(lk))])
    other = np.array([lk[i] in {r[0] for r in inside} and not sel[i] for i in range(len(lk))])
    fig, ax = plt.subplots(1, 2, figsize=(9, 5))
    for a, u in zip(ax, (0, 1)):
        a.scatter(pa[:, u], pa[:, 2], s=0.4, c='#cfd6e4')
        a.scatter(la[~(sel | other)][:, u], la[~(sel | other)][:, 2], s=1, c='#c98a00')
        a.scatter(la[other][:, u], la[other][:, 2], s=4, c='#0b8577')
        a.scatter(la[sel][:, u], la[sel][:, 2], s=4, c='#c8003f')
        a.set_aspect('equal'); a.set_title('%s %s' % (pid.upper(), 'xz' if u == 0 else 'yz'), fontsize=8)
    plt.tight_layout(); b = io.BytesIO(); fig.savefig(b, format='jpg', dpi=80, pil_kwargs={'quality': 72}); plt.close(fig)
    s = base64.b64encode(b.getvalue()).decode()
    for n in range(0, len(s), 20000):
        print('D|%s|%d|%s' % (pid, n // 20000, s[n:n + 20000]))

for p in sys.argv[1:]:
    try:
        look(p)
    except Exception as e:
        print('RR', p, 'failed', type(e).__name__, e)
