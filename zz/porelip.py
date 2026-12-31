"""Lipids sitting in a protein's permeation path: find the path on the protein ALONE (our own lipids block it),
then see which lipids lie in the lumen, and whether that lumen is polar enough to be water-filled."""
import sys, os, json, gzip, io, base64, urllib.request
sys.path.insert(0, '.github/memprotmd')
import numpy as np, pore
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

B = 'https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/pdb_0000%s/ccd2md/dppc/%s'
AA = set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())
POLAR = set('ARG ASP GLU LYS HIS ASN GLN SER THR TYR'.split())      # charged and polar
LIP = {'DPP', 'DPPC', 'POPC', 'POPE', 'POPG', 'CARD', 'CHOL', 'KLA'}

def get(u):
    b = urllib.request.urlopen(u, timeout=120).read()
    return (gzip.decompress(b) if b[:2] == b'\x1f\x8b' else b).decode('utf-8', 'replace')

def read(t):
    """(protein heavy atoms, their elements, their residue key, residue names) and (lipid atoms, elements, molecule key)."""
    pa, pe, pk, pn, la, le, lk = [], [], [], [], [], [], []
    for l in t.splitlines():
        if l[:6] not in ('ATOM  ', 'HETATM'):
            continue
        name, res = l[12:16].strip(), l[17:20].strip()
        el = (l[76:78].strip() or name[0]).upper()
        if el == 'H':
            continue
        x = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
        key = l[17:27]
        if res in AA:
            pa.append(x); pe.append(el); pk.append(key); pn.append(res)
        elif res in LIP or res[:3] in LIP:
            la.append(x); le.append(el); lk.append(key)
    return (np.array(pa), pe, pk, pn), (np.array(la).reshape(-1, 3), le, lk)

def look(pid):
    meta = json.loads(get(B % (pid, 'metadata.json')))
    t = get(B % (pid, meta['viewer']['path']))
    (pa, pe, pk, pn), (la, le, lk) = read(t)
    if not len(la):
        return print('RR', pid, 'no lipids read')
    # the slab is the protein's own span, less 2 A at each end, so both ends of the grid lie inside the protein
    mid = float((pa[:, 2].max() + pa[:, 2].min()) / 2)
    half = max(12.0, float(pa[:, 2].max() - pa[:, 2].min()) / 2 - 2)
    z = lambda a: np.c_[a[:, 0], a[:, 1], a[:, 2] - mid]
    w = pore.widest(z(pa), pe, np.zeros((0, 3)), [], half)          # the protein's own pore
    with_lip = pore.widest(z(pa), pe, z(la), le, half)              # what the built system shows
    if not w:
        return print('RR', pid, 'no path through the protein alone')
    way, room = np.array(w['path']), np.array(w['room'])
    # lipid atoms inside the lumen: nearer the path than its radius there
    from scipy.spatial import cKDTree
    d, i = cKDTree(way).query(z(la))
    inside = d < room[i]
    mol = {}
    for k, ins in zip(lk, inside):
        mol[k] = mol.get(k, 0) + int(ins)
    bad = [k for k, n in mol.items() if n >= 5]
    # how polar is the lumen: residues with an atom within 6 A of the path
    near = cKDTree(z(pa)).query_ball_point(way, 6.0)
    res = {pk[j]: pn[j] for s in near for j in s}
    pol = sum(1 for v in res.values() if v in POLAR)
    print('RR %s path min %.2f A (with our lipids: %s), lipids in the lumen %d of %d, lining %d residues, %.0f%% polar'
          % (pid, w['min'], ('%.2f' % with_lip['min']) if with_lip else 'blocked', len(bad), len(mol), len(res), 100.0 * pol / max(1, len(res))))
    fig, ax = plt.subplots(1, 2, figsize=(9, 5))
    for a, (u, v) in zip(ax, ((0, 2), (1, 2))):
        a.scatter(pa[:, u], pa[:, v] - mid, s=0.4, c='#c98a00')
        keep = np.abs(la[:, 1 - u]) < 1e9
        sel = np.array([mol.get(k, 0) >= 5 for k in lk])
        a.scatter(la[~sel][:, u], la[~sel][:, v] - mid, s=1, c='#cfd6e4')
        a.scatter(la[sel][:, u], la[sel][:, v] - mid, s=3, c='#c8003f')
        a.plot(way[:, u], way[:, 2], lw=1, c='#1f499e')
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
