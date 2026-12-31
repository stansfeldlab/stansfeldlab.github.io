"""Would a pore dry out? The heuristic of Rao, Klesse, Stansfeld, Tucker and Sansom (PNAS 2019, 116, 13989), on MemPore's paths.

Water leaves a pore that is narrow and greasy, even where it would fit. From simulations of water in nearly 200 channel
structures they drew the energy of water against the radius and hydrophobicity of the pore (chap_heuristic.json, from CHAP). Each
residue that faces the pore gives a point: the radius there, and the hydrophobicity (Wimley-White, as the landscape was made
with) averaged along the pore. The score is the sum of the shortest distances to the 1 RT contour from the points inside it;
over 0.55 predicts a barrier to water. As there, a potassium channel's filter is left out, and so is a pore wider than 7 Å.

The residues are chosen as CHAP does, with the settings its authors give: a residue counts where its centre is within 5.5 Å of
the path's surface and nearer to the path than its CA. The path is MemPore's and not CHAP's, and covers the membrane only.
"""
import json
import os

import numpy as np

CHAP = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'chap_heuristic.json')))
MARGIN = 0.55        # nm
BANDWIDTH = 0.45     # nm
WIDEST = 0.7         # nm
RT = 2.6             # kJ/mol
SCORE = 0.55


def contour():
    """Points of the 1 RT contour, close together: (hydrophobicity, radius)."""
    H, R, E = np.array(CHAP['hydrophobicity']), np.array(CHAP['radius']), np.array(CHAP['energy'])
    out = []
    for a, b, e, swap in ((H, R, E, False), (R, H, E.T, True)):        # crossings along rows, then along columns
        i, j = np.nonzero((e[:, :-1] - RT) * (e[:, 1:] - RT) < 0)
        x = a[j] + (RT - e[i, j]) / (e[i, j + 1] - e[i, j]) * (a[j + 1] - a[j])
        out.append(np.c_[b[i], x] if swap else np.c_[x, b[i]])
    return np.concatenate(out)


CONTOUR = contour()


def score(hydrophobicity, radius):
    """(score, which points are inside the contour) for points in nm and CHAP's units."""
    H, R, E = np.array(CHAP['hydrophobicity']), np.array(CHAP['radius']), np.array(CHAP['energy'])
    h, r = np.asarray(hydrophobicity, float), np.asarray(radius, float)
    dry = E[np.abs(R[:, None] - r).argmin(0), np.abs(H[:, None] - h).argmin(0)] > RT
    far = np.sqrt(((CONTOUR[:, None] - np.c_[h, r][None]) ** 2).sum(2)).min(0)
    return float(far[dry].sum()), dry


def predict(way, room, residues, skip=None):
    """WAY, ROOM: a path and its radius in Å. RESIDUES: [(name, CA, centre)] in the same frame. SKIP: (lowest, highest) z of a
    filter. {'score', 'dry': whether a barrier is predicted, 'n': points inside, 'at': the residues there}, or None."""
    along = np.r_[0, np.cumsum(np.linalg.norm(np.diff(way, axis=0), axis=1))] / 10
    radius = np.asarray(room, float) / 10
    keep = []
    for i, (name, ca, centre) in enumerate(residues):
        if name not in CHAP['scale']:
            continue
        d = np.linalg.norm(way - centre, axis=1) / 10
        k = int(d.argmin())
        if d[k] - radius[k] < MARGIN and d[k] < np.linalg.norm(way - ca, axis=1).min() / 10 and 0 < k < len(way) - 1:
            keep.append((i, k, CHAP['scale'][name]))
    if len(keep) < 4:
        return None
    k, h = np.array([x[1] for x in keep]), np.array([x[2] for x in keep])
    w = np.exp(-0.5 * ((along[k][:, None] - along[k][None]) / BANDWIDTH) ** 2)
    local = w @ h / w.sum(1)
    use = radius[k] < WIDEST
    if skip is not None:
        use &= ~((way[k, 2] > skip[0]) & (way[k, 2] < skip[1]))
    if not use.any():
        return {'score': 0.0, 'dry': False, 'n': 0, 'at': []}
    s, dry = score(local[use], radius[k][use])
    return {'score': round(s, 2), 'dry': s > SCORE, 'n': int(dry.sum()), 'at': [keep[j][0] for j in np.flatnonzero(use)[dry]]}
