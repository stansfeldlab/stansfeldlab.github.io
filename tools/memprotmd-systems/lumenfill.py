#!/usr/bin/env python3
"""Water for the pores and lipid for the plugs of a coarse-grained system, straight after Insane4MemPrO has built it.

Insane4MemPrO puts lipid wherever the protein leaves room, so a channel wide enough for lipid starts out full of it, and a
closed greasy lumen can start out with none. This finds the lumens that cross the membrane and whether each suits lipid or
water (MemPlug, .github/memprotmd/lumen.py), and then

  a pore   on the way through the protein's own middle, polar at some point (connected.py): each bead of the lipids inside it
           becomes a water bead
  a plug   that is empty and at least PLUG wide gets the lipids it has room for, as many in each leaflet, and loses its water

Everything else is left as it was built. So are pores that
hold lipid or detergent in the deposited structure, as some closed channels do; and plugs in a protein with cofactors,
which the system leaves out, unless the structure shows lipid in the plug itself. look() finds these from the deposited structure, before the build. The usual coarse-grained equilibration follows, so nothing else
in the build changes. CCD2MD is not changed: `lumenfill.py --install` adds one line at the end of the installed
Insane4MemPrO.py, which runs this file when LUMENFILL_RULES is set.

  LUMENFILL_RULES     the file --look wrote
  LUMENFILL_PROTEIN   the atomistic protein given to CCD2MD; laid on the backbone beads, as beads show no side chains
  LUMENFILL_REPORT    where to write what was done

  lumenfill.py --install
  lumenfill.py --look 5era-prepared.pdb 5era-deposited.cif lumenfill-rules.json     (needs what memplug.py needs, and gemmi)
"""
import collections
import difflib
import importlib.util
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / '.github' / 'memprotmd'))
PLUG = 4.0          # Å, mean radius
AREA = 62.0         # Å2 a DPPC takes up in a bilayer
BEADS = 12
MARK = '# MemProtMD: lumenfill'
ONE = set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())
SAME = {'HSD': 'HIS', 'HSE': 'HIS', 'HSP': 'HIS', 'HIE': 'HIS', 'HID': 'HIS', 'HIP': 'HIS', 'CYX': 'CYS', 'CYSD': 'CYS', 'MSE': 'MET', 'ASH': 'ASP', 'GLH': 'GLU'}


def rules(cofactors, fitted, late=False):
    """What may be changed, from whether the entry has cofactors, and whether its deposited structure could be laid on the
    model, without which lipid seen in a pore would be missed. What is a pore is told from the structure alone.
    LATE: its subunits are modelled from residue 11 to 60 on, so what lines the way through may be missing."""
    return {'pore': fitted, 'plug': not cofactors, 'late': late}


def look(atoms, cif):
    """rules(), and the lipids and detergents of the deposited structure, where the atomistic protein ATOMS is."""
    import numpy as np
    import lumen
    import memplug
    raw = Path(cif).read_bytes()
    prot = [r for r in protein(atoms) if 'CA' in dict(r[1])]
    ca = np.array([dict(r[1])['CA'] for r in prot])
    three = [r[0] for r in prot]
    laid, seen, solid, chains = None, [], [], []
    try:
        chains, solid, resolved, _, _ = memplug.deposited(raw)
        sets = [([three[i] for i in u], ca[u]) for u in lumen.units(three, ca, [r[2] for r in prot])]
        laid = memplug.lay(chains, sets) if chains and sets else None
        if laid:
            _, q, t, _ = laid
            seen = [[n, (x @ q.T + t).round(2).tolist()] for n, x in resolved]
    except (ValueError, RuntimeError, IndexError) as e:
        print('the deposited structure was not used: %s' % e)
    first = collections.Counter(int(c[2][0]) for c in chains if c[2] and c[2][0].isdigit())
    return dict(rules(bool(solid), bool(laid), any(n >= 5 and 10 < v <= 60 for v, n in first.items())), seen=seen)


def read_gro(path):
    lines = Path(path).read_text().splitlines()
    n = int(lines[1])
    return lines[0], [[l[5:10].strip(), l[10:15].strip(), [10 * float(l[20 + 8 * i:28 + 8 * i]) for i in range(3)]] for l in lines[2:2 + n]], lines[2 + n]


def write_gro(path, title, molecules, box):
    """MOLECULES: [[[residue, atom, xyz in Å]]], a list for each residue."""
    out, n = [], 0
    for r, m in enumerate(molecules, 1):
        for res, atom, x in m:
            n += 1
            out.append('%5d%-5s%5s%5d%8.3f%8.3f%8.3f' % (r % 100000, res, atom, n % 100000, *[v / 10 for v in x]))
    Path(path).write_text('\n'.join([title, '%5d' % n] + out + [box]) + '\n')


def split(top, beads):
    """(the topology up to its molecules, [[name, count]], the protein's beads, {line of the list: its beads})"""
    lines = Path(top).read_text().splitlines()
    at = next(i for i, l in enumerate(lines) if l.replace(' ', '') == '[molecules]') + 1
    head, mols = lines[:at], []
    for l in lines[at:]:
        w = l.split(';')[0].split()
        if len(w) == 2:
            mols.append([w[0], int(w[1])])
    size, start, parts = {'DPPC': BEADS}, len(beads), {}
    for k in range(len(mols) - 1, -1, -1):
        name, n = mols[k]
        if name.lower().startswith('protein'):
            break
        start -= n * size.get(name, 1)
        parts[k] = beads[start:start + n * size.get(name, 1)]
        if any(b[0] != (name if name == 'DPPC' else b[0]) for b in parts[k]) or start < 0:
            raise ValueError('the beads do not follow the topology at %s' % name)
    return head, mols, beads[:start], parts


def protein(path):
    out, last = [], None
    for l in Path(path).read_text().splitlines():
        if l[:6] not in ('ATOM  ', 'HETATM'):
            continue
        res, atom = SAME.get(l[17:21].strip(), SAME.get(l[17:20], l[17:20].strip())), l[12:16].strip()
        if res not in ONE or atom.lstrip('0123456789')[:1] == 'H':
            continue
        if l[17:27] != last:
            out.append([res, [], l[21]])
        last = l[17:27]
        out[-1][1].append((atom, (float(l[30:38]), float(l[38:46]), float(l[46:54]))))
    return out


def lay(prot, beads, seen=()):
    """The atomistic protein where its beads are, SEEN moved with it, and how far off it is."""
    import numpy as np
    import lumen
    bb = [b for b in beads if b[1] == 'BB']
    names = [SAME.get(b[0], b[0]) for b in bb]
    mine = [r[0] for r in prot]
    pairs = [(m.a + i, m.b + i) for m in difflib.SequenceMatcher(None, mine, names, autojunk=False).get_matching_blocks() for i in range(m.size)]
    pairs = [(i, j) for i, j in pairs if 'CA' in dict(prot[i][1])]
    if len(pairs) < 0.8 * len(prot):
        raise ValueError('only %d of %d residues matched to their beads' % (len(pairs), len(prot)))
    a, b = np.array([dict(prot[i][1])['CA'] for i, _ in pairs]), np.array([bb[j][2] for _, j in pairs])
    q, t = lumen.onto(a, b)
    off = float(np.sqrt((((a @ q.T + t) - b) ** 2).sum(1).mean()))
    if off > 3:
        raise ValueError('the protein is %.1f Å from its beads' % off)
    return [(r, [(n, tuple(q @ np.array(x) + t)) for n, x in atoms]) for r, atoms, _ in prot], [(n, np.array(x) @ q.T + t) for n, x in seen], off


def bilayers(phosphate, up):
    """[(centre, half its thickness)], one or two, from the phosphate heights and whether each lipid faces up."""
    import numpy as np
    part = np.zeros(len(phosphate), int)
    cuts = []
    for way in (True, False):
        z = np.sort(phosphate[up == way])
        gap = np.diff(z)
        cuts.append((float(gap.max()), z[gap.argmax()] + gap.max() / 2))
    if min(c[0] for c in cuts) > 25:
        for way, (_, at) in zip((True, False), cuts):
            part[(up == way) & (phosphate > at)] = 1
    return [((np.median(phosphate[(part == k) & up]) + np.median(phosphate[(part == k) & ~up])) / 2,
             (np.median(phosphate[(part == k) & up]) - np.median(phosphate[(part == k) & ~up])) / 2) for k in sorted(set(part))]


def change(prot, lipids, water, allowed, seen=()):
    """(which lipids to turn into water, lipids to add, which water to take out, what was done)"""
    import numpy as np
    import connected
    import lumen
    X = np.array([[b[2] for b in m] for m in lipids])
    P = X[:, [b[1] for b in lipids[0]].index('PO4')]
    up = P[:, 2] > X[:, 4:, 2].mean(1)
    W = np.array([b[2] for b in water])
    out, add, dry, did = set(), [], np.zeros(len(water), bool), []
    judged = []
    for mid, half in bilayers(P[:, 2], up):
        z = lambda x: (x[0], x[1], x[2] - mid)      # noqa: E731
        # a bead stands for about four atoms, and MemPlug counts atoms
        beads = [(i, 'tail', 'C', z(x)) for i, m in enumerate(X) for x in m if abs(m[:, 2].mean() - mid) < half + 5 for _ in range(4)]
        found = lumen.judge([(r, [(a, z(x)) for a, x in atoms]) for r, atoms in prot], beads, half, [c for *_, c in allowed['chains']],
                                                resolved=[(n, x - [0, 0, mid]) for n, x in seen])[0]
        main = connected.through(prot, [c for *_, c in allowed['chains']], mid, half)
        for f in found:
            on = main and f['is'] != 'narrow' and connected.joined(f['way'], main['way'], main['reach'])
            likely = f['is'] != 'narrow' and (on and main['by'] == 'ring' or lumen.chance(f['r'], f['core']) >= (lumen.SURE if on else lumen.LIKELY))
            f['is'] = 'pore' if on and main['is'] == 'pore' else 'plug' if likely else ''
            if on and f['is'] == 'plug' and main['by'] == 'axis' and allowed.get('late') and not f['seen']:
                f['is'] = ''               # its lining may be missing
        judged.append((mid, half, [f for f in found if f['is']]))
    kept = any(f['is'] == 'pore' and f['seen'] for *_, found in judged for f in found)
    for mid, half, found in judged:
        for f in found:
            did.append({'is': f['is'], 'r': round(f['r'], 1), 'at': [round(v, 1) for v in f['at']], 'mid': round(float(mid), 1), 'lipids': f['lipids'], 'seen': f['seen'], 'done': ''})
            if f['is'] == 'pore' and f['lipids'] and allowed['pore']:
                did[-1]['done'] = 'left: lipid is seen in it' if kept else 'lipid beads turned into water'
                if not kept:
                    out |= set(f['held'])
            if f['is'] == 'plug' and not f['lipids'] and f['r'] >= PLUG and (allowed['plug'] or f['seen']):
                n = max(1, round(np.pi * f['r'] ** 2 / AREA))
                c = np.array(f['at'])
                for way in (True, False):
                    side = np.flatnonzero((up == way) & (np.abs(P[:, 2] - mid) < half + 15) & (np.abs(X[:, :, 2].mean(1) - mid) < half))
                    height = np.median(P[side[np.argsort(np.hypot(*(P[side, :2] - c).T))[:20]], 2])
                    # the slimmest lipids of that leaflet, tails on the lumen's axis or spread round it
                    slim = side[np.argsort(np.ptp(X[side][:, :, :2], axis=1).max(1))[:n]]
                    for k, i in enumerate(slim):
                        a = 2 * np.pi * k / n + (0 if way else np.pi / n)
                        to = c + (0 if n == 1 else f['r'] / 2) * np.array([np.cos(a), np.sin(a)])
                        x = X[i] - np.r_[X[i, 4:, :2].mean(0), P[i, 2]] + np.r_[to, height]
                        add.append([[b[0], b[1], list(v)] for b, v in zip(lipids[i], x)])
                        dry |= (np.linalg.norm(W[:, None] - x[None], axis=2) < 4.0).any(1)
                dry |= (np.hypot(*(W[:, :2] - c).T) < f['r'] + 1.5) & (np.abs(W[:, 2] - mid) < half - 5)
                did[-1]['done'] = '%d lipids put in' % (2 * n)
    return out, add, dry, did


def run(gro, top, atoms, allowed):
    title, beads, box = read_gro(gro)
    head, mols, front, parts = split(top, beads)
    lines = [k for k in parts if mols[k][0] == 'DPPC']
    wet = [k for k in parts if mols[k][0] == 'W']
    if not lines or not wet or any(mols[k][0] not in ('DPPC', 'W', 'NA', 'CL') for k in parts):
        return {'done': False, 'why': 'not a plain DPPC system'}
    prot = protein(atoms)
    laid, seen, off = lay(prot, front, allowed.get('seen') or ())
    order = sorted(lines)
    lipids, home = [], []
    for k in order:
        for i in range(0, len(parts[k]), BEADS):
            lipids.append(parts[k][i:i + BEADS])
            home.append(k)
    wline = max(wet)
    water = parts[wline]
    out, add, dry, did = change(laid, lipids, water, dict(allowed, chains=prot), seen)
    report = {'done': bool(out or add), 'fit_A': round(off, 2), 'lumens': did, 'lipids_to_water': len(out), 'lipids_added': len(add), 'water_beads_removed': int(dry.sum())}
    if not (out or add):
        return report
    new = {k: [m for i, m in enumerate(lipids) if home[i] == k and i not in out] for k in order}
    new[order[-1]] += add
    wets = [[b] for b, d in zip(water, dry) if not d] + [[['W', 'W', b[2]]] for i in sorted(out) for b in lipids[i]]
    molecules, last = [], None
    # the protein keeps its residues; every other molecule here is one residue
    raw = Path(gro).read_text().splitlines()[2:2 + len(front)]
    for l, b in zip(raw, front):
        if l[:10] != last:
            molecules.append([])
        last = l[:10]
        molecules[-1].append(b)
    for k in sorted(parts):
        this = new[k] if k in new else wets if k == wline else [[b] for b in parts[k]]
        molecules += this
        mols[k][1] = len(this)
    write_gro(gro, title + ' (lumens filled)', molecules, box)
    Path(top).write_text('\n'.join(head + ['; name  number'] + ['%-10s %7d' % tuple(m) for m in mols]) + '\n')
    report['molecules'] = [m for m in mols if m[1]]
    return report


def install():
    where = Path(importlib.util.find_spec('mempro').submodule_search_locations[0]) / 'Insane4MemPrO.py'
    s = where.read_text()
    if MARK not in s:
        where.write_text(s.rstrip() + '\n\n%s\nif __import__("os").environ.get("LUMENFILL_RULES"):\n\t__import__("subprocess").run([sys.executable, %r, "--after"] + sys.argv[1:], check=True)\n' % (MARK, str(Path(__file__).resolve())))
    print('Insane4MemPrO: lumens filled after a build (%s)' % where)


if __name__ == '__main__':
    if sys.argv[1] == '--install':
        install()
    elif sys.argv[1] == '--look':
        found = look(*sys.argv[2:4])
        Path(sys.argv[4]).write_text(json.dumps(found) + '\n')
        print('lumens:', {k: found[k] for k in ('pore', 'plug')}, 'lipids and detergents seen:', len(found['seen']))
    else:
        given = dict(zip(sys.argv[2:], sys.argv[3:]))
        try:
            report = run(given['-o'], given['-p'], os.environ['LUMENFILL_PROTEIN'], json.loads(Path(os.environ['LUMENFILL_RULES']).read_text()))
        except (ValueError, KeyError, StopIteration) as e:       # the system as Insane4MemPrO built it still stands
            report = {'done': False, 'why': '%s: %s' % (type(e).__name__, e)}
        print('lumens:', json.dumps(report))
        if os.environ.get('LUMENFILL_REPORT'):
            Path(os.environ['LUMENFILL_REPORT']).write_text(json.dumps(report, indent=1) + '\n')
