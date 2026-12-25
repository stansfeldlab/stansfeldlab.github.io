#!/usr/bin/env python3
"""Build a protein's biological assembly by putting copies of one subunit onto a template's chains.

For an entry deposited as a single subunit (SthK, 35VD-35VL and 35VT: one chain of a tetramer from symmetry-expanded
particles), or for an AlphaFold model, the assembly is made by superposing the subunit on each chain of a template
that holds the whole thing (35VC). Matching is by sequence, over the Ca atoms of the residues the two share
(a pairwise alignment, so a model longer than the structure is fine), and the fit is Kabsch.

Checks, so that a bad assembly is not published:
  identity     of the subunit's sequence against each template chain. A chain of another protein (1K4C's Fab) is
               not a copy of the subunit and is left out, so the assembly holds the subunit's own oligomer
  rmsd         of the fitted Ca atoms, per copy
  clashes      pairs of Ca atoms under CLASH A between different copies
  contacts     Ca pairs under CONTACT A between copies, against the template's own count (the subunits must touch
               each other the way the template's do)
  rings        whether the copies sit in one ring or in two back to back. Two rings is a gap junction (connexins,
               innexins) or a junctional aquaporin array: it spans two membranes, which the systems here do not
               build, so it is held however well it fits. Which state a structure is meant to be is the depositor's,
               so a hemichannel is never completed into a gap junction here.
A result that fails any of MAX_RMSD, MAX_CLASHES or MIN_CONTACT_FRACTION is reported 'hold' rather than 'ok'.

Usage: from_template.py TEMPLATE.{cif,pdb} SUBUNIT.{cif,pdb} OUT.pdb REPORT.json [--chains A,B] [--label TEXT]
"""
import argparse
import copy
import json

import gemmi
import numpy as np

CLASH = 3.0
CONTACT = 8.0
MAX_RMSD = 3.0
MAX_CLASHES = 10    # CA pairs under CLASH A, over the whole assembly: a few at an interface go in the minimisation
MIN_CONTACT_FRACTION = 0.5
MIN_IDENTITY = 0.9
NAMES = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789'
MAX_RING_SPREAD = 15.0   # A between the copies' centres along the pore axis: more than this is two rings


def rings(centres):
    """(spread along the axis through the ring, A) for the copies' centres: about zero for one ring, the width of a
    gap junction for two. The axis is the direction in which the centres vary least, which for a ring of subunits in
    a membrane is the pore axis."""
    if len(centres) < 3:
        return 0.0
    c = np.array(centres)
    axis = np.linalg.svd(c - c.mean(0))[2][-1]
    d = (c - c.mean(0)) @ axis
    return float(d.max() - d.min())


def chains_of_model(model):
    """{chain name: its sequence and CA atoms} for a model already cleaned (no ligands, no alternatives)."""
    out = {}
    for chain in model:
        poly = chain.get_polymer()
        seq = gemmi.one_letter_code(poly.extract_sequence())
        ca = {}
        for i, res in enumerate(poly):
            atom = res.find_atom('CA', '*')
            if atom:
                ca[i] = np.array([atom.pos.x, atom.pos.y, atom.pos.z])
        if len(ca) >= 10:
            out[chain.name] = {'seq': seq, 'ca': ca, 'chain': chain}
    return out


def chains_of(path, assembly=False):
    """{chain name: sequence and CA atoms}. With assembly, the entry's first biological assembly, as the systems are
    built (tools/memprotmd-ready/from_cif.py): a template's whole oligomer is often not in the deposited file."""
    st = gemmi.read_structure(str(path))
    st.setup_entities()
    if assembly and st.assemblies:
        model = gemmi.make_assembly(st.assemblies[0], st[0], gemmi.HowToNameCopiedChain.Short)
        st.add_model(model)
        del st[0]
        st.setup_entities()
    st.remove_ligands_and_waters()
    st.remove_alternative_conformations()
    st.remove_hydrogens()
    return st, chains_of_model(st[0])


def pairs(a, b):
    """[(index in a, index in b)] of the residues the two sequences share, by alignment."""
    r = gemmi.align_string_sequences(list(a['seq']), list(b['seq']), [], gemmi.AlignmentScoring('p'))
    i = j = 0
    out = []
    for op in r.cigar_str().replace('M', 'M ').replace('I', 'I ').replace('D', 'D ').split():
        n, kind = int(op[:-1]), op[-1]
        if kind == 'M':
            for k in range(n):
                if a['seq'][i + k] == b['seq'][j + k] and i + k in a['ca'] and j + k in b['ca']:
                    out.append((i + k, j + k))
            i += n
            j += n
        elif kind == 'I':
            i += n
        else:
            j += n
    identity = len(out) / max(1, min(len(a['seq']), len(b['seq'])))
    return out, identity


def fit(mobile, target):
    """Rotation and translation taking the mobile points onto the target (Kabsch), and the RMSD."""
    mc, tc = mobile.mean(0), target.mean(0)
    u, _, vt = np.linalg.svd((mobile - mc).T @ (target - tc))
    d = np.sign(np.linalg.det(u @ vt))
    rot = (u @ np.diag([1, 1, d]) @ vt).T
    moved = (mobile - mc) @ rot.T + tc
    return rot, tc - mc @ rot.T, float(np.sqrt(((moved - target) ** 2).sum(1).mean()))


def close_pairs(a, b, cutoff):
    if not len(a) or not len(b):
        return 0
    ns = gemmi.NeighborSearch  # not used: a plain distance count is enough for Ca atoms
    d = np.linalg.norm(a[:, None, :] - b[None, :, :], axis=2)
    return int((d < cutoff).sum())


def build_model(template_path, subunit_model, want=None, label=''):
    """(a model of the copies, the report). The subunit comes as a gemmi Model, so residues keep what they carry
    (label_seq, which says where the chain breaks are); nothing goes through a file in between."""
    t_st, t_chains = chains_of(template_path, assembly=True)
    s_chains = chains_of_model(subunit_model)
    if not s_chains:
        raise SystemExit('the subunit has no protein chain')
    sub = s_chains[sorted(s_chains)[0]]
    names = [c for c in (want or sorted(t_chains)) if c in t_chains]
    if not names:
        raise SystemExit('none of those chains are in the template')
    model = gemmi.Model('1')
    report = {'template': str(template_path), 'label': label, 'copies': []}
    placed, t_placed, centres = [], [], []
    for n, name in enumerate(names):
        tgt = t_chains[name]
        idx, identity = pairs(sub, tgt)
        if identity < MIN_IDENTITY or len(idx) < 10:
            report['copies'].append({'template_chain': name, 'identity': round(identity, 3),
                                     'matched_residues': len(idx), 'why': 'the subunit is not this chain'})
            continue
        rot, shift, rmsd = fit(np.array([sub['ca'][i] for i, _ in idx]), np.array([tgt['ca'][j] for _, j in idx]))
        chain = gemmi.Chain(NAMES[n % len(NAMES)])
        for res in sub['chain'].get_polymer():
            r = copy.deepcopy(res)
            for atom in r:
                p = np.array([atom.pos.x, atom.pos.y, atom.pos.z]) @ rot.T + shift
                atom.pos = gemmi.Position(*p)
            chain.add_residue(r)
        model.add_chain(chain)
        placed.append(np.array([sub['ca'][i] @ rot.T + shift for i in sorted(sub['ca'])]))
        t_placed.append(np.array([tgt['ca'][j] for j in sorted(tgt['ca'])]))
        centres.append(placed[-1].mean(0))
        report['copies'].append({'template_chain': name, 'chain': chain.name, 'identity': round(identity, 3),
                                 'matched_residues': len(idx), 'rmsd_A': round(rmsd, 2)})
    clashes = contacts = t_contacts = 0
    for i in range(len(placed)):
        for j in range(i + 1, len(placed)):
            clashes += close_pairs(placed[i], placed[j], CLASH)
            contacts += close_pairs(placed[i], placed[j], CONTACT)
            t_contacts += close_pairs(t_placed[i], t_placed[j], CONTACT)
    other = sum(1 for c in report['copies'] if 'rmsd_A' not in c)
    worst = max((c.get('rmsd_A', 0) for c in report['copies']), default=0)
    fraction = contacts / t_contacts if t_contacts else 0.0
    reasons = []
    if len(placed) < 2:
        reasons.append('%d copy of the subunit in the template: no assembly to build' % len(placed))
    if worst > MAX_RMSD:
        reasons.append('worst fit %.2f A, over %.1f' % (worst, MAX_RMSD))
    if clashes > MAX_CLASHES:
        reasons.append('%d CA pairs under %.1f A between subunits' % (clashes, CLASH))
    spread = rings(centres)
    if spread > MAX_RING_SPREAD:
        reasons.append('the copies sit in two rings %.0f A apart: a gap junction or junctional array, which spans '
                       'two membranes' % spread)
    if fraction < MIN_CONTACT_FRACTION:
        reasons.append('subunits touch less than the template (%.0f%% of its contacts)' % (100 * fraction))
    report.update(chains=len(placed), worst_rmsd_A=round(worst, 2), clashes=clashes, contacts=contacts,
                  other_chains=other, template_contacts=t_contacts, contact_fraction=round(fraction, 2), ring_spread_A=round(spread, 1),
                  call='ok' if not reasons else 'hold', reasons=reasons)
    return model, report


def build(template_path, subunit_path, out_path, want=None, label=''):
    """As build_model, from a file, writing the assembly to out_path."""
    st, _ = chains_of(subunit_path)
    model, report = build_model(template_path, st[0], want, label)
    out = gemmi.Structure()
    out.cell, out.spacegroup_hm = st.cell, 'P 1'
    out.add_model(model)
    out.setup_entities()
    out.write_pdb(str(out_path))
    report['subunit'] = str(subunit_path)
    return report


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('template')
    ap.add_argument('subunit')
    ap.add_argument('out')
    ap.add_argument('report')
    ap.add_argument('--chains')
    ap.add_argument('--label', default='')
    a = ap.parse_args()
    r = build(a.template, a.subunit, a.out, a.chains.split(',') if a.chains else None, a.label)
    json.dump(r, open(a.report, 'w'), indent=1)
    print(json.dumps({k: r[k] for k in ('chains', 'worst_rmsd_A', 'clashes', 'contact_fraction', 'ring_spread_A',
                                        'call', 'reasons')}))
