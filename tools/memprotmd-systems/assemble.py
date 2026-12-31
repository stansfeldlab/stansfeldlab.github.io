#!/usr/bin/env python3
"""Lay out one entry's CCD2MD builds in the PDB-first layout (tools/memprotmd-layout), with every deliverable,
the website's viewer files and metadata, all 'staged' (the publish workflow marks them validated after review).

  input/<id>.cif                      the deposited entry (wwPDB/RCSB mmCIF)
  mempro/oriented.pdb, info_rank_1.txt
                                      MemPrO's orientation from the DPPC build (the prediction both CCD2MD builds use
                                      for MemPrOD; the physiological build reruns MemPrO, compared in its metadata)
  mempro/martinize/                   martinize2's output that MemPrO and the builds used: protein.pdb, protein.top and the
                                      molecule files it includes, for a later build (ccd2md -mzin)
  memprod/deformed.pdb, analysis/, Membrane_Data/
                                      MemPrOD's deformed membrane and its data (DPPC build)
  ccd2md/<membrane>/structure.pdb     the atomistic system (protein, lipids, water, ions)
                    topology/         topol.top, every .itp it includes and the system's force field
                                      (charmm36-ccd2md.ff/: the files forcefield.itp includes), as collected and
                                      checked with gmx grompp in the build (topology.py)
                    parameters/       CCD2MD's atomistic minimisation, equilibration and production .mdp files
                    build/            command, prepare/result/author-map records of the build
  */web.pdb ...                       the slim Mol* files (web_views.py)

Usage: assemble.py ID OUT_ROOT --cif DEPOSITED.cif [--reference web_vis.pdb] --dppc BUILD_DIR
                   [--physiological BUILD_DIR --assignment ASSIGNMENT.json] --software k=v ... --run RUN_URL
       assemble.py ID OUT_ROOT --cif DEPOSITED.cif [--reference web_vis.pdb] --saved POSE_DIR
                   --physiological BUILD_DIR --assignment ASSIGNMENT.json --software k=v ... --run RUN_URL
A BUILD_DIR is a CCD2MD build as the systems workflow keeps it: ID.pdb, ID-prepared.pdb, result.json,
command.txt, topology/ with topology-unresolved.json and grompp.json (topology.py), and ID_MemPrO/Rank_1/...

With --saved POSE_DIR instead of --dppc (saved_pose.py: the published entry's MemPrO and MemPrOD results), only the
physiological dataset is laid out, to be added to the published entry (publish.py --add): the others stay 'pending'
here, and are reported as 'published'.
"""
import argparse
import glob
import hashlib
import json
import os
import re
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'memprotmd-layout'))
sys.path.insert(0, os.path.join(HERE, '..', 'memprotmd-views'))
import layout  # noqa: E402
import web_views  # noqa: E402
import curved  # noqa: E402  (on the path since web_views)

AA_MDP = ['em.mdp', '10ns-pr-membrane.mdp', '500ns-membrane.mdp']
FORCEFIELD = 'charmm36-ccd2md.ff'


def copy(src, dst):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    shutil.copyfile(src, dst)


def keep_martinize(build, ident, dst):
    """Copy martinize2's output from a build to DST, only as a whole; False if the build does not have all of it."""
    top = os.path.join(build, f'{ident}_proteinCG.top')
    pdb = os.path.join(build, f'{ident}_proteinCG.pdb')
    if not (os.path.isfile(top) and os.path.isfile(pdb)):
        return False
    names = set(re.findall(r'^#include "(molecule_\d+\.itp)"', open(top).read(), re.M))
    if not names or not all(os.path.isfile(os.path.join(build, n)) for n in names):
        return False
    copy(pdb, os.path.join(dst, 'protein.pdb'))
    copy(top, os.path.join(dst, 'protein.top'))
    for n in names:
        copy(os.path.join(build, n), os.path.join(dst, n))
    return True


def bb(path):
    out = []
    for l in open(path):
        if l.startswith(('ATOM', 'HETATM')) and l[12:16].strip() == 'BB' and l[17:21].strip() != 'DUM':
            out.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return np.array(out)


def orientation_difference(a, b):
    """Angle (deg) between the membrane normals (z) of two MemPrO orientations of the same protein, and the
    difference in the protein's height along the normal (A)."""
    p, q = bb(a), bb(b)
    if len(p) != len(q) or not len(p):
        return None
    pc, qc = p - p.mean(0), q - q.mean(0)
    u, _, vt = np.linalg.svd(pc.T @ qc)
    d = np.sign(np.linalg.det(u @ vt))
    r = u @ np.diag([1, 1, d]) @ vt       # p @ r ~ q
    n = np.array([0, 0, 1.0]) @ r
    return {'normal_angle_deg': round(float(np.degrees(np.arccos(np.clip(n[2], -1, 1)))), 1),
            'centre_height_difference_angstrom': round(float(q.mean(0)[2] - (p.mean(0) @ r)[2]), 1)}


def passed(record):
    """verify_output.py's outcome: 'pass', 'pass, check orientation' (kept, flagged in the record) or 'fail'."""
    return str(record.get('outcome') or '').startswith('pass')


def ccd2md_dataset(entry, name, build, ident, ccd2md_dir):
    """Copy one CCD2MD build into ENTRY/NAME; return its build record. A build that did not pass keeps only its
    records (build/)."""
    d = os.path.join(entry, name)
    result = json.load(open(os.path.join(build, 'result.json')))
    for rel in ('command.txt', 'prepare.json', 'ready.json', 'result.json', 'author-map.json',
                f'{ident}-author-map.tsv', 'source.tsv', 'sidecheck.json', 'neutralise.json', 'posecheck.json', 'lumenfill.json'):
        if os.path.isfile(os.path.join(build, rel)):
            copy(os.path.join(build, rel), os.path.join(d, 'build', rel.replace(f'{ident}-', '')))
    record = {'outcome': result.get('outcome'), 'problems': result.get('problems', []),
              'residues_in': result.get('residues_in'), 'residues_out': result.get('residues_out'),
              # the same bonded protein segments as the input, in any order; chain_order_kept says whether
              # CCD2MD also kept their order
              'sequence_identical': result.get('sequence_identical'),
              'chain_order_kept': result.get('chain_order_kept'),
              # 'jointly': one superposition of the whole assembly; 'per chain': the worst chain's own fit
              # (symmetry copies or large homo-oligomers), which does not check how the chains are arranged
              'ca_rmsd_to_deposited': (result.get('author_map') or {}).get('ca_rmsd_after_superposition'),
              'ca_rmsd_matched': (result.get('author_map') or {}).get('matched'),
              'command': open(os.path.join(build, 'command.txt')).read().strip()}
    # counter-ions added after CCD2MD where the atomistic protein charge differed from the coarse-grained one
    if os.path.isfile(os.path.join(build, 'neutralise.json')):
        record['neutralise'] = json.load(open(os.path.join(build, 'neutralise.json')))
    # the protein's pose in the membrane (posecheck.py); publish.py holds an entry whose pose is off
    if os.path.isfile(os.path.join(build, 'lumenfill.json')):      # lipid turned into water in pores, or put in plugs
        record['lumens'] = json.load(open(os.path.join(build, 'lumenfill.json')))
    if os.path.isfile(os.path.join(build, 'posecheck.json')):
        record['pose_check'] = json.load(open(os.path.join(build, 'posecheck.json')))
    # an asymmetric membrane, checked against the entry's UniProt-decided orientation (sidecheck.py)
    side = os.path.join(build, 'sidecheck.json')
    if os.path.isfile(side):
        record['orientation_check'] = json.load(open(side))
        if passed(record) and record['orientation_check'].get('ok') is not True:
            record['outcome'] = 'fail'
            record['problems'] = record['problems'] + ['not confirmed the right way up for its UniProt topology']
    # and against the published builds of the same protein (kincheck.py); one the other way up is held
    if os.path.isfile(os.path.join(build, 'kincheck.json')):
        record['kin_check'] = json.load(open(os.path.join(build, 'kincheck.json')))
    if not passed(record):
        return record
    grompp = os.path.join(build, 'grompp.json')
    record['grompp'] = json.load(open(grompp)) if os.path.isfile(grompp) else None
    record['topology_unresolved_conditional_includes'] = (
        json.load(open(os.path.join(build, 'topology-unresolved.json')))
        if os.path.isfile(os.path.join(build, 'topology-unresolved.json')) else None)
    if not os.path.isfile(os.path.join(build, 'topology', 'topol.top')) or not record['grompp'] or \
            not all(v['ok'] for v in record['grompp'].values()):
        record['outcome'] = 'fail'
        record['problems'] = record['problems'] + ['the topology was not collected or GROMACS (grompp) did not read it']
        return record
    copy(os.path.join(build, f'{ident}.pdb'), os.path.join(d, 'structure.pdb'))
    for f in sorted(Path(build, 'topology').rglob('*')):
        if f.is_file():
            copy(str(f), os.path.join(d, 'topology', f.relative_to(Path(build, 'topology')).as_posix()))
    for mdp in AA_MDP:
        copy(os.path.join(ccd2md_dir, 'mdp_files', mdp), os.path.join(d, 'parameters', mdp))
    return record


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('id')
    ap.add_argument('out', type=Path)
    ap.add_argument('--cif', required=True, type=Path)
    ap.add_argument('--reference', help="the MemProtMD snapshot (web_vis.pdb); a new entry without one is "
                                        "referenced to the prepared protein in MemPrO's frame")
    ap.add_argument('--dppc')
    ap.add_argument('--saved', help="the published entry's pose (saved_pose.py): only its physiological system is new")
    ap.add_argument('--physiological')
    ap.add_argument('--assignment')
    ap.add_argument('--software', action='append', default=[])
    ap.add_argument('--ccd2md-dir', required=True, help='the installed ccd2md package, or a copy of its mdp_files/')
    ap.add_argument('--run', required=True, help='URL of the workflow run that built the systems')
    a = ap.parse_args()
    if bool(a.physiological) != bool(a.assignment):
        ap.error('--physiological and --assignment go together')
    if bool(a.dppc) == bool(a.saved) or (a.saved and not a.physiological):
        ap.error('give --dppc, or --saved with --physiological')
    key = layout.canonical(a.id)
    ident = key[-4:]
    software = dict(s.split('=', 1) for s in a.software)
    entry = layout.init(a.out, key, a.cif)          # fails if the entry folder exists
    docs = {str(p.relative_to(entry)): json.loads(p.read_text()) for p in entry.rglob('metadata.json')}
    physio = None
    if a.assignment:
        physio = json.load(open(a.assignment))
        if physio.get('entry') != key or physio.get('status') != 'assigned':
            raise ValueError(f'{a.assignment}: not an assigned preset for {key}')

    own = os.path.join(a.physiological, f'{ident}_MemPrO', 'Rank_1', 'oriented_rank_1.pdb') if a.physiological else ''
    builds = {}
    if a.saved:
        rank = os.path.join(a.saved, 'Rank_1')
    else:
        rank = os.path.join(a.dppc, f'{ident}_MemPrO', 'Rank_1')
        copy(os.path.join(rank, 'oriented_rank_1.pdb'), os.path.join(entry, 'mempro', 'oriented.pdb'))
        copy(os.path.join(rank, 'info_rank_1.txt'), os.path.join(entry, 'mempro', 'info_rank_1.txt'))
        keep_martinize(a.dppc, ident, os.path.join(entry, 'mempro', 'martinize'))
    dfm = os.path.join(rank, 'Deformations')
    if a.dppc:
        copy(os.path.join(dfm, 'Deformations.pdb'), os.path.join(entry, 'memprod', 'deformed.pdb'))
        for f in ('Energy.txt', 'HeadGroup_contacts.pdb'):
            if os.path.isfile(os.path.join(dfm, f)):
                copy(os.path.join(dfm, f), os.path.join(entry, 'memprod', 'analysis', f))
        for f in sorted(glob.glob(os.path.join(dfm, 'Membrane_Data', '*'))):
            copy(f, os.path.join(entry, 'memprod', 'Membrane_Data', os.path.basename(f)))
        for side in ('Inner', 'Outer'):        # two membranes (MemPrOD -dm): each has its own data and energy
            for f in ('Energy.txt', 'HeadGroup_contacts.pdb'):
                if os.path.isfile(os.path.join(dfm, side, f)):
                    copy(os.path.join(dfm, side, f), os.path.join(entry, 'memprod', 'analysis', f'{side}_{f}'))
            for f in sorted(glob.glob(os.path.join(dfm, side, 'Membrane_Data', '*'))):
                copy(f, os.path.join(entry, 'memprod', 'Membrane_Data', side, os.path.basename(f)))
        builds['ccd2md/dppc'] = ccd2md_dataset(str(entry), 'ccd2md/dppc', a.dppc, ident, a.ccd2md_dir)
        if not passed(builds['ccd2md/dppc']):
            raise SystemExit(f'{key}: the DPPC build did not pass; nothing assembled for the website')
    if a.physiological:
        builds['ccd2md/physiological'] = ccd2md_dataset(str(entry), 'ccd2md/physiological', a.physiological, ident,
                                                        a.ccd2md_dir)

    physio_ok = bool(a.physiological) and passed(builds['ccd2md/physiological'])
    if a.saved and not physio_ok:
        raise SystemExit(f'{key}: the physiological build did not pass; nothing to add to the published entry')
    with tempfile.TemporaryDirectory() as scratch:      # with --saved, only the new system's view is kept
        views, report = web_views.build_views(
            key, scratch if a.saved else str(entry), os.path.join(a.dppc or a.physiological, f'{ident}-prepared.pdb'),
            os.path.join(rank, 'oriented_rank_1.pdb'), os.path.join(rank, 'info_rank_1.txt'),
            os.path.join(dfm, 'Deformations.pdb'), os.path.join(a.dppc, f'{ident}.pdb') if a.dppc else None,
            a.reference, os.path.join(a.physiological, f'{ident}.pdb') if physio_ok else None, physio)
        if a.saved:
            copy(os.path.join(scratch, 'ccd2md', 'physiological', 'web.pdb'),
                 os.path.join(entry, 'ccd2md', 'physiological', 'web.pdb'))

    for name in layout.DATASETS:
        if name == 'memprotmd/dppc' or (name == 'ccd2md/physiological' and not a.physiological):
            continue
        if a.saved and name != 'ccd2md/physiological':
            continue                                    # published already, and left as it is
        meta = docs[name + '/metadata.json']
        files = []
        for p in sorted((entry / name).rglob('*')):
            if p.is_file() and p.name != 'metadata.json':
                files.append({'path': p.relative_to(entry / name).as_posix(), **layout.digest(p)})
        ok = name not in builds or passed(builds[name])
        meta.update(status='staged' if ok else 'failed', files=files, viewer=views.get(name), software=software,
                    build={'run': a.run, **({'ccd2md': builds[name]} if name in builds else {})})
        if name.startswith('ccd2md/') and ok:
            meta['forcefield'] = {'name': FORCEFIELD, 'from': f"ccd2md {software.get('ccd2md', '?')}",
                                  'path': 'topology/' + FORCEFIELD + '/',
                                  'note': 'the files forcefield.itp includes, as CCD2MD made them for this system '
                                          '(ffbonded_combined.itp cut to the parameters the system uses)'}
        if name == 'ccd2md/dppc' and ' -dm ' in builds[name]['command'].splitlines()[-1] + ' ':
            meta['membrane']['membranes'] = 2          # two bilayers (lists/double.tsv)
        if name == 'ccd2md/dppc' and any(curved.curvature(os.path.join(rank, 'info_rank_1.txt'))):
            # MemPrO -c: 1/A along x and y, above 0 where the membrane falls away from the protein's axis (+z up)
            meta['membrane']['curvature'] = list(curved.curvature(os.path.join(rank, 'info_rank_1.txt')))
        if name == 'ccd2md/dppc':
            meta['membrane'].update(leaflets={'upper': 'DPPC:1', 'lower': 'DPPC:1'},
                                    built_lipids=report['ccd2md_dppc']['lipid_molecules'])
        if name == 'ccd2md/physiological' and not physio_ok:
            meta['membrane'] = {'preset': physio['preset'], 'leaflets': {'upper': physio['upper'],
                                'lower': physio['lower']}, 'composition_source': physio['source'],
                                'localisation_evidence': physio['evidence'], 'assignment_reason': physio['reason']}
        elif name == 'ccd2md/physiological':
            meta['membrane'] = web_views.physio_membrane(physio, report)
            meta['pose'] = ("the entry's published MemPrO pose and MemPrOD deformations (ccd2md -mpin, -mdin)"
                            if '-mdin' in builds[name]['command'].splitlines()[-1] else 'predicted in this build')
            meta['mempro_orientation_vs_mempro_dataset'] = (
                orientation_difference(os.path.join(rank, 'oriented_rank_1.pdb'), own) if os.path.isfile(own) else None)
        docs['metadata.json']['datasets'][name]['status'] = meta['status']
    for rel, doc in docs.items():
        (entry / rel).write_text(json.dumps(doc, indent=2) + '\n')
    layout.check(a.out, key)
    report['datasets'] = {k: v['status'] for k, v in docs['metadata.json']['datasets'].items()}
    if a.saved:
        report['datasets'].update({k: 'published' for k in ('mempro', 'memprod', 'ccd2md/dppc')})
    print(json.dumps(report))


if __name__ == '__main__':
    main()
