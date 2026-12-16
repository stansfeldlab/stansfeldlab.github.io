#!/usr/bin/env python3
"""Collect a CCD2MD system's complete GROMACS topology into one folder, and check that GROMACS reads it.

collect: topol.top, every .itp it includes (followed recursively, #ifdef'd includes too, so nothing grompp may be
asked for is left out) and every other atomistic .itp of the build (molecule_*.itp are the CG build's own
topologies). An include is looked up next to the file that includes it, then in the build folder, then in CG2AT's
protein folder (<ID>_CG2AT/PROTEIN: CCD2MD leaves PROTEIN_n_{very_low,low,mid,high,very_high}_posre.itp there).
The system's force field (charmm36-ccd2md.ff, whose ffbonded_combined.itp CCD2MD cuts to the system) comes along
as the files forcefield.itp includes. A missing include is an error, except inside an #ifdef block: cg2at-lite's
lipid topologies include "../restraints/<LIPID>_rest.itp" under #ifdef REST_ON (the CHARMM-GUI dihedral restraints)
but do not ship those files. Such includes are left as they are and listed (unresolved.json), so the topology is
not edited and anyone running it knows which define it cannot take.

check: gmx grompp with each of the given .mdp files on the collected folder and the system's structure; writes a
JSON record (per mdp: ok, warnings, notes, the defines it used).

Usage: topology.py collect BUILD_DIR ID OUT_DIR
       topology.py check TOPOLOGY_DIR STRUCTURE OUT.json MDP...
"""
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

INCLUDE = re.compile(r'^\s*#include\s+"([^"]+)"')
CONDITION = re.compile(r'^\s*#(ifdef|ifndef|if|else|endif)\b')


def find(name, here, build, ident):
    for base in (here, build, os.path.join(build, f'{ident}_CG2AT', 'PROTEIN')):
        p = os.path.normpath(os.path.join(base, name))
        if os.path.isfile(p):
            return p
    return None


def closure(build, ident):
    """({path relative to the topology folder: source file} for topol.top and everything it includes,
    [unresolved conditional includes])."""
    build = os.path.abspath(build)
    files, todo = {'topol.top': os.path.join(build, 'topol.top')}, [('topol.top', os.path.join(build, 'topol.top'))]
    unresolved = []
    while todo:
        rel, src = todo.pop()
        guards = []
        for line in open(src, errors='replace'):
            c = CONDITION.match(line)
            if c:
                if c.group(1) in ('ifdef', 'ifndef', 'if'):
                    guards.append(line.strip())
                elif c.group(1) == 'endif' and guards:
                    guards.pop()
                continue
            m = INCLUDE.match(line)
            if not m:
                continue
            name = m.group(1)
            found = find(name, os.path.dirname(src), build, ident)
            if found is None and guards:
                unresolved.append({'file': rel, 'include': name, 'under': guards[-1]})
                continue
            if found is None:
                raise FileNotFoundError(f'{rel} includes {name}, which is not in the build')
            # where grompp will look for it in the published folder: next to the including file
            inc = os.path.normpath(os.path.join(os.path.dirname(rel), name))
            if inc.startswith('..') or os.path.isabs(inc):
                raise ValueError(f'{rel} includes {name}, outside the topology folder')
            if inc not in files:
                files[inc] = found
                todo.append((inc, found))
    for itp in sorted(os.listdir(build)):
        if itp.endswith('.itp') and not itp.startswith('molecule_') and itp not in files:
            files[itp] = os.path.join(build, itp)
    return files, unresolved


def collect(build, ident, out):
    if os.path.exists(out):
        raise FileExistsError(out)
    files, unresolved = closure(build, ident)
    for rel, src in sorted(files.items()):
        os.makedirs(os.path.join(out, os.path.dirname(rel)), exist_ok=True)
        shutil.copyfile(src, os.path.join(out, rel))
    # kept beside the topology folder, not in it: the folder holds exactly the topology
    json.dump(unresolved, open(out.rstrip('/') + '-unresolved.json', 'w'), indent=1)
    return sorted(files)


def check(topology, structure, out, mdps, gmx='gmx'):
    record = {}
    for mdp in mdps:
        with tempfile.TemporaryDirectory() as tmp:
            work = os.path.join(tmp, 'topology')
            shutil.copytree(topology, work)
            shutil.copyfile(structure, os.path.join(work, 'structure.pdb'))
            shutil.copyfile(mdp, os.path.join(work, 'run.mdp'))
            r = subprocess.run([gmx, 'grompp', '-f', 'run.mdp', '-c', 'structure.pdb', '-r', 'structure.pdb',
                                '-p', 'topol.top', '-o', 'run.tpr', '-maxwarn', '0'], cwd=work,
                               capture_output=True, text=True)
            log = r.stdout + r.stderr
            defines = [l.split('=', 1)[1].strip() for l in open(mdp) if re.match(r'\s*define\s*=', l)]
            record[os.path.basename(mdp)] = {
                'ok': r.returncode == 0 and os.path.isfile(os.path.join(work, 'run.tpr')),
                'defines': defines[0] if defines else '',
                'warnings': len(re.findall(r'^WARNING \d+', log, re.M)),
                'notes': len(re.findall(r'^NOTE \d+', log, re.M)),
                'errors': re.findall(r'^ERROR \d+ \[.*?\n\n', log, re.M | re.S)[:3] +
                          ([log[-600:]] if r.returncode and 'ERROR' not in log else [])}
    json.dump(record, open(out, 'w'), indent=1)
    return record


if __name__ == '__main__':
    if len(sys.argv) == 5 and sys.argv[1] == 'collect':
        print('\n'.join(collect(sys.argv[2], sys.argv[3], sys.argv[4])))
    elif len(sys.argv) >= 6 and sys.argv[1] == 'check':
        rec = check(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5:])
        print(json.dumps(rec, indent=1))
        sys.exit(0 if all(v['ok'] for v in rec.values()) else 1)
    else:
        sys.exit(__doc__)
