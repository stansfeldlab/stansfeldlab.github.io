#!/usr/bin/env python3
"""Let the installed Insane4MemPrO solvate a protein with beads at the edge of its box.

MemPrO 0.9.7's Insane4MemPrO.py marks the grid cells the protein takes up before it fills the protein's inside with
solvent. A bead at or past the far x or y edge gets an index one past the grid ("index 23 is out of bounds for axis 1
with size 23") and ends the build. The box is periodic: beads past the near edge already wrap (a negative index), and
the next step of the same function wraps both. This wraps the far edge too.

Usage: patch_insane_solvent.py     (patches the mempro package of this Python environment; safe to repeat)
"""
import importlib.metadata
import importlib.util
import sys
from pathlib import Path

VERSIONS = ('0.9.7',)
OLD = '\t\t\t\twater_layer[px,py] = 1\n'
NEW = '\t\t\t\twater_layer[px % nx,py % ny] = 1     # MemProtMD: the box is periodic\n'


def patch(path):
    s = path.read_text()
    if NEW in s:
        return False
    if s.count(OLD) != 1:
        raise SystemExit('Insane4MemPrO has changed: the solvent grid line was not found once in %s' % path)
    path.write_text(s.replace(OLD, NEW))
    return True


if __name__ == '__main__':
    version = importlib.metadata.version('mempro')
    if version not in VERSIONS:
        print('mempro %s: solvent edge not patched (written for %s)' % (version, ', '.join(VERSIONS)))
        sys.exit(0)
    where = Path(importlib.util.find_spec('mempro').submodule_search_locations[0]) / 'Insane4MemPrO.py'
    print('mempro %s: solvent grid wraps at the box edge (%s)' % (version, 'patched' if patch(where) else 'already patched'))
