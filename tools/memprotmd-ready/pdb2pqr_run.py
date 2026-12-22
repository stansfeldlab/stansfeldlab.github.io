#!/usr/bin/env python3
"""Run pdb2pqr30 as MemProtMD's ready.pdb needs it: to complete missing heavy atoms within residues.

Two changes from a plain pdb2pqr30 run, both for structures the older pdb2pqr behind Oxford's ready.pdb files
repaired:
  * no limit on the share of heavy atoms to rebuild (pdb2pqr 3 refuses above 10%; 3ME1, a low-resolution structure
    with most side chains truncated, misses 35%, and Oxford's file has them all);
  * a hydrogen pdb2pqr cannot place (its tetrahedral rebuild fails on an N-terminal proline, as in 3ME1) is skipped
    rather than stopping the run: pdb2gmx -ignh discards and rebuilds every hydrogen afterwards. Its check that the
    total charge is a whole number is then off too: the PQR charges are not used (pdb2gmx assigns its own).

Usage: pdb2pqr_run.py PDB2PQR30-ARGUMENTS...
"""
import sys

import pdb2pqr.aa as aa
import pdb2pqr.main as main

main.REPAIR_LIMIT = 1.0
main.noninteger_charge = lambda *args, **kwargs: None
_rebuild = aa.Amino.rebuild_tetrahedral


def rebuild_tetrahedral(self, atomname):
    try:
        return _rebuild(self, atomname)
    except AttributeError:
        return True          # skipped: pdb2gmx rebuilds hydrogens


aa.Amino.rebuild_tetrahedral = rebuild_tetrahedral

if __name__ == '__main__':
    sys.argv[0] = 'pdb2pqr30'
    main.main()
