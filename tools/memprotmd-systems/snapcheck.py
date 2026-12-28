#!/usr/bin/env python3
"""Is a MemProtMD snapshot whole? Some files at Oxford break off part-way: 9QP4's stops in the middle of a line, after
63 of its 620 residues, and 9TBY's after 403 of 1,149. A CCD2MD system cannot be superposed on one of those, so
assemble_all.sh then uses the protein in MemPrO's frame, as for an entry with no snapshot.

Usage: snapcheck.py SNAPSHOT.pdb PREPARED.pdb     exit status 0: whole; 3: breaks off (says so); others: an error
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sidecheck  # noqa: E402

WHOLE = 0.98        # of the prepared protein's residues, at least (preparation only ever removes residues)


def main(snapshot, prepared):
    have, want = len(sidecheck.ca(snapshot)[0]), len(sidecheck.ca(prepared)[0])
    if not want:
        raise SystemExit(f'{prepared}: no protein')
    if have >= WHOLE * want:
        return 0
    print(f'the snapshot breaks off: {have} of {want} residues')
    return 3


if __name__ == '__main__':
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    sys.exit(main(*sys.argv[1:]))
