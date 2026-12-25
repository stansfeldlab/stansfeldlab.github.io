#!/usr/bin/env python3
"""Make the installed cg2at-lite answer its own disulphide question from the input structure.

For a chain it could not match in full to the atomistic input, cg2at-lite 0.9.6 looks for cysteine pairs within 7 A in
its coarse-grained model and asks at the terminal whether each is bonded. With no terminal it asks for ever. Its
-silent option accepts every pair, which invents bonds (22RE 103-114, 7.6 A apart; the cysteines of iron-sulphur
clusters), and refusing every pair loses real ones (10VS 130-144, 2.03 A).

The atomistic input is still in memory at that point, so the pair is looked up there: both residues are located by the
sequence around them, in every input chain that has it, and the pair is bonded if any two of those cysteines have their
sulphurs within 2.5 A. A pair that cannot be located stops the build rather than being guessed.

Usage: patch_cg2at_disulphides.py     (patches the cg2at_lite package of this Python environment; safe to repeat)
"""
import importlib.metadata
import importlib.util
import sys
from pathlib import Path

VERSIONS = ('0.9.6',)
MARK = '# --- MemProtMD: disulphides from the input structure ---'
PATCH = MARK + '''
def ask_if_disulphide(chain, res_1, res_2, cutoff=2.5, window=5):
    cg = list(g_var.seq_cg['PROTEIN'][chain])
    def sulphurs(index):
        found = []
        for raw, residues in g_var.atomistic_protein_input_raw.items():
            blocks = difflib.SequenceMatcher(None, cg, list(g_var.seq_at['PROTEIN'][raw]), autojunk=False).get_matching_blocks()
            for a, b, size in blocks:
                if size >= window and a <= index < a + size:
                    atoms = list(residues.values())[b + index - a].values()
                    found += [atom['coord'] for atom in atoms if atom['res_type'] == 'CYS' and atom['atom'].upper() == 'SG']
        return found
    pair = [sulphurs(int(r)) for r in (res_1, res_2)]
    name = 'chain ' + str(chain) + ' ' + str(res_1) + '--' + str(res_2)
    if not pair[0] or not pair[1]:
        raise SystemExit('ERROR: cannot tell whether ' + name + ' is a disulphide bond: cysteine not found in the input structure')
    dist = min(float(np.linalg.norm(np.array(x) - np.array(y))) for x in pair[0] for y in pair[1])
    print('Disulphide bond in ' + name + ': ' + ('yes' if dist <= cutoff else 'no') + ' (S-S %.2f A in the input structure)' % dist)
    return dist <= cutoff
'''


def patch(path):
    s = path.read_text()
    if MARK in s:
        return False
    for need in ('def ask_if_disulphide(chain, res_1, res_2):', 'import difflib', 'import numpy as np', 'g_var'):
        if need not in s:
            raise SystemExit('cg2at-lite has changed: %r not found in %s' % (need, path))
    path.write_text(s.rstrip('\n') + '\n\n\n' + PATCH)
    return True


if __name__ == '__main__':
    version = importlib.metadata.version('cg2at-lite')
    if version not in VERSIONS:
        print('cg2at-lite %s: not patched (written for %s)' % (version, ', '.join(VERSIONS)))
        sys.exit(0)
    where = Path(importlib.util.find_spec('cg2at_lite').submodule_search_locations[0]) / 'bin' / 'at_mod_p.py'
    print('cg2at-lite %s: disulphides from the input structure (%s)' % (version, 'patched' if patch(where) else 'already patched'))
