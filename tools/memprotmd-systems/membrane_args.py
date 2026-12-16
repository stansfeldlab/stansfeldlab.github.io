#!/usr/bin/env python3
"""Print CCD2MD's membrane arguments for a membrane: 'dppc' (MemProtMD's default) or a physiological preset that
has a verified source (tools/memprotmd-views/physiological.py PRESETS and SOURCES).

  dppc                 -u DPPC:1 -l DPPC:1
  gram_negative_outer  -u KLA:1 -l POPE:75 -l POPG:20 -l CARD:5

Upper (-u) is +z, the extracellular side after MemPrO -side auto; lower (-l) the cytoplasmic (or periplasmic) side.
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'memprotmd-views'))
import physiological  # noqa: E402


def leaflet_args(name):
    if name == 'dppc':
        upper, lower = 'DPPC:1', 'DPPC:1'
    elif name in physiological.PRESETS and name in physiological.SOURCES:
        upper, lower = physiological.PRESETS[name]
    else:
        raise ValueError(f'{name}: not dppc or a preset with a verified source')
    return [x for c in upper.split() for x in ('-u', c)] + [x for c in lower.split() for x in ('-l', c)]


if __name__ == '__main__':
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    print(' '.join(leaflet_args(sys.argv[1])))
