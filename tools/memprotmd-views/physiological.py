#!/usr/bin/env python3
"""Choose the physiological membrane of a MemProtMD entry from its source organism and UniProt subcellular location.

Presets agreed for the "Physiological" CCD2MD system (upper | lower leaflet; Martini 3 lipidome names):

  gram_negative_inner      POPE:POPG:CARD 75:20:5            | same
  gram_negative_outer      KLA                               | POPE:POPG:CARD 90:5:5
  gram_positive_plasma     POPG:CARD:POPE 70:20:10           | same
  mammalian_plasma         POPC:SSM1:CHL1 40:25:35           | POPE:POPS:POPC:POP2:CHL1 35:15:10:5:35
  er_golgi                 POPC:POPE:POPI:POPS:CHL1 55:20:10:5:10 | same
  mitochondrial_inner      POPC:POPE:CARD:POPI 40:35:20:5    | same

Evidence: the UniProt entries of the membrane-spanning chains (the website's sim_chains_meta; accessions from the
website's entities and RCSB's polymer entities), their lineage and subcellular locations (rest.uniprot.org). A
chain's UniProt entries without a membrane location are set aside when another of its entries has one (fusion
partners such as T4 lysozyme). Anything not clearly covered stays pending, with the reason: archaea,
viruses, plants and algae, fungi, other bacterial phyla, unknown or conflicting locations.

Usage: physiological.py ENTRY_JSON [ENTRY_JSON ...] > assignments.json   (memprotmd/data/entries/<entry>.json)
"""
import json
import sys
import time
import urllib.request

# Leaflet compositions (upper = +z = extracellular / periplasmic-facing outer side after MemPrO -side; lower = the
# other side). A preset is used only when SOURCES has a verified source for it; the others leave entries pending.
PRESETS = {
    'gram_negative_inner': ('POPE:75 POPG:20 CARD:5', 'POPE:75 POPG:20 CARD:5'),
    'gram_negative_outer': ('KLA:1', 'POPE:75 POPG:20 CARD:5'),
    'gram_positive_plasma': ('POPG:70 CARD:20 POPE:10', 'POPG:70 CARD:20 POPE:10'),
    'mammalian_plasma': ('POPC:40 SSM1:25 CHL1:35', 'POPE:35 POPS:15 POPC:10 POP2:5 CHL1:35'),
    'er_golgi': ('POPC:55 POPE:20 POPI:10 POPS:5 CHL1:10', 'POPC:55 POPE:20 POPI:10 POPS:5 CHL1:10'),
    'mitochondrial_inner': ('POPC:40 POPE:35 CARD:20 POPI:5', 'POPC:40 POPE:35 CARD:20 POPI:5'),
}
# Verified sources (checked 2026-12-16). Unlisted presets are drafts without a checked source.
SOURCES = {
    'gram_negative_outer': 'Inner leaflet 75 PE : 20 PG : 5 CL as built by Wu et al., "E. coli outer membrane and '
                           'interactions with OmpLA", Biophys J 2014, 106:2493-2502 (doi:10.1016/j.bpj.2014.04.024); '
                           'outer leaflet LPS there (rough Ra), here Kdo2-lipid A (Re), the LPS in the Martini set.',
    'gram_negative_inner': 'E. coli membrane phospholipids PE 70-75%, PG 20-25%, CL 5-10% (review: Front Mol Biosci '
                           '2021, doi:10.3389/fmolb.2021.666203); 75:20:5 sits inside these ranges and matches the '
                           'Wu et al. 2014 leaflet above. Review ranges only: primary data not read.',
}
# phyla with an outer membrane (diderm, LPS) and with a single membrane and thick wall
GRAM_NEGATIVE = {'Pseudomonadota', 'Proteobacteria', 'Bacteroidota', 'Bacteroidetes', 'Campylobacterota',
                 'Spirochaetota', 'Chlamydiota', 'Verrucomicrobiota', 'Fusobacteriota', 'Acidobacteriota',
                 'Aquificota', 'Thermodesulfobacteriota', 'Planctomycetota', 'Chlorobiota'}
GRAM_POSITIVE = {'Bacillota', 'Firmicutes', 'Actinomycetota', 'Actinobacteria'}
URL = 'https://rest.uniprot.org/uniprotkb/{}?fields=organism_name,lineage,cc_subcellular_location&format=json'
CACHE = {}
RCSB = 'https://data.rcsb.org/rest/v1/core/'


def getjson(url):
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'memprotmd-views'})
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.load(r)
        except Exception:
            if attempt == 3:
                raise
            time.sleep(3 * (attempt + 1))


def rcsb_uniprot(code):
    """{author chain: set of UniProt accessions} from RCSB's polymer entities (all mapped accessions, fusion
    partners included), or None when RCSB cannot be reached."""
    out = {}
    try:
        ids = getjson(RCSB + 'entry/' + code)['rcsb_entry_container_identifiers'].get('polymer_entity_ids') or []
        for e in ids:
            c = getjson(f'{RCSB}polymer_entity/{code}/{e}')['rcsb_polymer_entity_container_identifiers']
            for ch in c.get('auth_asym_ids') or []:
                out.setdefault(ch, set()).update(c.get('uniprot_ids') or [])
    except Exception:
        return None
    return out


def uniprot(acc):
    if acc not in CACHE:
        for attempt in range(3):
            try:
                req = urllib.request.Request(URL.format(acc), headers={'User-Agent': 'memprotmd-views'})
                with urllib.request.urlopen(req, timeout=60) as r:
                    CACHE[acc] = json.load(r)
                break
            except Exception as e:  # network or 404 (obsolete accession)
                CACHE[acc] = {'error': str(e)[:120]}
                time.sleep(2 * (attempt + 1))
    return CACHE[acc]


def locations(u):
    out = []
    for c in u.get('comments', []):
        if c.get('commentType') == 'SUBCELLULAR LOCATION':
            for loc in c.get('subcellularLocations', []):
                v = loc.get('location', {}).get('value')
                if v:
                    out.append(v)
    return out


def classify(lineage, locs, beta):
    """(preset or None, reason). Locations are taken in UniProt's order (main location first): the first one a
    rule covers decides."""
    lin = set(lineage)
    l = [x.lower() for x in locs]
    rules = ['cell outer membrane', 'cell inner membrane', 'mitochondrion inner membrane', 'endoplasmic reticulum',
             'golgi', 'cell membrane']
    first = next((x for x in l if any(r in x for r in rules)), None)
    if first is not None:
        l = [first]
    has = lambda *k: any(any(s in x for s in k) for x in l)
    if 'Archaea' in lin:
        return None, 'archaea: no archaeal lipids in the Martini lipidome'
    if 'Viruses' in lin:
        return None, 'virus: host membrane not determined'
    if 'Bacteria' in lin:
        if lin & GRAM_NEGATIVE:
            if has('cell outer membrane') or (not l and beta):
                return 'gram_negative_outer', 'diderm bacterium, ' + ('cell outer membrane' if l else 'beta-barrel, no location')
            if has('cell inner membrane', 'cell membrane'):
                return 'gram_negative_inner', 'diderm bacterium, inner (cell) membrane'
            return None, 'diderm bacterium, location not a cell envelope membrane' if l else 'diderm bacterium, no location'
        if lin & GRAM_POSITIVE:
            if has('cell membrane'):
                return 'gram_positive_plasma', 'monoderm bacterium, cell membrane'
            return None, 'monoderm bacterium, location not the cell membrane' if l else 'monoderm bacterium, no location'
        return None, 'bacterial phylum not covered'
    if 'Eukaryota' in lin:
        if 'Metazoa' not in lin:
            return None, 'eukaryote outside animals (plants, algae, fungi): not covered'
        if has('mitochondrion inner membrane'):
            return 'mitochondrial_inner', 'animal, mitochondrion inner membrane'
        if has('endoplasmic reticulum', 'golgi'):
            return 'er_golgi', 'animal, ER or Golgi membrane'
        if has('cell membrane') and 'Mammalia' in lin:
            return 'mammalian_plasma', 'mammal, cell membrane'
        if has('cell membrane'):
            return None, 'animal but not mammal, cell membrane'
        return None, 'animal, location not covered' if l else 'animal, no location'
    return None, 'lineage not recognised'


def assign(entry_path):
    d = json.load(open(entry_path))
    ref = d.get('ref', {})
    entry = entry_path.rsplit('/', 1)[-1].replace('.json', '')
    spanning = {c['chainID']: c for c in ref.get('sim_chains_meta', []) if c.get('tm') == 'membrane spanning'}
    accs = {}
    for e in ref.get('entities', []):
        for ch in str(e.get('chains', '')).split(','):
            if ch in spanning:
                for r in e.get('refs', []):
                    if r.get('db') == 'UniProt':
                        accs.setdefault(r['accession'], set()).add(ch)
    # the website's entities can miss an accession of a fused chain (2RH1 lists only T4 lysozyme): add RCSB's
    rcsb = rcsb_uniprot(entry[-4:].upper())
    if rcsb is None:
        # without RCSB's accessions a fused chain can be judged by its fusion partner alone (2RH1): leave it
        return {'entry': entry, 'status': 'pending', 'preset': None, 'evidence': [],
                'reason': 'RCSB unavailable: chain accessions not checked'}
    for ch, found in rcsb.items():
        if ch in spanning:
            for acc in found:
                accs.setdefault(acc, set()).add(ch)
    out = {'entry': entry, 'status': 'pending', 'preset': None, 'evidence': []}
    if not accs:
        out['reason'] = 'no UniProt entry for a membrane-spanning chain'
        return out
    # a chain can carry a fusion partner (2RH1: T4 lysozyme in the beta2-adrenergic receptor): per chain, judge only
    # UniProt entries with a membrane location when any of the chain's entries has one
    membrane = {a for a in accs if 'error' not in uniprot(a) and any('membrane' in x.lower() for x in locations(uniprot(a)))}
    for a in list(accs):
        if a not in membrane and all(any(a2 in membrane for a2 in accs if c in accs[a2]) for c in accs[a]):
            out['evidence'].append({'uniprot': a, 'chains': sorted(accs[a]), 'ignored': 'no membrane location; '
                                    'another UniProt entry of the same chain has one (fusion partner)'})
            del accs[a]
    picks = set()
    for acc in sorted(accs):
        u = uniprot(acc)
        if 'error' in u:
            out['evidence'].append({'uniprot': acc, 'error': u['error']})
            picks.add(None)
            continue
        lineage = [t.get('scientificName') for t in u.get('lineages', []) or u.get('organism', {}).get('lineage', [])
                   if isinstance(t, dict)] or u.get('organism', {}).get('lineage', [])
        beta = any(spanning[c].get('tm_ss') == 'beta' for c in accs[acc])
        locs = locations(u)
        preset, why = classify(lineage, locs, beta)
        picks.add(preset)
        out['evidence'].append({'uniprot': acc, 'chains': sorted(accs[acc]),
                                'organism': u.get('organism', {}).get('scientificName'),
                                'lineage': [x for x in lineage if x in GRAM_NEGATIVE | GRAM_POSITIVE |
                                            {'Bacteria', 'Archaea', 'Eukaryota', 'Viruses', 'Metazoa', 'Mammalia'}],
                                'locations': locs, 'beta_barrel': beta, 'preset': preset, 'reason': why})
    if len(picks) == 1 and None not in picks:
        p = picks.pop()
        if p not in SOURCES:
            out.update(status='pending', preset=None, draft_preset=p,
                       reason=f'{p}: composition has no verified source yet')
            return out
        out.update(status='assigned', preset=p, upper=PRESETS[p][0], lower=PRESETS[p][1], source=SOURCES[p])
        out['reason'] = next(e['reason'] for e in out['evidence'] if 'reason' in e)
    else:
        judged = [e for e in out['evidence'] if 'reason' in e or 'error' in e]
        out['reason'] = 'chains disagree' if len(picks) > 1 else (judged[0].get('reason') or 'UniProt unavailable')
    return out


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    print(json.dumps([assign(p) for p in sys.argv[1:]], indent=1))
