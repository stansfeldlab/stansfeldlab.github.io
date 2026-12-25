#!/usr/bin/env python3
"""Add published baseline entries (CCD2MD, MemPrO and MemPrOD systems; MemProtMD simulation pending) to
.github/memprotmd/baseline.json, from which .github/memprotmd/update.py lists them on the site.

For each ID, checks that the entry is published in s3://memprotmd-data (its ccd2md/dppc dataset validated), then
builds its record in the shape of Oxford's refs from the RCSB PDB: title, first_published (initial release),
keywords, experimental_method, primary_authors, resolution, ligands, entities (chains, UniProt references,
description) and primary_citation. sim_chains_meta (the chains placed in the membrane, alpha or beta) comes from the
weekly membrane screen's chain_evidence.jsonl when given: the chains it calls 'integral candidate'; with their
membrane-spanning helices and strands (UniProt or DeepTMHMM spans), kept as 'chains', from which update.py gives the
entry a provisional membrane topology until its MemProtMD simulation has run.

Usage: baseline_ref.py BASELINE.json ID... [--evidence CHAIN_EVIDENCE.jsonl]
"""
import argparse
import datetime
import json
import os
import re
import time
import urllib.request

BUCKET = 'https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/'
GRAPHQL = 'https://data.rcsb.org/graphql'
QUERY = '''query($id: String!) { entry(entry_id: $id) {
  struct { title } struct_keywords { text pdbx_keywords }
  rcsb_accession_info { initial_release_date }
  exptl { method } audit_author { name }
  rcsb_entry_info { resolution_combined }
  rcsb_primary_citation { title journal_abbrev pdbx_database_id_DOI year }
  polymer_entities { rcsb_polymer_entity { pdbx_description }
    entity_poly { rcsb_entity_polymer_type }
    rcsb_polymer_entity_container_identifiers { auth_asym_ids
      reference_sequence_identifiers { database_name database_accession } } }
  nonpolymer_entities { nonpolymer_comp { chem_comp { id name } } } } }'''


def fetch(url, data=None):
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, data=data, headers={'Content-Type': 'application/json'} if data else {})
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read()
        except Exception:
            if attempt == 3:
                raise
            time.sleep(2 ** attempt)


def published(code):
    """The entry's metadata.json from the bucket, if its ccd2md/dppc dataset is validated; else None."""
    try:
        meta = json.loads(fetch(f'{BUCKET}pdb_0000{code}/metadata.json'))
    except Exception:
        return None
    return meta if meta['datasets'].get('ccd2md/dppc', {}).get('status') == 'validated' else None


def counted(e):
    """'alpha', 'beta' or None: a membrane-spanning span from UniProt or DeepTMHMM that the structure covers in full.
    Unlike the screen's membrane call (tools/memprotmd-weekly/candidates.py), the DSSP end-to-end test is not required:
    it asks for 20 A, which kinked helices (the S6 of a Kv channel) and every beta strand fall short of."""
    if e['kind'] == 'Intramembrane' or not e['observed'] or e['observed'] != e['length']:
        return None
    if e['kind'] == 'beta strand' or e.get('description', '').startswith('Beta'):
        return 'beta'
    return 'alpha' if e['kind'] in ('helix', 'Transmembrane') else None


def membrane_chains(evidence, code):
    """The chains the screen calls integral candidates (author chain IDs), as ([{chainID, tm, tm_ss}] for the ref's
    sim_chains_meta, [{chainID, type, tm_alpha, tm_beta}] for the provisional topology): the membrane-spanning
    helices and strands counted from UniProt or DeepTMHMM spans, not yet from a MemProtMD simulation."""
    meta, chains = [], []
    for line in open(evidence):
        r = json.loads(line)
        if r['pdb'].lower() != code:
            continue
        for cid, c in r['chains'].items():
            if c['call'] != 'integral candidate':
                continue
            kinds = [counted(e) for e in c['evidence']]
            a, b = kinds.count('alpha'), kinds.count('beta')
            chain = c.get('author') or cid
            meta.append({'tm': 'membrane spanning', 'tm_ss': 'beta' if b > a else 'alpha', 'chainID': chain})
            chains.append({'chainID': chain, 'type': 'membrane spanning', 'tm_alpha': a, 'tm_beta': b, 'source': 'screen'})
    return meta, chains


def ref_for(code, evidence=None):
    e = json.loads(fetch(GRAPHQL, json.dumps({'query': QUERY, 'variables': {'id': code.upper()}}).encode()))['data']['entry']
    if not e:
        raise ValueError(f'{code}: not found at the RCSB PDB')
    title = (e.get('struct') or {}).get('title') or code.upper()
    kw = (e.get('struct_keywords') or {}).get('text') or ''
    ref = {'title': title,
           'first_published': ((e.get('rcsb_accession_info') or {}).get('initial_release_date') or '')[:10],
           'keywords': [k.strip() for k in kw.split(',') if k.strip()],
           'experimental_method': ', '.join(x['method'] for x in e.get('exptl') or []),
           'primary_authors': [a['name'] for a in e.get('audit_author') or []]}
    res = (e.get('rcsb_entry_info') or {}).get('resolution_combined') or []
    if res:
        ref['resolution'] = res[0]
    ents = []
    for p in e.get('polymer_entities') or []:
        if (p.get('entity_poly') or {}).get('rcsb_entity_polymer_type') != 'Protein':
            continue
        ids = p.get('rcsb_polymer_entity_container_identifiers') or {}
        refs = [{'db': 'UniProt', 'accession': x['database_accession'], 'key': 'UniProt|' + x['database_accession']}
                for x in ids.get('reference_sequence_identifiers') or [] if x.get('database_name') == 'UniProt']
        ents.append({'chains': ','.join(ids.get('auth_asym_ids') or []), 'refs': refs, 'type': 'Protein',
                     'description': (p.get('rcsb_polymer_entity') or {}).get('pdbx_description') or ''})
    ref['entities'] = ents
    ligands = [{'ligand_id': n['nonpolymer_comp']['chem_comp']['id'], 'description': n['nonpolymer_comp']['chem_comp']['name']}
               for n in e.get('nonpolymer_entities') or [] if (n.get('nonpolymer_comp') or {}).get('chem_comp')]
    if ligands:
        ref['ligands'] = ligands
    c = e.get('rcsb_primary_citation') or {}
    if c.get('title'):
        ref['primary_citation'] = {k2: str(c[k1]) for k1, k2 in (('title', 'title'), ('journal_abbrev', 'journal'),
                                   ('pdbx_database_id_DOI', 'DOI'), ('year', 'year')) if c.get(k1)}
    chains = []
    if evidence:
        meta, chains = membrane_chains(evidence, code)
        if meta:
            ref['sim_chains_meta'] = meta
    return ref, chains


def not_listed(baseline):
    """{ID: reason} of the entries kept off the site by hand (not_listed.json, beside baseline.json): their files stay
    in the bucket. Remove an ID from it to list the entry again."""
    path = os.path.join(os.path.dirname(os.path.abspath(baseline)), 'not_listed.json')
    return json.load(open(path)) if os.path.exists(path) else {}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('baseline')
    ap.add_argument('ids', nargs='+')
    ap.add_argument('--evidence')
    a = ap.parse_args()
    data = json.load(open(a.baseline)) if os.path.exists(a.baseline) else {}
    left_out = not_listed(a.baseline)
    today = datetime.date.today().isoformat()
    added, refused = [], []
    for raw in a.ids:
        for code in re.split(r'[\s,]+', raw.lower()):
            if not code:
                continue
            if not re.fullmatch(r'[1-9][0-9a-z]{3}', code):
                refused.append((code, 'not a PDB ID'))
                continue
            if code in left_out:
                print(f'left out {code}: {left_out[code]}')
                continue
            meta = published(code)
            if not meta:
                refused.append((code, 'ccd2md/dppc is not published (validated) in the bucket'))
                continue
            ref, chains = ref_for(code, a.evidence)
            old = data.get(code, {})
            data[code] = {'ref': ref, 'chains': chains or old.get('chains') or [], 'added': old.get('added') or today,
                          'datasets': {k: v['status'] for k, v in meta['datasets'].items()}}
            if not chains and old.get('ref', {}).get('sim_chains_meta'):   # keep the screen's chains from an earlier run
                ref['sim_chains_meta'] = old['ref']['sim_chains_meta']
            added.append(code)
    with open(a.baseline, 'w') as f:
        json.dump(dict(sorted(data.items())), f, indent=1, ensure_ascii=False)
        f.write('\n')
    print(f'added or refreshed: {" ".join(added) or "none"}')
    for code, why in refused:
        print(f'refused {code}: {why}')
    if refused:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
