"""MemProtMD update, run four times a day: rebuild the site's data from the MemProtMD database at Oxford.

Reads the Oxford API (refs and simulations) and a few shared files, then rewrites, inside
memprotmd/:

  data/index.json, data/entries/<pdb>.json, data/groups/<db>.json, data/status.json
  thumbs/pdb/<pdb>.jpg and thumbs/<db>/<acc>.jpg   (only new or changed ones are downloaded)
  pdb/<pdb>/index.html, sitemap.xml, data/entries.tsv, data/release.json   (via pages_build)

Entries are published under the PDB's extended ID (pdb_00001a0s), whatever the Oxford database calls them:
the script works with Oxford's own accessions throughout (so that RCSB, TCDB, mpstruc and MDDB, which list
four-character codes, still match) and converts only where it reads and writes the site's files. Files on
Oxford's storage keep Oxford's names; index.json "shortFiles" lists the entries whose folder there still uses
the four-character code. The first run after the switch renames the site's existing files (migrate_ids).

Entries whose simulation has not changed keep their chain profile; only new or updated
simulations have their profile CSV and thumbnail fetched again. Nothing is written unless an
entry, a group or the pipeline status has actually changed, so most runs publish nothing.

Changes go live as soon as they are found. Releases are weekly: on the first run of each Monday,
if anything changed since the last release, the data is labelled with that Monday's date
(index.json "built", release.json "release") and the workflow attaches a snapshot to a GitHub
release. Between releases, "updated" records the date of the latest change.
The run also stops without writing anything if the database looks incomplete (far fewer entries
than the site already has).

Usage: python3 update.py <site_dir> [--dry-run]
"""
import collections
import csv
import datetime
import io
import html
import json
import math
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import groups as groupsrc  # noqa: E402

ORIGIN = os.environ.get('MEMPROTMD_ORIGIN', 'https://memprotmd.bioch.ox.ac.uk')
API = ORIGIN + '/api/search/advanced'
DATA = ORIGIN + '/data/memprotmd/'
DBS = ('mpm', 'TCDB', 'mpstruc', 'Pfam')
MIN_FRACTION = 0.98   # refuse to publish if the database has fewer than 98% of the entries already on the site
REF_FIELDS = ('title', 'subtitle', 'first_published', 'mean_thickness', 'keywords', 'experimental_method', 'primary_authors',
              'resolution', 'sim_chains_meta', 'ligands', 'entities', 'primary_citation')
SIM_FIELDS = ('thinning', 'sim_complete_time', 'leaflet_summary', 'sim_validate', 'chains', 'composition', 'n_chains')
GROUP_DETAIL = ('description', 'description_copyright', 'keywords_string', 'auto_keywords', 'href', 'copyright', 'subtitle')
# MemProtMD's own text for its curated groups, in place of the passages from Wikipedia stored in the Oxford database
# (several of which credited the wrong article). Written for this site; edit freely.
GROUP_TEXT = {
    'membrane_proteins': 'Every structure in MemProtMD: proteins from the Protein Data Bank that cross or sit in a lipid membrane, '
                         'each placed in a DPPC bilayer: one that assembled around it in a simulation or, for newer entries, '
                         'one built around it.',
    'alpha_helical': 'Membrane proteins whose membrane-spanning parts are α-helices. They are most membrane proteins: in the plasma '
                     'membranes of all cells, in organelle membranes and in the inner membranes of bacteria, and they include '
                     'receptors, channels, transporters and enzymes.',
    'beta_barrel': 'Membrane proteins built from β-strands that close into a barrel, with the barrel’s outer face against the lipids. '
                   'They are found in the outer membranes of Gram-negative bacteria, mitochondria and chloroplasts, where they act as '
                   'pores, transporters, enzymes and assembly machines.',
    'outer_membrane_proteins': 'Proteins of the outer membranes of Gram-negative bacteria, mitochondria and chloroplasts, most of them '
                               'β-barrels. The bacterial outer membrane carries lipopolysaccharide in its outer leaflet, which these '
                               'DPPC simulations do not include.',
    'inner_membrane_proteins': 'Proteins of the inner (cytoplasmic) membrane of bacteria and of the inner membrane of mitochondria, '
                               'almost all of them α-helical.',
    'abc_transporter': 'ATP-binding cassette (ABC) transporters move substrates across membranes, powered by ATP binding and '
                       'hydrolysis at two nucleotide-binding domains. Importers and exporters are found in all kingdoms of life, from '
                       'bacterial nutrient uptake systems to human multidrug exporters such as P-glycoprotein.',
    'aquaporins': 'Aquaporins are tetrameric channels that let water, and in the aquaglyceroporins glycerol and other small solutes, '
                  'cross the membrane rapidly while keeping out protons. Each subunit has its own pore, formed by six transmembrane '
                  'helices and two half helices carrying the NPA motifs.',
    'gpcrs': 'G protein-coupled receptors are seven-transmembrane-helix receptors that detect hormones, neurotransmitters, light, '
             'odours and drugs, and signal into the cell through heterotrimeric G proteins and arrestins. They are the largest family '
             'of membrane receptors and the targets of about a third of approved drugs.',
    'ion_channels': 'Ion channels are pore-forming membrane proteins that let ions cross the membrane down their electrochemical '
                    'gradient, often selectively. Gated by voltage, ligands, mechanical force or temperature, they underlie the '
                    'excitability of nerve and muscle and many other cellular signals.',
    'ligand_gated_ion_channels': 'Ligand-gated ion channels open when a chemical messenger, such as a neurotransmitter, binds. They '
                                 'include the pentameric Cys-loop receptors (nicotinic acetylcholine, GABA-A, glycine and 5-HT3 '
                                 'receptors) and the tetrameric ionotropic glutamate receptors, and carry fast synaptic transmission.',
}


def fix_group(members, n, fix, known):
    """A MemProtMD group's members and size with the corrections of group_fixes.json (PDB codes) made."""
    if not fix:
        return members, n
    drop, add = set(fix.get('remove', [])), set(fix.get('add', []))
    kept = {m for m in members if m[-4:] not in drop} | {k for k in known if k[-4:] in add}
    return sorted(kept), n + len(kept) - len(members)


def clean_text(t):
    """A description as plain text: mpstruc's come as HTML ('2.50&nbsp;&Aring;: 3GI9 <br />...')."""
    t = re.sub(r'<br\s*/?>', '; ', str(t), flags=re.I)
    t = html.unescape(re.sub(r'<[^>]+>', '', t)).replace('\xa0', ' ')
    return re.sub(r'\s*;\s*(;\s*)*', '; ', re.sub(r'[ \t]+', ' ', t)).strip(' ;')
RCSB_GQL = 'https://data.rcsb.org/graphql'
ORG_QUERY = ('query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id polymer_entities{'
             'rcsb_polymer_entity_container_identifiers{auth_asym_ids} '
             'rcsb_entity_source_organism{scientific_name ncbi_taxonomy_id taxonomy_lineage{name}} '
             'uniprots{rcsb_id rcsb_uniprot_protein{name{value}}} '
             'rcsb_polymer_entity_annotation{annotation_id type name}}}}')
RES_QUERY = 'query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id rcsb_entry_info{resolution_combined}}}'
DOMAINS = ('Bacteria', 'Archaea', 'Eukaryota', 'Viruses')
IN_MEMBRANE = ('membrane spanning', 'membrane embedded', 'single leaflet')
UA = {'User-Agent': 'memprotmd-site-update (+https://stansfeldlab.github.io/memprotmd/)'}
TCDB_PUBLIC = 'https://www.tcdb.org/cgi-bin/projectv/public/'
MDDB_API = 'https://mdposit.mddbr.eu/api/rest/v1/projects'
MDDB_NODES = ['https://oxford.mddbr.eu/api/rest/v1/projects']   # MDDB's Oxford node, where MemProtMD's own simulations are
TCDB_FASTA = 'https://www.tcdb.org/public/tcdb'
MPSTRUC_XML = 'https://blanco.biomol.uci.edu/mpstruc/listAll/mpstrucTblXml'
TCDB_MIN = {'acc': 5000, 'pdb': 200, 'fam': 500}   # fewer rows than this means TCDB sent something else (an error page)
# TCDB's families list has no subclass names; these are the subclasses Oxford's mapping does not already name
TC_SUBCLASS = {'1.D': 'Non-ribosomally Synthesized Channels', '1.E': 'Holins', '1.I': 'Membrane-bounded Channels',
               '2.B': 'Nonribosomally synthesized porters', '3.C': 'Methyltransfer-driven transporters',
               '4.B': 'Nicotinamide ribonucleoside uptake transporters', '4.C': 'Acyl CoA ligase-coupled transporters',
               '4.E': 'Vacuolar Polyphosphate Polymerases'}
TC_ID = re.compile(r'^[1-9]\.[A-Z]\.\d+\.\d+\.\d+$')


def get(url, data=None, tries=4):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=dict(UA, **({'Content-Type': 'application/json'} if data else {})))
            with urllib.request.urlopen(req, timeout=120) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            err = e
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            err = e
        time.sleep(5 * (i + 1))
    raise RuntimeError('could not fetch %s: %s' % (url, err))


def api(collection, query, fields):
    body = json.dumps({'collectionName': collection, 'query': query, 'projection': {f: 1 for f in fields}, 'options': {}}).encode()
    out = json.loads(get(API, body))
    if not isinstance(out, list):
        raise RuntimeError('unexpected API answer for %s: %s' % (collection, str(out)[:200]))
    return out


def r3(v):
    # round half up, as the original export did (JavaScript Math.round), so unchanged values stay identical
    if isinstance(v, float):
        return math.floor(v * 1000 + 0.5) / 1000
    if isinstance(v, dict):
        return {k: r3(x) for k, x in v.items()}
    if isinstance(v, list):
        return [r3(x) for x in v]
    return v


def enc(p):
    return re.sub(r'[^A-Za-z0-9]', lambda m: '-%02x' % ord(m.group(0)), p)


def num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return 0.0


def profile(text):
    """Residue density along the bilayer normal per chain, from relative_z_histogram.csv."""
    def ok(r):
        try:
            float(r['min_val']); float(r['max_val']); return True
        except (TypeError, ValueError, KeyError):
            return False
    rows = [r for r in csv.DictReader(io.StringIO(text)) if ok(r)]
    if not rows:
        return None
    lo = min(float(r['min_val']) for r in rows)
    w = float(rows[0]['max_val']) - float(rows[0]['min_val'])
    if w <= 0:
        return None
    ch = collections.defaultdict(dict)
    for r in rows:
        ch[r['chainID'] or '_all'][int(round((float(r['min_val']) - lo) / w))] = tuple(num(r.get(k)) for k in ('z', 'alpha', 'beta'))
    nb = max(max(v) for v in ch.values()) + 1
    out = {}
    for c, bins in ch.items():
        if c != '_all':
            arr = [bins.get(i, (0, 0, 0)) for i in range(nb)]
            out[c] = [[round(x[k], 4) for x in arr] for k in range(3)]
    return {'lo': round(lo, 2), 'w': round(w, 3), 'c': out} if out else None


def membrane_chains(ref):
    return {c.get('chainID') for c in (ref or {}).get('sim_chains_meta') or [] if c.get('tm') in IN_MEMBRANE}


def rcsb_lookup(refs, pids, fetch=get):
    """Source organisms and UniProt protein names for each entry, from the RCSB PDB.

    Returns {pdb: {"o": [[scientific name, NCBI taxonomy id, domain], ...], "u": {accession: name},
    "um": [UniProt accessions of the membrane chains], "pf": {Pfam id: name, for the membrane chains}}}.
    Organisms come only from polymer entities that contain a chain placed in the membrane (so an
    antibody or nanobody bound to a human protein does not add its species); if none qualify, all
    polymer entities are used.
    """
    out = {}
    for i in range(0, len(pids), 100):
        batch = {short_id(p): p for p in pids[i:i + 100]}   # Oxford lists some entries under their extended ID
        try:
            r = json.loads(fetch(RCSB_GQL, json.dumps({'query': ORG_QUERY, 'variables': {'ids': [c.upper() for c in batch]}}).encode()))
        except (RuntimeError, ValueError) as e:
            print('RCSB lookup failed for a batch, will retry next run:', e)
            continue
        for e in (r.get('data') or {}).get('entries') or []:
            if not e or not e.get('rcsb_id'):
                continue
            pid = batch.get(short_id(e['rcsb_id']), e['rcsb_id'].lower())
            tm = membrane_chains(refs.get(pid))
            ents = e.get('polymer_entities') or []
            chosen = [x for x in ents if tm & set((x.get('rcsb_polymer_entity_container_identifiers') or {}).get('auth_asym_ids') or [])] or ents
            seen, uni, um, pf = {}, {}, [], {}
            for x in chosen:
                for o in x.get('rcsb_entity_source_organism') or []:
                    name = (o.get('scientific_name') or '').strip()
                    if not name or name in seen:
                        continue
                    lineage = {l.get('name') for l in o.get('taxonomy_lineage') or []}
                    seen[name] = [name, o.get('ncbi_taxonomy_id') or 0, next((d for d in DOMAINS if d in lineage), '')]
            for x in ents:
                for u in x.get('uniprots') or []:
                    nm = ((u.get('rcsb_uniprot_protein') or {}).get('name') or {}).get('value')
                    if u.get('rcsb_id') and nm:
                        uni[u['rcsb_id']] = nm
                    if u.get('rcsb_id') and x in chosen and u['rcsb_id'] not in um:
                        um.append(u['rcsb_id'])
            for x in chosen:
                for an in x.get('rcsb_polymer_entity_annotation') or []:
                    if an.get('type') == 'Pfam' and an.get('annotation_id'):
                        pf[an['annotation_id']] = an.get('name') or an['annotation_id']
            out[pid] = {'o': list(seen.values()), 'u': uni, 'um': um, 'pf': pf}
        for pid in batch.values():
            out.setdefault(pid, {'o': [], 'u': {}, 'um': [], 'pf': {}})   # obsolete or unreleased in the PDB
    return out


def short_id(pid):
    """The four-character code of an extended ID that has one (pdb_000010ac -> 10ac), which the RCSB PDB looks entries up
    by; an ID too long for one stays as it is."""
    pid = str(pid).lower()
    code = pdb_alias(pid) if pid.startswith('pdb_') else pid
    return code if len(code) == 4 else pid


def resolution_lookup(pids, fetch=get):
    """{pdb: resolution in angstroms} from the RCSB PDB, 0 for entries it has none for (NMR, withdrawn). Entries of a
    batch that fails are left out, so the next run asks for them again."""
    out = {}
    for i in range(0, len(pids), 200):
        batch = {short_id(p): p for p in pids[i:i + 200]}
        try:
            r = json.loads(fetch(RCSB_GQL, json.dumps({'query': RES_QUERY, 'variables': {'ids': [c.upper() for c in batch]}}).encode()))
            entries = r['data']['entries']
        except (RuntimeError, ValueError, TypeError, KeyError) as e:
            print('RCSB resolutions failed for a batch, will retry next run:', e)
            continue
        found = {}
        for e in entries or []:
            v = ((e or {}).get('rcsb_entry_info') or {}).get('resolution_combined') or []
            p = batch.get(short_id((e or {}).get('rcsb_id') or ''))
            if p and v and isinstance(v[0], (int, float)) and v[0] > 0:
                found[p] = v[0]
        if found:   # an answer without a single resolution is taken as a fault, unless there is little to ask for
            out.update({p: found.get(p, 0) for p in batch.values()})
        elif len(batch) < 200 and entries:
            out.update({p: 0 for p in batch.values()})
    return out


def norm_name(name):
    """Some records give species in capitals: "HOMO SAPIENS" -> "Homo sapiens"."""
    if name.isupper():
        w = name.split()
        return ' '.join([w[0].capitalize()] + [x.lower() for x in w[1:]])
    return name


def species(name, domain):
    """Group strains with their species: "Escherichia coli K-12" -> "Escherichia coli" (not for viruses)."""
    w = name.replace('(', ' ').split()
    return ' '.join(w[:2]) if domain in ('Bacteria', 'Archaea', 'Eukaryota') and len(w) >= 2 and w[0][:1].isupper() and w[1][:1].islower() else name


def topology(sim, ref):
    """Classify an entry by its membrane chains: ("alpha", most TM helices in one chain), ("beta", strands
    in the barrel; 0 if not all were found), ("unclassified", 0) when the chain analysis is missing or did
    not count helices and strands, or ("other", 0) when no chain was placed across the membrane.
    A barrel built from several chains (TolC, α-haemolysin) is counted by its strands in total."""
    ch = sim.get('chains') or []
    if not ch:
        return 'unclassified', 0
    a = max(c.get('tm_alpha') or 0 for c in ch)
    b = max(c.get('tm_beta') or 0 for c in ch)
    tb = sum((c.get('tm_beta') or 0) * (c.get('count') or 1) for c in ch)
    beta_meta = any(m.get('tm_ss') == 'beta' and m.get('tm') in IN_MEMBRANE for m in ref.get('sim_chains_meta') or [])
    if b >= 8:
        return 'beta', b
    if beta_meta:
        return 'beta', tb if tb >= 8 else 0
    if a >= 1:
        return 'alpha', a
    if any(c.get('type') in IN_MEMBRANE for c in ch):
        return 'unclassified', 0   # spans the membrane, but no helices or strands were counted
    return 'other', 0


def method_group(m):
    m = ' '.join(m) if isinstance(m, list) else str(m or '')
    return 'xray' if 'X-RAY' in m else 'em' if 'ELECTRON MICROSCOPY' in m else 'nmr' if 'NMR' in m else 'other'


def growth_stats(ref_by, rcsb, cols):
    """Distinct proteins (UniProt accessions of the membrane chains) and Pfam families per year: each is
    counted in the year its first structure was released, under that structure's experimental method."""
    first = {}
    def see(measure, acc, pid):
        d = str(ref_by[pid].get('first_published') or '')
        if d[:4].isdigit() and ((measure, acc) not in first or (d, pid) < first[(measure, acc)]):
            first[(measure, acc)] = (d, pid)
    for pid, ref in ref_by.items():
        tm = membrane_chains(ref)
        ents = ref.get('entities') or []
        mine = [en for en in ents if tm & set(str(en.get('chains') or '').split(','))] or ents
        accs = [x['accession'] for en in mine for x in en.get('refs') or [] if x.get('db') == 'UniProt' and x.get('accession')]
        for a in set(accs + ((rcsb.get(pid) or {}).get('um') or [])):
            see('uniprot', a, pid)
    for c in cols.get('Pfam') or []:
        for pid in (c[5] or '').split():
            if pid in ref_by:
                see('pfam', c[0], pid)
    years = [int(str(r.get('first_published'))[:4]) for r in ref_by.values() if str(r.get('first_published') or '')[:4].isdigit()]
    y0, y1 = min(years), max(years)
    out = {'years': [y0, y1]}
    for m in ('uniprot', 'pfam'):
        per = {g: [0] * (y1 - y0 + 1) for g in ('all', 'xray', 'em', 'nmr', 'other')}
        for (mm, acc), (d, pid) in first.items():
            if mm == m:
                i = int(d[:4]) - y0
                per['all'][i] += 1
                per[method_group(ref_by[pid].get('experimental_method'))][i] += 1
        out[m] = {'total': sum(per['all']), 'per': per}
    return out


def tcdb_tables(path, ref_by, rcsb):
    """TCDB's own lists: UniProt accession -> TC numbers (acc2tcid), PDB code -> TC numbers (pdb) and
    TC family names (families). Downloaded every run and cut down to what MemProtMD entries use; if
    TCDB cannot be reached, the copy saved in tcdb.json at the last successful download is used."""
    saved = load(path, {})
    accs = set()
    for p in ref_by:
        r = rcsb.get(p) or {}
        accs.update(r.get('u') or {})
        accs.update(r.get('um') or [])
    out = {}
    for key, name in (('acc', 'acc2tcid.py'), ('pdb', 'pdb.py'), ('fam', 'families.py')):
        try:
            raw = get(TCDB_PUBLIC + name, tries=2) or b''
        except RuntimeError as e:
            print('TCDB: %s could not be downloaded (%s)' % (name, e))
            raw = b''
        rows = collections.defaultdict(set)
        for line in raw.decode('utf-8', 'replace').splitlines():
            f = [x.strip() for x in line.split('\t')]
            if len(f) < 2 or not f[0] or not f[1]:
                continue
            if key == 'fam':
                if re.match(r'^[1-9](\.[A-Z](\.\d+){0,3})?$', f[0]):
                    rows[f[0]].add(f[1])
            elif TC_ID.match(f[1]):
                rows[f[0].upper() if key == 'acc' else f[0].lower()].add(f[1])
        if len(rows) < TCDB_MIN[key]:   # missing or not the expected list: keep the saved copy
            print('TCDB: %s gave %d rows, using the saved copy' % (name, len(rows)))
            out[key] = saved.get(key) or {}
            continue
        keep = accs if key == 'acc' else set(ref_by) if key == 'pdb' else None
        out[key] = {k: (sorted(v)[0] if key == 'fam' else sorted(v)) for k, v in sorted(rows.items()) if keep is None or k in keep}
    return out


def tcdb_fill(cols, details, no_g, ref_by, rcsb, tc):
    """Place entries that have no TCDB family from Oxford (its mapping stops in 2020) using TCDB's own
    lists: the entry's PDB code, or the UniProt accession of any of its chains. Groups new to MemProtMD
    are created down from the TC class, named as Oxford named them (subfamilies and systems take
    their family's name). Returns the number of entries placed."""
    rows = {c[0]: c for c in cols.get('TCDB') or []}
    if 'TCDB' not in rows:
        return 0
    placed = set()
    for acc, c in rows.items():
        if acc != 'TCDB':
            placed.update(c[5].split())
    fam = tc.get('fam') or {}
    add, n = collections.defaultdict(set), 0
    for pid in sorted(ref_by):
        if pid in placed:
            continue
        r = rcsb.get(pid) or {}
        found = set((tc.get('pdb') or {}).get(pid) or [])
        for a in set(r.get('u') or {}) | set(r.get('um') or []):
            found.update((tc.get('acc') or {}).get(a) or [])
        if not found:
            continue
        n += 1
        add['TCDB'].add(pid)
        for t in found:
            parts = t.split('.')
            for k in range(1, 6):
                add['.'.join(parts[:k])].add(pid)
    for t in sorted(add, key=lambda x: (x.count('.'), x)):
        if t in rows:
            continue
        parts = t.split('.')
        family = '.'.join(parts[:3])
        title = fam.get(t) or TC_SUBCLASS.get(t) or (len(parts) > 3 and (fam.get(family) or (rows.get(family) or [0, 0])[1])) or 'TC ' + t
        rows[t] = [t, title, 0, 'TCDB|' + ('.'.join(parts[:-1]) if len(parts) > 1 else 'TCDB'), 0, '']
        cols['TCDB'].append(rows[t])
        no_g.append('TCDB|' + t)
        page = 'https://www.tcdb.org/search/result.php?tc=' + t
        details.setdefault('TCDB', {})['TCDB|' + t] = {'href': page, 'copyright': {'owner': 'Saier Lab', 'origin': page, 'terms': 'https://www.tcdb.org/aboutus.php'}}
    for t, pids in add.items():
        c = rows[t]
        m = sorted(set(c[5].split()) | pids)
        c[5], c[2] = ' '.join(m), len(m)
    return n


def protein_name(desc):
    """A TCDB FASTA description as [protein name, species]: 'Chain A, ' prefixes, alternative names in
    brackets and UniProt's [Cleaved into: ...] notes are dropped."""
    d = urllib.parse.unquote(desc).strip()
    d = re.sub(r'^Chain [^,]+,\s*', '', d)
    d = re.sub(r'^[1-9]\.[A-Z]\.\d+\.\d+\.\d+\s+', '', d)   # some descriptions repeat a TC number first
    species = ''
    if ' - ' in d:
        d, species = d.rsplit(' - ', 1)
        species = re.sub(r'\s*\([^()]*\)\s*$', '', species.strip().rstrip('.')).strip()
    m = re.search(r'\s+OS=(.+?)(?:\s+(?:OX|GN|PE|SV)=|$)', d)   # UniProt FASTA style: name OS=species GN=gene ...
    if m:
        species = species or m.group(1).strip()
        d = d[:m.start()]
    d = re.sub(r'\s*\[(Cleaved into|Includes|Contains)[^\]]*\]', '', d).strip().rstrip('.')
    while d.count('(') > d.count(')') and '(' in d:   # a description cut off inside brackets
        d = d[:d.rfind('(')].rstrip()
    name = d.strip()
    while True:   # drop trailing bracketed alternative names, allowing one level of brackets inside
        cut = re.sub(r'\s*\((?:[^()]|\([^()]*\))*\)\s*$', '', name).strip()
        if cut == name or not cut:
            break
        name = cut
    name = re.sub(r'\s+precursor$', '', name, flags=re.I)
    if name.isupper() and len(name) > 4:   # old SwissProt names in capitals: sentence case, keeping common abbreviations
        name = name.lower()
        name = name[:1].upper() + name[1:]
        name = re.sub(r'\b(atpase|atp|adp|gtp|abc|gaba|nadh|nadph|cftr|hiv|dna|rna|ii|iii|iv|vi)\b',
                      lambda x: 'ATPase' if x.group(1).lower() == 'atpase' else x.group(1).upper(), name, flags=re.I)
    return [name[:150], species[:80]]


def tcdb_names(saved, want, refresh):
    """Protein names for TCDB systems, from TCDB's FASTA file: {TC id: [[accession, name, species], ...]}
    for the systems in want. Downloaded on the daily run; otherwise, or if TCDB cannot be reached, the
    saved names are used."""
    if saved and not refresh:
        return saved
    try:
        raw = get(TCDB_FASTA, tries=2) or b''
    except RuntimeError as e:
        print('TCDB: the FASTA file could not be downloaded (%s)' % e)
        return saved
    out = collections.defaultdict(list)
    for line in raw.decode('utf-8', 'replace').splitlines():
        m = re.match(r'^>gnl\|TC-DB\|([^|]+)\|(\S+)\s+(.*)$', line)
        if m and m.group(2) in want and len(out[m.group(2)]) < 12:
            out[m.group(2)].append([m.group(1)] + protein_name(m.group(3)))
    if len(out) < 0.5 * len(want):
        print('TCDB: the FASTA file named only %d of %d systems, using the saved names' % (len(out), len(want)))
        return saved
    return dict(sorted(out.items()))


def tcdb_titles(cols, names, rcsb):
    """Give TCDB systems their protein's name (and species as subtitle), and subfamilies the name of
    their largest system, instead of the family name both carry from Oxford. The protein chosen for
    a system is one of its member entries' own proteins where TCDB lists one."""
    rows = cols.get('TCDB') or []
    systems = [c for c in rows if c[0].count('.') == 4]
    for c in systems:
        cand = names.get(c[0]) or []
        if not cand:
            continue
        mem = c[5].split()
        accs = set()
        for p in mem:
            accs.update((rcsb.get(p) or {}).get('u') or {})
        pick = next((x for x in cand if x[0] in accs or x[0].split('_')[0].lower() in mem), cand[0])
        c[1], c[4] = pick[1], pick[2] or 0
    for c in rows:
        if c[0].count('.') == 3:
            kids = [k for k in systems if k[3] == 'TCDB|' + c[0]]
            named = sorted((k for k in kids if names.get(k[0])), key=lambda k: (-k[2], k[0]))
            if named:
                c[1] = named[0][1] if len(kids) == 1 else shared_name([k[1] for k in named]) if len(named) > 1 and shared_name([k[1] for k in named]) else named[0][1] + ' and related proteins'


def shared_name(names):
    """The words that all the names start with, without trailing words such as 'subfamily' or 'member'
    that only make sense with what followed; empty if fewer than two words are shared."""
    pre = []
    for ws in zip(*(n.split() for n in names)):
        if any(w.lower() != ws[0].lower() for w in ws):
            break
        pre.append(ws[0])
    loose = {'subfamily', 'member', 'subunit', 'type', 'family', 'isoform', 'of', 'and', 'the', 'chain', 'class', 'group', 'like', 'homolog', 'putative', 'protein,'}
    while pre and (pre[-1].lower() in loose or len(pre[-1].strip(',;:')) <= 1 or pre[-1].strip(',;:').isdigit() or pre[-1].endswith((',', ';', ':'))):
        pre.pop()
    return ' '.join(pre) if len(pre) >= 2 else ''


def slug(name):
    return re.sub(r'[^a-z0-9]+', '-', name.lower()).strip('-')


def mpstruc_tables(path, ref_by, refresh):
    """mpstruc's own list (its XML download), cut down to MemProtMD entries: {"nodes": {key: [title,
    parent key]}, "pdb": {pdb: key of the protein it is listed under}}. Keys follow Oxford's: a slug of
    the group or subgroup name, protein-<pdb> for a protein and protein-<pdb>-<pdb> for a member
    protein. Downloaded on the daily run; otherwise, or if mpstruc cannot be reached, the copy saved
    in mpstruc.json is used."""
    import xml.etree.ElementTree as ET
    saved = load(path, {})
    if saved.get('pdb') and not refresh:
        return saved
    try:
        root = ET.fromstring(get(MPSTRUC_XML, tries=2) or b'')
    except (RuntimeError, ET.ParseError) as e:
        print('mpstruc: the list could not be read (%s), using the saved copy' % e)
        return saved
    nodes, where = {}, {}

    def text(e, tag):
        return re.sub(r'\s+', ' ', e.findtext(tag) or '').strip()

    def related(e):
        return [c.text.strip().lower() for c in e.findall('relatedPdbEntries/pdbCode') if c.text and c.text.strip()]
    for g in root.iter('group'):
        gk = slug(text(g, 'name'))
        nodes[gk] = [text(g, 'name'), 'mpstruc']
        holders = [(gk, g)]
        for sg in g.findall('subgroups/subgroup'):
            sk = slug(text(sg, 'name'))
            nodes[sk] = [text(sg, 'name'), gk]
            holders.append((sk, sg))
        for hk, h in holders:
            for pr in h.findall('proteins/protein'):
                pc = text(pr, 'pdbCode').lower()
                if not pc:
                    continue
                pk = 'protein-' + pc
                nodes[pk] = [text(pr, 'name') or pc.upper(), hk]
                for c in [pc] + related(pr):
                    where.setdefault(c, pk)
                for mp in pr.findall('memberProteins/memberProtein'):
                    mc = text(mp, 'pdbCode').lower()
                    if not mc:
                        continue
                    mk = pk + '-' + mc
                    nodes[mk] = [text(mp, 'name') or mc.upper(), pk]
                    for c in [mc] + related(mp):
                        where[c] = mk
    if len(where) < 3000:
        print('mpstruc: the list has only %d PDB codes, using the saved copy' % len(where))
        return saved
    pdb = {p: k for p, k in sorted(where.items()) if p in ref_by}
    keep = set()
    for k in pdb.values():
        while k in nodes and k not in keep:
            keep.add(k)
            k = nodes[k][1]
    print('mpstruc: %d PDB codes listed (newest protein %s), %d of them MemProtMD entries' % (len(where), root.get('lastNewProteinDate'), len(pdb)))
    return {'nodes': {k: nodes[k] for k in sorted(keep)}, 'pdb': pdb}


# Oxford's mpstruc tree is fixed (its mapping stopped in 2020); since then mpstruc has renamed four of its
# subgroups and split G protein-coupled receptors by class. Renamed subgroups keep Oxford's key, so old
# links still work, and the GPCR classes sit under Oxford's GPCR subgroup.
MPSTRUC_RENAMED = {'bacterial-algal-viral-and-unusual-rhodopsins': 'bacterial-algal-and-viral-rhodopsins',
                   'sec-translocase-and-insertase-proteins': 'sec-and-translocase-proteins',
                   'mitochondrial-outer-membrane-beta-barrel-proteins': 'beta-barrel-membrane-proteins-mitochondrial-outer-membrane',
                   'phospholipid-transferases': 'phosphoethanolamine-pea-transferases'}
MPSTRUC_GPCR = 'g-protein-coupled-receptors-gpcrs'


def mpstruc_build(cols, details, ref_by, ms):
    """mpstruc groups from mpstruc's current list (ms, from mpstruc_tables), so recent entries are
    placed and older ones follow mpstruc's current classification; entries mpstruc no longer lists
    keep Oxford's placement. Keys stay Oxford's wherever the group still exists. Returns the number of
    entries placed that Oxford had not placed."""
    old = {c[0]: c for c in cols.get('mpstruc') or []}
    if 'mpstruc' not in old or not ms.get('pdb'):
        return 0
    nodes = {}
    for k, (title, parent) in (ms.get('nodes') or {}).items():
        nodes[MPSTRUC_RENAMED.get(k, k)] = [title, MPSTRUC_RENAMED.get(parent, parent)]
    if MPSTRUC_GPCR in old:
        for k, v in nodes.items():
            if k != MPSTRUC_GPCR and v[1] == 'transmembrane-proteins-alpha-helical' and re.match(r'g[ -]protein[ -]coupled receptors', v[0], re.I):
                v[1] = MPSTRUC_GPCR
        nodes.setdefault(MPSTRUC_GPCR, [old[MPSTRUC_GPCR][1], 'transmembrane-proteins-alpha-helical'])

    def parent(k):
        if k in nodes:
            return nodes[k][1]
        return old[k][3][len('mpstruc|'):] if k in old and old[k][3] else None
    oxford = collections.defaultdict(set)
    for k, c in old.items():
        if k != 'mpstruc':
            for pid in c[5].split():
                oxford[pid].add(k)
    members, n = collections.defaultdict(set), 0
    for pid in sorted(ref_by):
        if pid in (ms.get('pdb') or {}):
            leaves = [ms['pdb'][pid]]
            leaves = [MPSTRUC_RENAMED.get(k, k) for k in leaves]
            n += pid not in oxford
        else:
            leaves = sorted(oxford.get(pid) or [])
        for k in leaves:
            seen = 0
            while k and k != 'mpstruc' and seen < 9:
                members[k].add(pid)
                k, seen = parent(k), seen + 1
            if k == 'mpstruc':
                members['mpstruc'].add(pid)
    note = next((v['copyright'] for v in (details.get('mpstruc') or {}).values() if v.get('copyright')), None)

    def depth(k):
        d = 0
        while k and k != 'mpstruc' and d < 9:
            k, d = parent(k), d + 1
        return d
    order = [k for k in old if k in members] + sorted((k for k in members if k not in old), key=lambda k: (depth(k), k))
    rows = []
    for k in order:
        title = nodes[k][0] if k in nodes else old[k][1]
        par = 0 if k == 'mpstruc' else 'mpstruc|' + parent(k)
        m = sorted(members[k])
        rows.append([k, title, len(m), par, old[k][4] if k in old else 0, ' '.join(m)])
        if k not in old and note:
            details.setdefault('mpstruc', {})['mpstruc|' + k] = {'copyright': note}
    cols['mpstruc'] = rows
    keep = {'mpstruc|' + k for k in members}
    details['mpstruc'] = {k: v for k, v in (details.get('mpstruc') or {}).items() if k in keep}
    return n


def pdb_alias(x):
    """The other form of a PDB ID: extended IDs pad a code with zeros to eight characters after pdb_, so 1k4c is
    pdb_00001k4c and 1a1a1 is pdb_0001a1a1."""
    x = str(x).lower()
    m = re.match(r'pdb_0+([1-9][0-9a-z]{3,6})$', x)
    if m:
        return m.group(1)
    return 'pdb_' + x.rjust(8, '0') if re.match(r'[1-9][0-9a-z]{3,6}$', x) else x


MOLSTAR = 'https://memprotmd-data.s3.eu-north-1.amazonaws.com/'


def molstar_thumbs():
    """The storage IDs with a Mol* picture in the public memprotmd-data bucket (databases/PDB/thumbs/<id>-molstar.jpg),
    or None if the bucket could not be listed."""
    have, token = set(), None
    while True:
        q = {'list-type': '2', 'prefix': 'databases/PDB/thumbs/', 'max-keys': '1000'}
        if token:
            q['continuation-token'] = token
        try:
            page = get(MOLSTAR + '?' + urllib.parse.urlencode(q))
        except RuntimeError:
            page = None
        if page is None:
            return None
        text = page.decode('utf-8', 'replace')
        have.update(re.findall(r'<Key>databases/PDB/thumbs/([^<]+)-molstar\.jpg</Key>', text))
        m = re.search(r'<NextContinuationToken>([^<]+)</NextContinuationToken>', text)
        if not m:
            return have
        token = m.group(1)


def site_id(acc):
    """The ID an entry is published under: the PDB's extended form, so 1a0s and pdb_00001a0s are both pdb_00001a0s."""
    a = str(acc).lower()
    return a if a.startswith('pdb_') else pdb_alias(a)


def migrate_ids(site):
    """One-off, and harmless to repeat: move the site's files from four-character codes to extended IDs. Renames
    data/entries/<code>.json and thumbs/pdb/<code>.jpg, and rewrites the IDs inside index.json, authors.json and
    status.json. pages_build replaces the old pdb/<code>/ pages with redirects. Returns the number of files moved."""
    short = re.compile(r'^[1-9][0-9a-z]{3}$')
    moved = 0
    for sub, ext in (('data/entries', '.json'), ('thumbs/pdb', '.jpg')):
        d = os.path.join(site, sub)
        if not os.path.isdir(d):
            continue
        for fn in os.listdir(d):
            stem = fn[:-len(ext)] if fn.endswith(ext) else None
            if not stem or not short.match(stem):
                continue
            src, dst = os.path.join(d, fn), os.path.join(d, site_id(stem) + ext)
            if os.path.exists(dst):
                os.remove(src)
            else:
                os.replace(src, dst)
            moved += 1
    ip = os.path.join(site, 'data', 'index.json')
    idx = load(ip, None)
    if idx and any(short.match(str(r[0])) for r in idx.get('pdb') or []):
        # until the next full update, the entries listed by a four-character code are the ones Oxford stores under it
        idx['shortFiles'] = ' '.join(sorted(str(r[0]) for r in idx['pdb'] if short.match(str(r[0]))))
        for r in idx['pdb']:
            r[0] = site_id(r[0])
        idx['pdb'].sort(key=lambda r: r[0])
        for rows in (idx.get('cols') or {}).values():
            for c in rows:
                if len(c) > 5 and isinstance(c[5], str):
                    c[5] = ' '.join(sorted(site_id(m) for m in c[5].split()))
        for k in ('snap', 'mddb'):
            if isinstance(idx.get(k), dict):
                idx[k] = {site_id(p): v for p, v in idx[k].items()}
        idx['noThumb'] = sorted(site_id(p) for p in idx.get('noThumb') or [])
        dump(ip, idx)
    ap = os.path.join(site, 'data', 'authors.json')
    au = load(ap, None)
    if au and any(short.match(p) for p in au.get('e') or {}):
        au['e'] = {site_id(p): v for p, v in au['e'].items()}
        dump(ap, au)
    sp = os.path.join(site, 'data', 'status.json')
    st = load(sp, None)
    if st and any(short.match(str(j.get('id'))) for k in ('jobs', 'stalled') for j in st.get(k) or []):
        for k in ('jobs', 'stalled'):
            for j in st.get(k) or []:
                j['id'] = site_id(j['id'])
        dump(sp, st)
    if moved:
        print('Moved %d files to extended PDB IDs' % moved)
    return moved


def mddb_lookup(ref_by):
    """How many MDDB simulations list each entry's PDB code, as {pdb: count} for MemProtMD entries, read from
    MDDB's Oxford node. A simulation is matched by its PDBIDS field or, without one, by a name
    ending in the code. None if any node's project list could not be read in full."""
    from concurrent.futures import ThreadPoolExecutor
    out = collections.Counter()
    for api in MDDB_NODES:
        def page(n, api=api):
            return json.loads(get('%s?limit=100&page=%d' % (api, n), tries=3) or b'{}')
        try:
            first = page(1)
            total = int(first.get('filteredCount') or 0)
            with ThreadPoolExecutor(6) as ex:
                pages = [first] + list(ex.map(page, range(2, (total + 99) // 100 + 1)))
        except (RuntimeError, ValueError, TypeError) as e:
            print('MDDB: could not read the project list of %s, keeping the last counts: %s' % (api, e))
            return None
        projects = [x for pg in pages for x in pg.get('projects') or []]
        if total < 1000 or len(projects) < 0.95 * total:
            print('MDDB: got %d of %d projects from %s, keeping the last counts' % (len(projects), total, api))
            return None
        n0 = sum(out.values())
        for x in projects:
            m = x.get('metadata') or {}
            ids = {str(i).lower() for i in m.get('PDBIDS') or []}
            if not ids:
                t = re.search(r'(pdb_[0-9a-z]{8}|\b[1-9][a-z0-9]{3,6})$', str(m.get('NAME') or '').lower())
                ids = {t.group(1)} if t else set()
            for pid in {pdb_alias(i) if i not in ref_by else i for i in ids}:
                if pid in ref_by:
                    out[pid] += 1
        print('MDDB: %d projects at %s, %d of them list MemProtMD entries' % (len(projects), api, sum(out.values()) - n0))
    return dict(sorted(out.items()))


def author_index(ref_by):
    """The PDB primary authors of every entry, for the author network page: {"names": [...], "n": [structures
    per author], "e": {pdb: [name indexes]}}. Spellings that differ only in spaces and full stops
    ("Stansfeld, P.J." and "Stansfeld, P. J") count as one author, shown as the most common spelling."""
    seen, spell, per = collections.Counter(), collections.defaultdict(collections.Counter), {}
    for pid in sorted(ref_by):
        keys = []
        for a in ref_by[pid].get('primary_authors') or []:
            a = re.sub(r'\s+', ' ', str(a)).strip()
            k = re.sub(r'[\s.]', '', a).lower()
            if a and k and k not in keys:
                keys.append(k)
                spell[k][a.rstrip('.') + ('.' if re.search(r'\b[A-Z]$', a.rstrip('.')) else '')] += 1
        if keys:
            per[pid] = keys
            seen.update(keys)
    order = sorted(seen, key=lambda k: (-seen[k], k))
    at = {k: i for i, k in enumerate(order)}
    return {'names': [spell[k].most_common(1)[0][0] for k in order], 'n': [seen[k] for k in order],
            'e': {pid: [at[k] for k in keys] for pid, keys in per.items()}}


def derived_groups(ref_by, sim_by, rcsb, old_cols):
    """Groupings worked out from the records themselves: protein (UniProt), organism, membrane topology
    and bound ligand. Returns ({db: rows}, {db: details}) in the same shape as the curated groups."""
    def add(groups, db, acc, title, parent, pid=None, sub=0):
        g = groups.setdefault(acc, {'title': title, 'parent': parent, 'sub': sub, 'm': set()})
        if pid:
            g['m'].add(pid)
        return g
    cols, details = {}, {}

    # proteins: UniProt accessions of the membrane chains, for proteins with at least two structures
    G = {}
    names = {}
    for pid in ref_by:
        for acc, nm in ((rcsb.get(pid) or {}).get('u') or {}).items():
            names.setdefault(acc, nm)
    for pid, ref in ref_by.items():
        tm = membrane_chains(ref)
        ents = ref.get('entities') or []
        mine = [en for en in ents if tm & set(str(en.get('chains') or '').split(','))] or ents
        accs = [x['accession'] for en in mine for x in en.get('refs') or [] if x.get('db') == 'UniProt' and x.get('accession')]
        accs += (rcsb.get(pid) or {}).get('um') or []   # the RCSB maps fusion and engineered chains more fully
        for acc in dict.fromkeys(accs):
            add(G, 'UniProt', acc, names.get(acc) or acc, 'UniProt|UniProt', pid)
    G = {k: v for k, v in G.items() if len(v['m']) >= 2}
    root = set().union(*[v['m'] for v in G.values()]) if G else set()
    G['UniProt'] = {'title': 'Proteins', 'parent': 0, 'sub': 'Structures of the same protein, by UniProt accession', 'm': root}
    cols['UniProt'] = G
    details['UniProt'] = {'UniProt|' + k: {'href': 'https://www.uniprot.org/uniprotkb/%s/entry' % k, 'copyright': {'owner': 'UniProt'}} for k in G if k != 'UniProt'}

    # organisms: domain of life, then species with at least two structures
    G = {'organism': {'title': 'Organisms', 'parent': 0, 'sub': 'Source species of the membrane chains', 'm': set()}}
    DT = {'Eukaryota': 'Eukaryotes', 'Bacteria': 'Bacteria', 'Archaea': 'Archaea', 'Viruses': 'Viruses', 'other': 'Synthetic and unclassified'}
    # some records lack the lineage, so take each name's domain from the records that have it
    votes = collections.defaultdict(collections.Counter)
    for pid in ref_by:
        for name, taxid, dom in (rcsb.get(pid) or {}).get('o') or []:
            if dom:
                votes[name][dom] += 1
    sp = {}
    for pid in ref_by:
        for name, taxid, dom in (rcsb.get(pid) or {}).get('o') or []:
            dom = dom or (votes[name].most_common(1)[0][0] if votes[name] else '')
            d = dom or 'other'
            add(G, 'organism', d, DT[d], 'organism|organism', pid)
            G['organism']['m'].add(pid)
            e = sp.setdefault(species(name, dom), {'m': set(), 'tax': {}, 'dom': collections.Counter()})
            e['m'].add(pid)
            e['tax'][name] = taxid
            e['dom'][d] += 1
    taxdet = {}
    for nm, e in sp.items():
        if len(e['m']) < 2:
            continue
        ids = [t for t in e['tax'].values() if t]
        taxid = e['tax'].get(nm) or (min(ids) if ids else 0)
        acc = str(taxid) if taxid else re.sub(r'[^A-Za-z0-9]+', '_', nm)
        if acc in G:   # same taxonomy id reached from two spellings: merge
            G[acc]['m'] |= e['m']
            continue
        G[acc] = {'title': nm, 'parent': 'organism|' + e['dom'].most_common(1)[0][0], 'sub': 0, 'm': e['m']}
        if taxid:
            taxdet['organism|' + acc] = {'href': 'https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?id=%s' % taxid, 'copyright': {'owner': 'NCBI Taxonomy'}}
    cols['organism'] = G
    details['organism'] = taxdet

    # membrane topology; entries the analysis could not classify get their own group so they can be checked
    G = {'topology': {'title': 'Membrane topology', 'parent': 0, 'sub': 'By transmembrane helices or β-strands per chain', 'm': set()},
         'alpha': {'title': 'α-helical', 'parent': 'topology|topology', 'sub': 0, 'm': set()},
         'beta': {'title': 'β-barrels', 'parent': 'topology|topology', 'sub': 0, 'm': set()},
         'unclassified': {'title': 'Not yet classified', 'parent': 'topology|topology',
                          'sub': 'The chain analysis is missing, or did not count helices and strands, for these entries', 'm': set()},
         'other': {'title': 'Not placed in the membrane', 'parent': 'topology|topology',
                   'sub': 'No chain crosses the bilayer in the simulation, so these entries may need checking', 'm': set()}}
    for pid, sim in sim_by.items():
        if pid not in ref_by:
            continue
        kind, n = topology(sim, ref_by[pid])
        G['topology']['m'].add(pid)
        G[kind]['m'].add(pid)
        if kind == 'beta' and n:
            add(G, 'topology', 'beta-%d' % n, '%d-stranded β-barrels' % n, 'topology|beta', pid)
        elif kind == 'alpha':
            k = min(n, 25)
            add(G, 'topology', 'alpha-%d' % k, ('%d transmembrane helix' % k if k == 1 else '%d transmembrane helices' % k) if k <= 24 else '25 or more transmembrane helices', 'topology|alpha', pid)
    cols['topology'] = G

    # bound ligands seen in at least five structures
    G, lig = {}, {}
    for pid, ref in ref_by.items():
        for l in ref.get('ligands') or []:
            if l.get('ligand_id'):
                d = l.get('description') or l['ligand_id']
                e = lig.setdefault(l['ligand_id'], {'d': d[:1] + d[1:].lower() if d.isupper() else d, 'm': set()})
                e['m'].add(pid)
    for k, e in lig.items():
        if len(e['m']) >= 5:
            G[k] = {'title': e['d'], 'parent': 'ligand|ligand', 'sub': 0, 'm': e['m']}
    root = set().union(*[v['m'] for v in G.values()]) if G else set()
    G['ligand'] = {'title': 'Bound ligands', 'parent': 0, 'sub': 'Structures sharing a ligand, lipid, detergent or ion', 'm': root}
    cols['ligand'] = G
    details['ligand'] = {'ligand|' + k: {'href': 'https://www.rcsb.org/ligand/%s' % k, 'copyright': {'owner': 'RCSB PDB'}} for k in G if k != 'ligand'}

    rows = {}
    for db, G in cols.items():
        order = [c[0] for c in (old_cols or {}).get(db, []) if c[0] in G]
        rest = sorted(set(G) - set(order), key=lambda k: (G[k]['parent'] != 0, -len(G[k]['m']), str(G[k]['title'])))
        rows[db] = [[k, G[k]['title'], len(G[k]['m']), G[k]['parent'], G[k]['sub'], ' '.join(sorted(G[k]['m']))] for k in order + rest]
    return rows, details


def load(path, default):
    try:
        with open(path) as f:
            return json.load(f)
    except (OSError, ValueError):
        return default


def write_random(site, index):
    """data/random.json: 300 entries with pictures, for the random structure on the lab's home page (index.json is
    too big to load there). The pick changes with each weekly release. Each row: [site ID, folder name on file
    storage, title]."""
    import random
    short = set((index.get('shortFiles') or '').split())
    no_t = set(index.get('noThumb') or [])
    rows = [r for r in index['pdb'] if r[0] not in no_t and r[1]]
    pick = random.Random(str(index.get('built'))).sample(rows, min(300, len(rows)))
    ox = lambda i: i[8:] if i.startswith('pdb_0000') and i[8:] in short else i
    dump(os.path.join(site, 'data', 'random.json'), {'built': index.get('built'), 'e': [[r[0], ox(r[0]), r[1]] for r in sorted(pick)]})


def dump(path, obj, pretty=False):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    s = json.dumps(obj, indent=2 if pretty else None, separators=None if pretty else (',', ':'), ensure_ascii=False)
    try:
        with open(path) as f:
            same = json.load(f) == json.loads(s)   # ignore key order and formatting
    except (OSError, ValueError):
        same = False
    if not same:
        with open(path, 'w') as f:
            f.write(s)
        return True
    return False


def main(site, dry):
    t0 = time.time()
    if not dry:
        migrate_ids(site)
    old = load(os.path.join(site, 'data', 'index.json'), {'pdb': [], 'cols': {}})
    state_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'state.json')
    state = load(state_path, {})
    old_state = dict(state)

    refs = api('refs', {'db': 'PDB'}, REF_FIELDS + ('accession', 'in_collections', 'db_version'))
    sims = api('simulations', {}, SIM_FIELDS + ('accession', 'last_update_time'))
    groups = api('refs', {'db': {'$in': list(DBS)}}, ('db', 'accession', 'title', 'subtitle', 'parent', 'n_simulations', 'collection_members.accession') + GROUP_DETAIL)
    version = max((r.get('db_version') or '' for r in refs), default='')
    now = datetime.datetime.now(datetime.timezone.utc)
    today = os.environ.get('MEMPROTMD_TODAY') or now.strftime('%Y-%m-%d')   # override only for testing
    last_release = str(old.get('built') or '')[:10]
    release = last_release or today

    sim_by = {s['accession']: s for s in sims if s.get('accession') and s.get('sim_complete_time')}
    ref_by = {r['accession']: r for r in refs if r.get('accession') in sim_by}
    # without the baseline entries, which the database never had: with them, enough new ones would look like a loss
    n_old = len(old.get('pdb') or []) - len(old.get('pending') or [])
    print('database %s: %d PDB records, %d finished simulations, %d published; site has %d of its entries' % (version, len(refs), len(sim_by), len(ref_by), n_old))
    if n_old and len(ref_by) < MIN_FRACTION * n_old:
        raise SystemExit('Stopping: the database lists %d entries but the site already has %d of its entries. Nothing was changed.' % (len(ref_by), n_old))

    # baseline entries: membrane proteins not (yet) simulated by MemProtMD, published with their CCD2MD, MemPrO and
    # MemPrOD systems (baseline.json: {code: {ref: <the record in Oxford's shape, from the RCSB PDB>, ...}}, written
    # by tools/memprotmd-weekly/baseline_ref.py). Their entry record has the ref and 'pending': true, no simulation.
    # Once Oxford publishes the same entry, its record is used instead.
    baseline = load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'baseline.json'), {})
    base_ids = set()
    for code, b in sorted(baseline.items()):
        code = str(code).lower()
        if code in ref_by or pdb_alias(code) in ref_by or not (b or {}).get('ref'):
            continue
        # a provisional topology: the helices and strands counted in its built system (snapshot.py), as its page shows
        # them, or the screen's spans until that has run
        snap = load(os.path.join(site, 'data', 'snapshot', site_id(code) + '.json'), {})
        ref_by[code], sim_by[code] = b['ref'], {'chains': [dict(c, count=c.get('copies') or 1) for c in snap.get('chains') or []] or b.get('chains') or []}
        base_ids.add(code)
    if base_ids:
        print('baseline: %d entries without a MemProtMD simulation' % len(base_ids))

    # entries taken off the site by hand (not_listed.json: {code: reason}), Oxford's as well as ours
    gone = {p for p in ref_by if p[-4:] in load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'not_listed.json'), {})}
    for p in gone:
        del ref_by[p], sim_by[p]
        base_ids.discard(p)

    # resolutions: Oxford has them for crystal structures but for almost none from cryo-EM. The others are asked of the
    # RCSB PDB once per entry and kept in rcsb.json ("rs"; 0: the PDB has none), before the entry records are built
    org_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'rcsb.json')
    rcsb = load(org_path, {})
    no_res = sorted(p for p in ref_by if not ref_by[p].get('resolution'))
    ask = [p for p in no_res if 'rs' not in (rcsb.get(p) or {})]
    if ask:
        found = resolution_lookup(ask)
        for p, v in found.items():
            rcsb.setdefault(p, {})['rs'] = v
        print('RCSB: asked for %d resolutions, %d found, %d have none' % (len(ask), sum(1 for v in found.values() if v), sum(1 for v in found.values() if not v)))
    for p in no_res:
        if (rcsb.get(p) or {}).get('rs'):
            ref_by[p]['resolution'] = rcsb[p]['rs']

    # Oxford's accession for an ID read from the site (pdb_00001a0s, or 1a0s in files from before the switch)
    def ox_of(x):
        x = str(x).lower()
        return x if x in ref_by else pdb_alias(x) if pdb_alias(x) in ref_by else x
    sid = {p: site_id(p) for p in ref_by}
    old_ids = {ox_of(r[0]) for r in old.get('pdb') or []}
    new_ids, changed_ids, removed = sorted(set(ref_by) - old_ids), [], sorted(old_ids - set(ref_by))
    entries_dir = os.path.join(site, 'data', 'entries')
    written, pending = 0, {}
    for pid in sorted(ref_by):
        ref, sim = ref_by[pid], sim_by[pid]
        path = os.path.join(entries_dir, sid[pid] + '.json')
        prev = load(path, None)
        if pid in base_ids:
            rec = {'ref': r3({k: ref[k] for k in REF_FIELDS if k in ref}), 'pending': True}
            if prev != json.loads(json.dumps(rec, ensure_ascii=False)):
                pending[path] = rec
            continue
        stamp = sim.get('last_update_time') or sim.get('sim_complete_time')
        # fetch the profile and thumbnail again only for new entries and simulations that changed since the last run
        fresh = pid in new_ids or prev is None or (pid in state and state[pid] != stamp)
        rec = {'ref': r3({k: ref[k] for k in REF_FIELDS if k in ref}), 'sim': r3({k: sim[k] for k in SIM_FIELDS if k in sim}),
               'files': pid + '_default_dppc'}   # the simulation's folder on file storage, under Oxford's name
        if fresh:
            if pid not in new_ids:
                changed_ids.append(pid)
            csvt = get(DATA + 'simulations/%s_default_dppc/files/contacts/relative_z_histogram.csv' % pid)
            p = profile(csvt.decode('utf-8', 'replace')) if csvt else None
        else:
            p = (prev or {}).get('prof')
        if p:
            rec['prof'] = p
        state[pid] = stamp
        if prev != json.loads(json.dumps(rec, ensure_ascii=False)):
            pending[path] = rec
    written = len(pending)
    for pid in removed:
        state.pop(pid, None)

    # groups: keep the existing order, add new ones at the end
    fixes = load(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'group_fixes.json'), {})
    by_db = collections.defaultdict(dict)
    for g in groups:
        if g.get('db') in DBS and g.get('accession'):
            by_db[g['db']][g['accession']] = g
    cols, details = {}, {}
    for db in DBS:
        order = [c[0] for c in (old.get('cols') or {}).get(db, []) if c[0] in by_db[db]]
        order += sorted(set(by_db[db]) - set(order))
        rows = []
        for acc in order:
            g = by_db[db][acc]
            mem = sorted({m.get('accession') for m in g.get('collection_members') or [] if m.get('accession') in ref_by})
            n = (g.get('n_simulations') or 0) - len({m.get('accession') for m in g.get('collection_members') or []} & gone) or len(mem)
            if db == 'mpm':
                mem, n = fix_group(mem, n, fixes.get(acc), ref_by)
            rows.append([acc, g.get('title') or acc, n, g.get('parent') or 0, g.get('subtitle') or 0, ' '.join(mem)])
            d = {k: g[k] for k in GROUP_DETAIL if g.get(k)}
            if d.get('description'):
                d['description'] = clean_text(d['description'])
            if db == 'mpm' and acc in GROUP_TEXT:
                d['description'] = GROUP_TEXT[acc]
                d.pop('description_copyright', None)
            if isinstance(d.get('copyright'), dict):
                d['copyright'] = {k: d['copyright'][k] for k in ('owner', 'origin', 'terms') if k in d['copyright']}
            if d:
                details.setdefault(db, {})[db + '|' + acc] = d
        cols[db] = rows

    # thumbnails: the site shows each entry's Mol* picture from the memprotmd-data bucket (drawn by
    # memprotmd-thumbnail.yml, queued for every new entry), else the copy of Oxford's picture kept in thumbs/pdb.
    # Entries with neither are listed in noThumb, so the site does not pick them for montages; groups without a
    # picture of their own in thumbs/<db>/ are listed in noGroupThumb and show a member's. Oxford's pictures are no
    # longer fetched.
    molstar = molstar_thumbs()
    no_t = sorted(sid[pid] for pid in ref_by
                  if not os.path.exists(os.path.join(site, 'thumbs', 'pdb', sid[pid] + '.jpg'))
                  and (molstar is None or (sid[pid] if pid in base_ids else pid) not in molstar))
    no_g = [db + '|' + c[0] for db, rows in cols.items() if db in DBS for c in rows
            if not os.path.exists(os.path.join(site, 'thumbs', db, enc(c[0]) + '.jpg'))]
    print('Thumbnails: %s Mol* pictures in the bucket; %d entries without any picture'
          % ('could not list' if molstar is None else len(molstar), len(no_t)))

    # organisms and UniProt names from the RCSB PDB: looked up once per entry and kept in rcsb.json
    # entries under an extended ID that have nothing are asked for again: until January 2027 they were asked for by that ID
    def unasked(p):
        v = rcsb.get(p) or {}
        return 'pf' not in v or (p != short_id(p) and not (v.get('o') or v.get('um')))
    missing = sorted(p for p in ref_by if unasked(p))
    if missing:
        found = rcsb_lookup(ref_by, missing)
        for p, v in found.items():
            rcsb[p] = dict(rcsb.get(p) or {}, **v)   # keeps the resolution found above
        print('RCSB: looked up %d entries, found %d' % (len(missing), len(found)))
    for p in list(rcsb):
        if p not in ref_by:
            del rcsb[p]
        else:
            merged = {}
            for n, t, d in rcsb[p].get('o') or []:
                merged.setdefault(norm_name(n), [norm_name(n), t, d])
            rcsb[p]['o'] = list(merged.values())
    orgs = {p: v.get('o') or [] for p, v in rcsb.items()}
    count = collections.Counter(o[0] for p in ref_by for o in orgs.get(p) or [])
    dom = {o[0]: o[2] for p in ref_by for o in orgs.get(p) or []}
    tax = {o[0]: o[1] for p in ref_by for o in orgs.get(p) or []}

    # Pfam: add the RCSB PDB's Pfam assignments for the membrane chains, which also cover entries the
    # Oxford mapping has not reached (it stops in 2024); families new to MemProtMD get their own group
    pfam = {c[0]: c for c in cols.get('Pfam') or []}
    extra = collections.defaultdict(set)
    for pid in ref_by:
        for acc, nm in ((rcsb.get(pid) or {}).get('pf') or {}).items():
            extra[acc].add(pid)
            if acc not in pfam:
                pfam[acc] = [acc, nm, 0, 0, 0, '']
                cols['Pfam'].append(pfam[acc])
                no_g.append('Pfam|' + acc)
                details.setdefault('Pfam', {})['Pfam|' + acc] = {'href': 'https://www.ebi.ac.uk/interpro/entry/pfam/%s/' % acc, 'copyright': {'owner': 'InterPro'}}
    for acc, c in pfam.items():
        if acc in extra:
            m = sorted(set(c[5].split()) | extra[acc])
            c[5], c[2] = ' '.join(m), len(m)

    # MemProtMD groups: entries Oxford does not know get theirs from UniProt and their fold, and the outer- and
    # inner-membrane and barrel groups are completed the same way (groups.py); group_fixes.json has the last word
    uni_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'uniprot.json')
    uni = load(uni_path, {})
    um = {pid: (rcsb.get(pid) or {}).get('um') or [] for pid in ref_by}
    asked = {a for v in um.values() for a in v}
    new_acc = asked - set(uni)
    if new_acc:
        found = groupsrc.lookup(new_acc, get)
        uni.update(found)
        print('UniProt: looked up %d proteins, found %d' % (len(new_acc), len(found)))
    uni = {a: v for a, v in uni.items() if a in asked}
    # every name and gene UniProt has for the membrane chains, and the entries of each, for the site's search
    pn_path = os.path.join(site, 'data', 'protein-names.json')
    pn_old = load(pn_path, {})
    pn = {a: v for a, v in (pn_old.get('names') or {}).items() if a in asked}
    if asked - set(pn):
        pn.update(groupsrc.lookup_names(asked - set(pn), get))
        print('UniProt: names saved for %d of %d proteins' % (len(pn), len(asked)))
    pn_in = collections.defaultdict(list)
    for pid in sorted(um):
        for a in um[pid]:
            if pn.get(a):
                pn_in[a].append(site_id(pid))
    protein_names = {'names': dict(sorted(pn.items())), 'entries': {a: ' '.join(sorted(set(v))) for a, v in sorted(pn_in.items())}}
    place = {pid: groupsrc.groups_of(topology(sim_by.get(pid) or {}, ref_by[pid])[0], [uni.get(a) for a in um[pid]],
                                       any(o[2] == 'Eukaryota' for o in orgs.get(pid) or [])) for pid in ref_by}
    for c in cols.get('mpm') or []:
        had = set(c[5].split())
        add = {pid for pid in ref_by if c[0] in place[pid] and pid not in had and (pid in base_ids or c[0] in groupsrc.COMPLETED)}
        mem, c[2] = fix_group(sorted(had | add), c[2] + len(add), fixes.get(c[0]), ref_by)
        c[5] = ' '.join(mem)
        if add:
            print('MemProtMD groups: %d entries placed in %s from UniProt and their fold' % (len(add), c[0]))

    # the bigger outside lists (MDDB, mpstruc, TCDB's protein names) are read on the first run of the day
    # or a run started by hand; other runs reuse what was saved
    daily = not old.get('mddb') or now.hour < 6 or os.environ.get('GITHUB_EVENT_NAME') in ('workflow_dispatch', 'push')

    # TCDB: Oxford's TCDB families stop in 2020; place the entries without one from TCDB's own lists,
    # then name systems and subfamilies after their proteins
    here = os.path.dirname(os.path.abspath(__file__))
    tc_path = os.path.join(here, 'tcdb.json')
    tc = tcdb_tables(tc_path, ref_by, rcsb)
    print('TCDB: %d entries without an Oxford TCDB family placed from TCDB\'s own lists' % tcdb_fill(cols, details, no_g, ref_by, rcsb, tc))
    tc['names'] = tcdb_names(load(tc_path, {}).get('names') or {}, {c[0] for c in cols.get('TCDB') or [] if c[0].count('.') == 4}, daily)
    tcdb_titles(cols, tc['names'], rcsb)

    # mpstruc: Oxford's mpstruc groups stop in 2020; place the entries without one from mpstruc's own list
    ms_path = os.path.join(here, 'mpstruc.json')
    ms = mpstruc_tables(ms_path, ref_by, daily)
    print('mpstruc: %d entries without an Oxford mpstruc group placed from mpstruc\'s own list' % mpstruc_build(cols, details, ref_by, ms))
    have = {db + '|' + c[0] for db, rows in cols.items() for c in rows}
    old_thumbs = set(no_g)
    no_g = [k for k in old_thumbs if k in have] + sorted(db + '|' + c[0] for db in ('mpstruc',) for c in cols.get(db) or []
                                                     if not os.path.exists(os.path.join(site, 'thumbs', db, enc(c[0]) + '.jpg')) and db + '|' + c[0] not in old_thumbs)

    # groupings worked out from the records: proteins, organisms, topology, ligands
    dcols, ddetails = derived_groups(ref_by, sim_by, rcsb, old.get('cols'))
    cols.update(dcols)
    for db, d in ddetails.items():
        details[db] = d
    names = sorted(count, key=lambda n: (-count[n], n))
    at = {n: i for i, n in enumerate(names)}

    # MDDB: simulations elsewhere of the same structures; looked up on the first run of the day (or a run by hand)
    mddb = {ox_of(p): n for p, n in (old.get('mddb') or {}).items() if ox_of(p) in ref_by}
    if daily:
        found = mddb_lookup(ref_by)
        if found is not None:
            mddb = found
    mddb = {site_id(p): n for p, n in mddb.items()}

    # authors and who they published with, for the author network page
    authors_path = os.path.join(site, 'data', 'authors.json')
    old_authors = load(authors_path, None)
    authors = author_index(ref_by)
    authors['e'] = {sid[p]: v for p, v in authors['e'].items()}

    # thickness histograms per MemProtMD group: the annular thickness of each member's simulation, in 0.5 A bins.
    # Oxford's databases/mpm/stats.csv holds the same histograms (2026-12-19: 1 of 10 groups identical, the rest
    # differing only by entries simulated since it was written); built here, they follow every new simulation.
    thick = {}
    for c in cols.get('mpm', []):
        h = collections.Counter()
        for pid in c[5].split():
            v = ((sim_by.get(pid) or {}).get('thinning') or {}).get('annular_thickness')
            if isinstance(v, (int, float)) and math.isfinite(v):
                h['%.1f' % (round(v * 2) / 2)] += 1
        if h:
            thick[c[0]] = {b: float(h[b]) for b in sorted(h, key=float)}
    thick = thick or old.get('thick') or {}

    def row(pid, r):
        sub = r.get('subtitle') if r.get('subtitle') and r.get('subtitle') != r.get('title') else 0
        sim = sim_by.get(pid) or {}
        th, ch = sim.get('thinning') or {}, sim.get('chains') or []
        def f1(v):
            return math.floor(v * 10 + 0.5) / 10 if isinstance(v, (int, float)) else None
        kind, n = topology(sim, r)
        stats = [f1(th.get('annular_thickness')), f1(th.get('thickness_diff')),
                 None if kind == 'unclassified' else n if kind == 'alpha' else 0,   # None: helices and strands not counted
                 None if kind == 'unclassified' else (n or 1) if kind == 'beta' else 0,
                 len(membrane_chains(r)) or len(ch)]
        return [sid[pid], r.get('title') or 0, sub, r.get('experimental_method') or 0, r.get('resolution') or 0, r.get('first_published') or 0,
                [at[o[0]] for o in orgs.get(pid) or []], stats]
    # groups list their members by the IDs the site publishes
    site_cols = {db: [c[:5] + [' '.join(sorted(sid.get(m) or site_id(m) for m in c[5].split()))] + c[6:] for c in rows] for db, rows in cols.items()}
    index = {'pdb': [row(p, r3(ref_by[p])) for p in sorted(ref_by, key=sid.get)], 'cols': site_cols, 'thick': thick, 'snap': old.get('snap') or {},
             'noThumb': no_t, 'noGroupThumb': sorted(no_g), 'built': release, 'updated': old.get('updated') or release,
             'orgs': [[n, dom[n], tax[n]] for n in names],   # [scientific name, domain, NCBI taxonomy id]; pdb rows list indexes into this
             'mddb': mddb,   # {pdb: number of MDDB simulations}, entries in MDDB only
             'shortFiles': ' '.join(sorted(p for p in ref_by if not p.startswith('pdb_') and p not in base_ids)),   # entries whose folder on file storage uses the four-character code
             'pending': sorted(sid[p] for p in base_ids)}   # baseline entries: systems from CCD2MD, MemPrO and MemPrOD; MemProtMD simulation pending

    # pipeline status, from the pipeline's own status file
    status = load(os.path.join(site, 'data', 'status.json'), {'written': release, 'jobs': []})
    raw = get(DATA + 'databases/cgdb/status.latest.yml')
    counts = collections.Counter()
    if raw:
        import yaml
        y = yaml.safe_load(raw) or {}
        jobs, stalled = [], []
        for pid, j in (y.get('pdb_ids') or {}).items():
            if not isinstance(j, dict):
                continue
            st, when, errs = str(j.get('status') or ''), str(j.get('time') or '')[:10], j.get('errors') or []
            counts[st + (' (stalled)' if errs else '')] += 1
            if st not in ('identified', 'simulating', 'converting', 'analysing'):
                continue
            item = {'id': site_id(pid), 'status': st, 'time': when}
            if not errs:
                jobs.append(item)
            elif ox_of(pid) not in ref_by:   # published entries can carry stale flags; only unpublished ones are held up
                item['error'] = '; '.join(str(e.get('error', e)) if isinstance(e, dict) else str(e) for e in errs)
                stalled.append(item)
        wr = y.get('mpm_job_written')
        status = {'written': datetime.datetime.fromtimestamp(wr, datetime.timezone.utc).strftime('%Y-%m-%d') if isinstance(wr, (int, float)) else release,
                  'jobs': sorted(jobs, key=lambda j: j['time'], reverse=True), 'stalled': sorted(stalled, key=lambda j: j['time'], reverse=True)}

    # publish only when something real has changed, not just the database's date stamp
    def strip(d, *keys):
        return {k: v for k, v in (d or {}).items() if k not in keys}
    old_status = load(os.path.join(site, 'data', 'status.json'), {})
    groups_changed = any(load(os.path.join(site, 'data', 'groups', db + '.json'), None) != json.loads(json.dumps(d, ensure_ascii=False)) for db, d in details.items())
    reasons = [x for x, c in (('entries', pending or new_ids or removed), ('index', strip(index, 'built') != strip(old, 'built')),
                               ('groups', groups_changed), ('pipeline status', strip(status, 'written') != strip(old_status, 'written')),
                               ('authors', authors != old_authors), ('protein names', protein_names != pn_old), ('change tracking', state != old_state)) if c]
    def strip2(d):
        return strip(d, 'built', 'updated')
    reasons = [r for r in reasons if r != 'index'] + (['index'] if strip2(index) != strip2(old) else [])
    if reasons:
        index['updated'] = today
    # weekly release: first run on a Monday, if anything changed since the last release
    cut = (not dry and datetime.date.fromisoformat(today).weekday() == 0 and (last_release or '') < today
           and str(index['updated']) > (last_release or ''))
    if cut:
        index['built'] = release = today
        reasons.append('weekly release')

    summary = ['MemProtMD update, database version %s' % version,
               ('Changed: %s. Publishing; release %s, updated %s' % (', '.join(reasons), release, index['updated'])) if reasons else 'Nothing has changed since %s (release %s), so nothing is published' % (index['updated'], release),
               '%d entries (%+d): %d new, %d updated, %d removed; %d entry records changed' % (len(ref_by), len(ref_by) - n_old, len(new_ids), len(changed_ids), len(removed), written),
               'New: ' + (', '.join(sid[p] for p in new_ids[:40]) + (' …' if len(new_ids) > 40 else '') if new_ids else 'none'),
               'Pipeline status (%s): %d in progress, %d stalled; %s' % (status.get('written'), len(status.get('jobs') or []), len(status.get('stalled') or []), dict(counts.most_common()))]
    if dry:
        idx_diff = json.dumps(index, sort_keys=True) != json.dumps(old, sort_keys=True)
        cdiff = {db: sum(1 for a, b in zip(cols[db], (old.get('cols') or {}).get(db, [])) if a != b) + abs(len(cols[db]) - len((old.get('cols') or {}).get(db, []))) for db in DBS}
        summary.append('Dry run: index differs=%s; group rows differing per collection %s; thick same=%s' % (idx_diff, cdiff, thick == old.get('thick')))
    elif reasons:
        for path, rec in pending.items():
            dump(path, rec)
        for pid in removed:
            if os.path.exists(os.path.join(entries_dir, site_id(pid) + '.json')):
                os.remove(os.path.join(entries_dir, site_id(pid) + '.json'))
        dump(os.path.join(site, 'data', 'index.json'), index)
        write_random(site, index)
        for db, d in details.items():
            dump(os.path.join(site, 'data', 'groups', db + '.json'), d)
        dump(os.path.join(site, 'data', 'status.json'), status)
        dump(authors_path, authors)
        dump(pn_path, protein_names)
        dump(os.path.join(site, 'data', 'growth.json'), growth_stats(ref_by, rcsb, cols))
        dump(org_path, rcsb)
        dump(uni_path, dict(sorted(uni.items())))
        dump(tc_path, tc)
        if ms:
            dump(ms_path, ms)
        with open(state_path, 'w') as f:
            json.dump(state, f, sort_keys=True, separators=(',', ':'))
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        import pages_build
        pages_build.main(site)
    summary.append('Took %.0f s' % (time.time() - t0))
    print('\n'.join(summary))
    out = os.environ.get('GITHUB_STEP_SUMMARY')
    if out:
        with open(out, 'a') as f:
            f.write('\n\n'.join(summary) + '\n')
    gh = os.environ.get('GITHUB_OUTPUT')
    if gh:
        with open(gh, 'a') as f:
            f.write('release=%s\nnew=%d\nchanged=%d\npublish=%s\ncut_release=%s\n' % (release, len(new_ids), len(changed_ids), 'true' if reasons else 'false', 'true' if cut else 'false'))


if __name__ == '__main__':
    main(sys.argv[1], '--dry-run' in sys.argv[2:])
