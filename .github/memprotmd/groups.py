"""Which MemProtMD groups an entry belongs to, from UniProt and the helices and strands in its membrane.

Oxford made the groups from the PDB's keywords, which miss many entries (2OMF, 1BY3) and can describe the cargo and not
the complex (LolCDE with Lpp), and it does not know the entries that came after its last release. So:
  - every entry without a MemProtMD simulation gets its groups here;
  - every entry is added to the outer- or inner-membrane group when UniProt puts its membrane chains there, and to
    the barrels when strands were counted (COMPLETED).
Oxford's other memberships stay as they are, and group_fixes.json has the last word.

UniProt is asked once per protein; what matters of its record is kept in uniprot.json as one letter each:
  O outer membrane (bacteria, mitochondria, plastids)   I inner membrane (the same)   M another membrane
  G GPCR   C ion channel   L ligand-gated ion channel family   A ABC transporter   Q aquaporin
"""
import json
import time

COMPLETED = ('outer_membrane_proteins', 'inner_membrane_proteins', 'beta_barrel')
URL = 'https://rest.uniprot.org/uniprotkb/accessions?format=json&fields=accession,cc_subcellular_location,cc_similarity,keyword&accessions='
OUTER = {'KW-0998', 'KW-1000', 'KW-1002'}
INNER = {'KW-0997', 'KW-0999', 'KW-1001'}
GPCR, CHANNEL = 'KW-0297', 'KW-0407'
LIGAND = ('ligand-gated ion channel (tc 1.a.9)', 'glutamate-gated ion channel (tc 1.a.10.1)', 'p2x receptor family')
ABC = ('abc transporter superfamily', 'binding-protein-dependent transport system permease', 'abc-4 integral membrane protein')
AQUAPORIN = ('mip/aquaporin',)


def letters(record):
    """The letters of one UniProtKB record."""
    kw = {k.get('id') for k in record.get('keywords') or []}
    places, family = [], ''
    for c in record.get('comments') or []:
        if c.get('commentType') == 'SUBCELLULAR LOCATION':
            places += [((s.get('location') or {}).get('value') or '').lower() for s in c.get('subcellularLocations') or []]
        elif c.get('commentType') == 'SIMILARITY':
            family += ' '.join(t.get('value') or '' for t in c.get('texts') or []).lower() + ' '
    places = [p for p in places if 'membrane' in p and 'host' not in p]
    out = ''
    if kw & OUTER or any('outer membrane' in p for p in places):
        out += 'O'
    if kw & INNER or any('inner membrane' in p for p in places):
        out += 'I'
    if any('outer membrane' not in p and 'inner membrane' not in p for p in places):
        out += 'M'
    for letter, yes in (('G', GPCR in kw), ('C', CHANNEL in kw), ('L', any(f in family for f in LIGAND)),
                        ('A', any(f in family for f in ABC)), ('Q', any(f in family for f in AQUAPORIN))):
        out += letter if yes else ''
    return out


def lookup(accessions, get):
    """{accession: letters} for those UniProt answers for; the others are asked again next time."""
    found = {}
    accessions = sorted(accessions)
    for i in range(0, len(accessions), 100):
        batch = accessions[i:i + 100]
        try:
            rows = json.loads(get(URL + ','.join(batch))).get('results') or []
        except (RuntimeError, ValueError, TypeError, AttributeError) as e:
            print('UniProt lookup failed for a batch, will retry next run:', e)
            continue
        for r in rows:
            for a in [r.get('primaryAccession')] + (r.get('secondaryAccessions') or []):
                if a in batch:
                    found[a] = letters(r)
        time.sleep(0.3)
    return found


NAMES_URL = 'https://rest.uniprot.org/uniprotkb/accessions?format=json&fields=accession,protein_name,gene_names&accessions='


def names_of(record):
    """Every name of one UniProtKB record, for the site's search: genes first (with synonyms and locus tags such as
    Rv1819c), then the recommended, submitted, alternative and short protein names, CD antigens and INNs."""
    out = []

    def add(x):
        v = ((x or {}).get('value') or '').strip()
        if v and v.lower() not in {o.lower() for o in out}:
            out.append(v)
    for gene in record.get('genes') or []:
        add(gene.get('geneName'))
        for x in (gene.get('synonyms') or []) + (gene.get('orderedLocusNames') or []):
            add(x)
    d = record.get('proteinDescription') or {}
    for n in [d.get('recommendedName')] + (d.get('submissionNames') or []) + (d.get('alternativeNames') or []):
        add((n or {}).get('fullName'))
        for x in (n or {}).get('shortNames') or []:
            add(x)
    for x in (d.get('cdAntigenNames') or []) + (d.get('innNames') or []):
        add(x)
    return '; '.join(out)


def lookup_names(accessions, get):
    """{accession: its names, '; ' between} for every accession in a batch UniProt answers ('' where it has no such
    record); a batch that fails is asked again next time."""
    found = {}
    accessions = sorted(accessions)
    for i in range(0, len(accessions), 100):
        batch = accessions[i:i + 100]
        try:
            rows = json.loads(get(NAMES_URL + ','.join(batch)))['results']
            got = {a: names_of(r) for r in rows for a in [r.get('primaryAccession')] + (r.get('secondaryAccessions') or []) if a in batch}
        except (RuntimeError, ValueError, TypeError, AttributeError, KeyError) as e:
            print('UniProt names failed for a batch, will retry next run:', e)
            continue
        if got:
            found.update({a: got.get(a, '') for a in batch})
        time.sleep(0.3)
    return found


def groups_of(kind, proteins, eukaryote=False):
    """The groups of an entry from its fold ('alpha', 'beta', ...) and the letters of its membrane chains' proteins."""
    known = [p for p in proteins if p is not None]
    every = set(''.join(known))
    out = {'membrane_proteins'}
    if kind == 'alpha':
        out.add('alpha_helical')
    elif kind == 'beta':
        out.add('beta_barrel')
    # a barrel UniProt has in an outer membrane; helices only when every chain is in that membrane and no other, since a
    # cannabinoid receptor, STING or the complex around an outer-membrane cargo is there on the side
    if 'O' in every and (kind == 'beta' or known and all('O' in p and 'I' not in p and 'M' not in p for p in known)):
        out.add('outer_membrane_proteins')
    # in a eukaryote some chain only there: a transporter of the plasma membrane may be in mitochondria as well. In
    # bacteria 'cell membrane' and 'inner membrane' are one
    if any('I' in p and not (eukaryote and 'M' in p) for p in known) and kind != 'beta' and 'outer_membrane_proteins' not in out:
        out.add('inner_membrane_proteins')
    if kind != 'beta':
        for letter, names in (('G', ['gpcrs']), ('C', ['ion_channels']), ('L', ['ligand_gated_ion_channels', 'ion_channels']),
                              ('A', ['abc_transporter']), ('Q', ['aquaporins'])):
            if letter in every:
                out.update(names)
    return out
