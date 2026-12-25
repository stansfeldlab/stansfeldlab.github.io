"""Build the published, machine-readable layer of the site from data/index.json and data/entries/:

  pdb/<id>/index.html   one indexable page per entry, at its extended PDB ID (pdb_00001a0s)
  pdb/<code>/index.html a redirect from the old four-character address (pdb/1a0s/) to the entry's page
  <page>/index.html     indexable copies of the Learn, Methods, About, Data and API pages
  group/<db>/<acc>/     one indexable page per group (protein, Pfam family, mpstruc, TCDB, organism, ligand...)
  sitemap.xml           home page, those pages, every group page and every entry page
  data/entries.tsv      one row per entry, for spreadsheets and scripts
  data/release.json     the release label (date of data/index.json) and counts

Each page is the normal app shell with a <base> pointing at the site root, a
specific title, description, canonical link and schema.org Dataset record, and
a short static summary that search engines and no-JS readers see. app.js
replaces the summary with the full entry page (window.MPM_ROUTE).

Usage: python3 -I pages_build.py <site_dir>
"""
import datetime
import html
import json
import os
import re
import shutil
import sys

SITE = 'https://stansfeldlab.github.io/memprotmd/'
STORE = 'https://memprotmd.bioch.ox.ac.uk/data/memprotmd/simulations/'   # Oxford: the run zips not yet copied as parts
BUCKET = 'https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/'        # each entry's files: {pdb}/memprotmd/dppc/
NAR = 'https://doi.org/10.1093/nar/gky1047'
BIOSCHEMAS_DATASET = 'https://bioschemas.org/profiles/Dataset/1.0-RELEASE'
TSV_COLS = ['pdb_id', 'pdb_code', 'title', 'method', 'resolution_A', 'released', 'uniprot', 'organism', 'ncbi_taxid', 'domain', 'n_chains', 'n_lipids', 'n_protein_residues',
            'bulk_thickness_A', 'annular_thickness_A', 'thickness_change_A', 'memprotmd_groups', 'mpstruc', 'tcdb', 'pfam',
            'entry_url', 'record_url', 'files_url']
STATIC = ['']  # the home page; fragment routes (#/learn) are not indexable, so the pages below get real addresses too
TEXT_PAGES = [('learn', 'Learn to use MemProtMD', 'Sixteen illustrated exercises on MemProtMD: finding structures, reading topology, snake plots and helical wheels, alignments, consensus, the 3D view and downloading data.'),
              ('methods', 'Methods', 'How MemProtMD data are made: coarse-grained simulations, contacts, bilayer thickness, membrane elements, plots, alignments, consensus and the experimental-structure overlay, with references.'),
              ('about', 'About MemProtMD', 'MemProtMD: membrane protein structures from the Protein Data Bank simulated in lipid bilayers, by Newport, Sansom and Stansfeld.'),
              ('data', 'Data files', 'MemProtMD data files: the entry table, per-entry records, group lists and simulation files, with their formats.'),
              ('api', 'API', 'Reading MemProtMD programmatically: the JSON and TSV files behind the site and how to fetch them.')]
GROUP_LABEL = {'UniProt': 'Protein', 'Pfam': 'Pfam family', 'mpstruc': 'mpstruc group', 'TCDB': 'TCDB family', 'mpm': 'MemProtMD group',
               'organism': 'Organism', 'ligand': 'Ligand', 'topology': 'Membrane topology'}
GROUP_LINKS = 200  # entries linked from a group page's static summary (the full list is on the page itself)


def enc(p):
    """The app's file-name encoding for group thumbnails (app.js enc): each character other than A-Z, a-z and 0-9 becomes -xx."""
    return re.sub(r'[^A-Za-z0-9]', lambda m: '-%02x' % ord(m.group(0)), p)


def esc(s):
    return html.escape(str(s or ''), quote=True)


def plain(s):
    return re.sub(r'<[^>]+>', '', str(s or ''))


def sentence(s):
    s = str(s or '')
    return s[0] + s[1:].lower() if s == s.upper() and len(s) > 4 else s


def method(m):
    m = ' / '.join(m) if isinstance(m, list) else str(m or '')
    return '' if m in ('0', '') else sentence(m)


def memberships(idx):
    """For each PDB code and collection, the most specific groups it belongs to."""
    out = {}
    for db, cols in idx['cols'].items():
        parent = {c[0]: (c[3] or '').split('|', 1)[-1] for c in cols}
        by_pdb = {}
        for c in cols:
            if db == 'mpm' and c[0] == 'membrane_proteins' or c[0] == db:
                continue
            for pid in (c[5] or '').split():
                by_pdb.setdefault(pid, set()).add(c[0])
        for pid, g in by_pdb.items():
            parents = {parent[x] for x in g}
            out.setdefault(pid, {})[db] = sorted(x for x in g if x not in parents)
    return out


def code(pid):
    """The four-character PDB code of an extended ID (pdb_00001a0s is 1A0S); longer codes keep the extended form."""
    m = re.match(r'pdb_0000([0-9a-z]{4})$', pid)
    return m.group(1).upper() if m else pid if pid.startswith('pdb_') else pid.upper()


def redirect(target, label, rel):
    return ('<!DOCTYPE html>\n<html lang="en"><head><meta charset="utf-8"><title>%s · MemProtMD</title>'
            '<link rel="canonical" href="%s"><meta name="robots" content="noindex">'
            '<meta http-equiv="refresh" content="0; url=%s"></head>'
            '<body><p>This MemProtMD entry has moved to <a href="%s">%s</a>.</p></body></html>\n') % (esc(label), esc(target), esc(rel), esc(rel), esc(target))


def page_for(shell, depth, route, title, desc, url, body, image='', image_alt=''):
    """The app shell as an indexable page at url: its own title, description, canonical link and summary, opening
    the app at route. depth is how many folders below the site root it sits."""
    page = shell.replace('<base href="../../">', '<base href="%s">' % ('../' * depth), 1)
    page = page.replace('<title>MemProtMD</title>', '<title>%s · MemProtMD</title>' % esc(title), 1)
    page = re.sub(r'<meta name="description" content="[^"]*">',
                  lambda _: '<meta name="description" content="%s">\n<link rel="canonical" href="%s">' % (esc(desc), url), page, count=1)
    page = re.sub(r'(<meta property="og:title" content=")[^"]*(">)', lambda m: m.group(1) + esc(title) + ' · MemProtMD' + m.group(2), page, count=1)
    page = re.sub(r'(<meta property="og:description" content=")[^"]*(">)', lambda m: m.group(1) + esc(desc) + m.group(2), page, count=1)
    page = re.sub(r'(<meta property="og:url" content=")[^"]*(">)', lambda m: m.group(1) + url + m.group(2), page, count=1)
    if image:   # link previews: the page's own picture in place of the home page's
        page = re.sub(r'(<meta property="og:image" content=")[^"]*(">)', lambda m: m.group(1) + esc(image) + m.group(2), page, count=1)
        page = re.sub(r'(<meta property="og:image:alt" content=")[^"]*(">)', lambda m: m.group(1) + esc(image_alt) + m.group(2), page, count=1)
        page = re.sub(r'<meta property="og:image:(width|height)" content="[^"]*">\n', '', page)   # the home picture's size
    page = page.replace('<div id="mpm-app"></div>', '<div id="mpm-app">%s</div>' % body, 1)
    return page.replace('<script src="app.js">', '<script>window.MPM_ROUTE = %s;</script>\n<script src="app.js">' % json.dumps(route), 1)


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        f.write(text)


def tsv_cell(v):
    return re.sub(r'[\t\r\n]+', ' ', str(v if v is not None else ''))


def main(site):
    idx = json.load(open(os.path.join(site, 'data', 'index.json')))
    release = str(idx.get('built') or '')[:10]
    member = memberships(idx)
    rows = []
    shell = open(os.path.join(site, 'index.html')).read()
    # Unversioned assets: entry pages are rebuilt with the data, not with every code change.
    shell = re.sub(r'(styles\.css|app\.js)\?v=\w+', r'\1', shell)
    shell = shell.replace('<head>\n', '<head>\n<base href="../../">\n', 1)
    # the home page's catalogue record and JSON link describe the whole database, not one entry
    shell = re.sub(r'<script type="application/ld\+json" id="mpm-catalog">.*?</script>\n', '', shell, flags=re.S)
    shell = re.sub(r'<link rel="alternate" type="application/json"[^>]*>\n', '', shell)
    shell = re.sub(r'<link rel="canonical"[^>]*>\n', '', shell)
    out_dir = os.path.join(site, 'pdb')
    # entries taken off the site by hand lose their pages (not_listed.json, which tools/memprotmd-weekly also reads)
    left_out = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'not_listed.json')
    for gone in json.load(open(left_out)) if os.path.exists(left_out) else {}:
        for folder in (gone, 'pdb_0000' + gone):
            shutil.rmtree(os.path.join(out_dir, folder), ignore_errors=True)
    os.makedirs(out_dir, exist_ok=True)
    urls = []
    # entries whose folder on file storage still uses the four-character code
    short_files = set((idx.get('shortFiles') or '').split())
    # groups by database and accession, for links between entry and group pages
    gtitle = {(db, str(c[0])): plain(c[1]) or str(c[0]) for db, cols in idx['cols'].items() for c in cols}
    linkable = {(db, str(c[0])) for db, cols in idx['cols'].items() for c in cols
                if re.match(r'[A-Za-z0-9._-]+$', str(c[0])) and (c[-1] or '').split()}

    no_thumb, no_group_thumb = set(idx.get('noThumb') or []), set(idx.get('noGroupThumb') or [])

    def entry_thumb(pid):
        """The entry's picture kept with the site (thumbs/pdb/), as the app shows it; '' if it has none."""
        return '' if pid in no_thumb or not os.path.exists(os.path.join(site, 'thumbs', 'pdb', pid + '.jpg')) else SITE + 'thumbs/pdb/%s.jpg' % pid

    def group_links(pid):
        """The groups an entry belongs to, as links to their own pages (real addresses that crawlers follow)."""
        out = []
        for db, accs in sorted((member.get(pid) or {}).items()):
            for a in accs:
                if (db, a) in linkable:
                    out.append('<li><a href="group/%s/%s/">%s</a> <span>%s</span></li>' % (db, a, esc(gtitle[(db, a)]), esc(GROUP_LABEL.get(db, db))))
        return '<h2>Groups</h2><ul>%s</ul>' % ''.join(out) if out else ''
    for row in idx['pdb']:
        pid, title, sub, meth, res, date = (row + [None] * 6)[:6]
        org = [idx['orgs'][i] for i in (row[6] if len(row) > 6 and isinstance(row[6], list) else []) if i < len(idx.get('orgs') or [])]
        P = code(pid)
        folder = (pid[-4:] if pid.startswith('pdb_0000') and pid[-4:] in short_files else pid) + '_default_dppc/'
        try:
            e = json.load(open(os.path.join(site, 'data', 'entries', pid + '.json')))
        except (OSError, ValueError):
            e = {}
        ref, sim = e.get('ref') or {}, e.get('sim') or {}
        t = sentence(plain(ref.get('title') or title)) or 'PDB ' + P
        m = method(meth)
        r = '%.2f' % res if res else ''
        r = r.rstrip('0') if r.endswith('0') else r
        facts = [x for x in [m, (r + ' Å') if r else '', ('released ' + str(date)[:4]) if date else ''] if x]
        thick = (sim.get('thinning') or {})
        pending = bool(e.get('pending'))   # a baseline entry: CCD2MD, MemPrO and MemPrOD systems, MemProtMD simulation pending
        if pending:
            desc = '%s (PDB %s%s) placed in a membrane: oriented by MemPrO, its deformation by MemPrOD, and a DPPC bilayer built by CCD2MD, with the system files to download. MemProtMD simulation pending.' % (
                t, P, ', ' + ', '.join(facts) if facts else '')
        else:
            desc = '%s (PDB %s%s) simulated in a DPPC lipid bilayer by MemProtMD: lipid contacts, bilayer thickness, membrane placement of each chain, and simulation files to download.' % (
                t, P, ', ' + ', '.join(facts) if facts else '')
        url = SITE + 'pdb/' + pid + '/'
        cit = ref.get('primary_citation') or {}
        accs = []
        for en in ref.get('entities') or []:
            for x in en.get('refs') or []:
                if x.get('db') == 'UniProt' and x.get('accession') and x['accession'] not in accs:
                    accs.append(x['accession'])
        ld = {
            '@context': 'https://schema.org', '@type': 'Dataset',
            'http://purl.org/dc/terms/conformsTo': {'@id': BIOSCHEMAS_DATASET, '@type': 'CreativeWork'},
            'name': ('MemProtMD membrane systems of %s (PDB %s)' if pending else 'MemProtMD simulation of %s (PDB %s)') % (t, P),
            'description': desc, 'url': url, 'identifier': url, 'alternateName': ['MemProtMD ' + P, 'MemProtMD ' + pid],
            'isBasedOn': 'https://doi.org/10.2210/pdb%s/pdb' % (P.lower() if len(P) == 4 else pid),
            'keywords': ['membrane protein', 'molecular dynamics', 'lipid bilayer', 'DPPC', 'lipid interactions'] + [k for k in (ref.get('keywords') or [])][:6],
            'license': 'https://creativecommons.org/licenses/by/4.0/', 'isAccessibleForFree': True,
            'creator': [{'@type': 'Person', 'name': n} for n in ('Thomas D. Newport', 'Mark S. P. Sansom', 'Phillip J. Stansfeld')],
            'includedInDataCatalog': {'@type': 'DataCatalog', 'name': 'MemProtMD', 'url': SITE},
            'citation': [NAR] + (['https://doi.org/' + cit['DOI']] if cit.get('DOI') else []),
            'measurementTechnique': 'Coarse-grained membrane system building' if pending else 'Molecular dynamics simulation',
            'distribution': [{'@type': 'DataDownload', 'encodingFormat': 'chemical/x-pdb', 'name': 'CCD2MD DPPC system',
                              'contentUrl': BUCKET + pid + '/ccd2md/dppc/structure.pdb'}] if pending else
                            [{'@type': 'DataDownload', 'encodingFormat': 'chemical/x-pdb', 'name': 'Atomistic snapshot',
                              'contentUrl': BUCKET + pid + '/memprotmd/dppc/structures/at.pdb'}],
        }
        # per-entry dates, so entry pages only change when the entry does (not with every weekly release)
        if isinstance(sim.get('sim_complete_time'), (int, float)) and sim['sim_complete_time'] > 0:
            ld['dateModified'] = datetime.datetime.fromtimestamp(sim['sim_complete_time'], datetime.timezone.utc).strftime('%Y-%m-%d')
        ldj = json.dumps(ld, ensure_ascii=False).replace('</', '<\\/')
        dl = [('Method', m), ('Resolution', (r + ' Å') if r else ''), ('Released', str(date)[:10] if date else ''),
              ('Bilayer thickness', '%.1f Å next to the protein, %.1f Å in bulk' % (thick['annular_thickness'], thick['bulk_thickness'])
               if thick.get('annular_thickness') and thick.get('bulk_thickness') else ''),
              ('Organism', '; '.join(o[0] for o in org)), ('UniProt', ', '.join(accs[:6]))]
        body = ('<main class="wrap" style="padding-block:2rem"><p><a href="#/home">MemProtMD</a></p><h1>%s</h1><p>PDB %s%s</p><p>%s</p><dl class="facts">%s</dl>'
                '<p><a href="#/ref/PDB/%s">Open the full MemProtMD entry for %s</a></p>%s</main>') % (
            esc(t), P + ('' if P == pid else ' (%s)' % pid), (' · ' + esc(sentence(plain(sub)))) if sub else '', esc(desc),
            ''.join('<dt>%s</dt><dd>%s</dd>' % (k, esc(v)) for k, v in dl if v), pid, P, group_links(pid))
        page = shell.replace('<title>MemProtMD</title>', '<title>%s (%s) · MemProtMD</title>' % (esc(t), P), 1)
        rec = SITE + 'data/entries/' + pid + '.json'
        page = re.sub(r'<meta name="description" content="[^"]*">',
                      lambda _: '<meta name="description" content="%s">\n<link rel="canonical" href="%s">\n<link rel="alternate" type="application/json" href="%s">\n<script type="application/ld+json">%s</script>' % (esc(desc), url, rec, ldj), page, count=1)
        # link previews (Bluesky, Slack, email): the entry's own title, summary and picture in its bilayer
        og = ('<!-- og -->\n<meta property="og:type" content="website">\n<meta property="og:site_name" content="MemProtMD">\n'
              '<meta property="og:title" content="%s (%s) · MemProtMD">\n<meta property="og:description" content="%s">\n<meta property="og:url" content="%s">\n'
              '<meta property="og:image" content="%s">\n<meta property="og:image:alt" content="PDB %s in its simulated lipid bilayer">\n'
              '<meta name="twitter:card" content="summary_large_image">\n<!-- /og -->\n') % (
            esc(t), P, esc(desc), url, entry_thumb(pid) or SITE + 'og-image.png', P)
        page = re.sub(r'<!-- og -->\n.*?<!-- /og -->\n', lambda _: og, page, count=1, flags=re.S)
        page = page.replace('<div id="mpm-app"></div>', '<div id="mpm-app">%s</div>' % body, 1)
        page = page.replace('<script src="app.js">', '<script>window.MPM_ROUTE = "ref/PDB/%s";</script>\n<script src="app.js">' % pid, 1)
        d = os.path.join(out_dir, pid)
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, 'index.html'), 'w') as f:
            f.write(page)
        # the old address, pdb/1a0s/, forwards to the entry's page
        if len(P) == 4 and P.lower() != pid:
            od = os.path.join(out_dir, P.lower())
            os.makedirs(od, exist_ok=True)
            with open(os.path.join(od, 'index.html'), 'w') as f:
                f.write(redirect(url, 'PDB ' + P, '../' + pid + '/'))
        urls.append((url, str(date)[:10] if date else ''))
        sv, mg = sim.get('sim_validate') or {}, member.get(pid, {})
        th = lambda k: ('%.2f' % thick[k]) if isinstance(thick.get(k), (int, float)) else ''
        rows.append([pid, P, plain(ref.get('title') or title), '; '.join(meth) if isinstance(meth, list) else ('' if str(meth) in ('0', '') else meth),
                     ('%g' % res) if res else '', str(date)[:10] if date else '', '; '.join(accs),
                     '; '.join(o[0] for o in org), '; '.join(str(o[2]) for o in org if o[2]), '; '.join(sorted({o[1] for o in org if o[1]})), sim.get('n_chains', ''),
                     sv.get('n_lipid_molecules', ''), sv.get('n_protein_residues', ''), th('bulk_thickness'), th('annular_thickness'), th('thickness_diff'),
                     '; '.join(mg.get('mpm', [])), '; '.join(mg.get('mpstruc', [])), '; '.join(mg.get('TCDB', [])), '; '.join(mg.get('Pfam', [])),
                     url, rec, BUCKET + pid + ('/' if pending else '/memprotmd/dppc/')])
    built = str(idx.get('built') or '')[:10]

    # the Learn, Methods, About, Data and API pages at their own addresses, with their text for search engines
    extra = []
    for name, title, desc in TEXT_PAGES:
        try:
            text = open(os.path.join(site, 'pages', name + '.html')).read()
        except OSError:
            continue
        url = SITE + name + '/'
        write(os.path.join(site, name, 'index.html'), page_for(shell, 1, name, title, desc, url, '<main class="wrap" style="padding-block:2rem">%s</main>' % text))
        extra.append((url, ''))

    # one page per group, listing its entries
    shutil.rmtree(os.path.join(site, 'group'), ignore_errors=True)   # groups that are gone lose their pages
    dates = {r[0]: str(r[5])[:10] for r in idx['pdb'] if len(r) > 5 and r[5]}

    def group_image(db, acc, members):
        """The picture the app shows for a group: its own, or (for protein, organism, topology and ligand groups, and
        groups without one) its first entry that has a picture, in its bilayer."""
        if db not in ('UniProt', 'organism', 'topology', 'ligand') and db + '|' + acc not in no_group_thumb:
            if os.path.exists(os.path.join(site, 'thumbs', db, enc(acc) + '.jpg')):
                return SITE + 'thumbs/%s/%s.jpg' % (db, enc(acc))
        for m in members:
            if entry_thumb(m):
                return entry_thumb(m)
        return ''
    children = {}
    for db, cols in idx['cols'].items():
        for c in cols:
            par = str(c[3] or '')
            if '|' in par and (par.split('|', 1)[0], par.split('|', 1)[1]) in linkable and (db, str(c[0])) in linkable:
                children.setdefault(tuple(par.split('|', 1)), []).append((db, str(c[0])))
    titles = {r[0]: plain(r[1]) for r in idx['pdb']}
    n_groups = 0
    for db, cols in idx['cols'].items():
        label = GROUP_LABEL.get(db, db)
        for c in cols:
            acc, name_, n, members = str(c[0]), plain(c[1]) or str(c[0]), c[2], (c[-1] or '').split()
            if not re.match(r'[A-Za-z0-9._-]+$', acc) or not members:
                continue
            name = name_ if name_ == acc else '%s (%s)' % (name_, acc)
            desc = '%s %s in MemProtMD: %d membrane protein structure%s simulated in a lipid bilayer, with their lipid contacts, bilayer thickness%s.' % (
                label, name, n, '' if n == 1 else 's', ', a structure alignment and consensus' if db in ('UniProt', 'Pfam') else '')
            url = SITE + 'group/%s/%s/' % (db, acc)
            items = ''.join('<li><a href="pdb/%s/">%s</a> %s</li>' % (m, code(m), esc(sentence(titles.get(m, '')))) for m in members[:GROUP_LINKS])
            par = str(c[3] or '').split('|', 1)
            up = ('<p>Part of <a href="group/%s/%s/">%s</a></p>' % (par[0], par[1], esc(gtitle[(par[0], par[1])]))
                  if len(par) == 2 and (par[0], par[1]) in linkable else '')
            subs = children.get((db, acc)) or []
            down = ('<h2>Subgroups</h2><ul>%s</ul>' % ''.join('<li><a href="group/%s/%s/">%s</a></li>' % (d2, a2, esc(gtitle[(d2, a2)])) for d2, a2 in subs[:GROUP_LINKS])
                    if subs else '')
            more = '<p>And %d more, listed on the full page.</p>' % (len(members) - GROUP_LINKS) if len(members) > GROUP_LINKS else ''
            body = ('<main class="wrap" style="padding-block:2rem"><p><a href="#/home">MemProtMD</a> · %s</p><h1>%s</h1><p>%s</p>'
                    '%s<p><a href="#/ref/%s/%s">Open the full MemProtMD page for %s</a></p>%s<h2>Structures</h2><ul>%s</ul>%s</main>') % (
                esc(label), esc(name_), esc(desc), up, db, acc, esc(name_), down, items, more)
            img = group_image(db, acc, members)
            write(os.path.join(site, 'group', db, acc, 'index.html'), page_for(shell, 3, 'ref/%s/%s' % (db, acc), '%s · %s' % (name_, label), desc, url, body,
                                                                              img, '%s in its simulated lipid bilayer' % name_ if img else ''))
            extra.append((url, max((dates.get(m, '') for m in members), default='')))
            n_groups += 1

    sm = ['<?xml version="1.0" encoding="UTF-8"?>', '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">']
    for s in STATIC:
        sm.append('  <url><loc>%s</loc>%s</url>' % (esc(SITE + s), '<lastmod>%s</lastmod>' % built if built and not s else ''))
    for u, d in extra + urls:
        sm.append('  <url><loc>%s</loc>%s</url>' % (u, '<lastmod>%s</lastmod>' % d if re.match(r'\d{4}-\d\d-\d\d$', d) else ''))
    sm.append('</urlset>')
    with open(os.path.join(site, 'sitemap.xml'), 'w') as f:
        f.write('\n'.join(sm) + '\n')
    with open(os.path.join(site, 'data', 'entries.tsv'), 'w') as f:
        f.write('\t'.join(TSV_COLS) + '\n')
        for r in rows:
            f.write('\t'.join(tsv_cell(v) for v in r) + '\n')
    rel = {'release': release, 'updated': str(idx.get('updated') or release)[:10], 'entries': len(idx['pdb']), 'groups': {db: len(c) for db, c in idx['cols'].items()},
           'site': SITE, 'files': BUCKET, 'run_files': STORE.rsplit('simulations/', 1)[0], 'license': 'https://creativecommons.org/licenses/by/4.0/',
           'citation': NAR, 'documentation': SITE + '#/api',
           'paths': {'index': 'data/index.json', 'table': 'data/entries.tsv', 'record': 'data/entries/{pdb}.json',
                     'groups': 'data/groups/{collection}.json', 'page': 'pdb/{pdb}/', 'simulation_files': '{files}{pdb}/memprotmd/dppc/',
                     'run_zips': '{files}{pdb}/memprotmd/dppc/run/{at|cg}.json', 'run_shared': SITE + 'run-files/{sha256}',
                     'run_zips_at_oxford': '{run_files}simulations/{folder}/files/run/'},
           'ids': 'Entries are listed under the PDB extended ID (pdb_00001a0s). Simulation files are under {files}{pdb}/memprotmd/dppc/ '
                  '(structures/, contacts/, analysis/, images/, run/). The run zips are kept as parts: run/<at|cg>.json lists each file of the zip '
                  'with its source (run/..., structures/..., or shared: run_shared). Until an entry has them, its zips are on Oxford\'s file storage, where {folder} is the record\'s '
                  '"files" field: it keeps the four-character code (1a0s_default_dppc) for entries listed in index.json "shortFiles".'}
    with open(os.path.join(site, 'data', 'release.json'), 'w') as f:
        json.dump(rel, f, indent=2)
        f.write('\n')
    print(len(urls), 'entry pages,', n_groups, 'group pages, release', release)


if __name__ == '__main__':
    main(sys.argv[1])
