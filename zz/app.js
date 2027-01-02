/* MemProtMD static site (modernised draft). Data comes from static JSON; bulky files stay on file storage. */
(function () {
  'use strict';
  var CFG = window.MPM_CFG || {};
  var STORE = CFG.storage || 'https://memprotmd.bioch.ox.ac.uk/data/memprotmd/';
  /* Each simulation's files are in the memprotmd-data bucket under pdb/<entry>/memprotmd/dppc/ (structures/,
     contacts/, analysis/, images/, and run/: the parts of the ready-to-run zips), copied from Oxford's file storage. */
  var BUCKET = CFG.entryData || 'https://memprotmd-data.s3.eu-north-1.amazonaws.com/pdb/';
  function simBase(pdb) { return BUCKET + pdb + '/memprotmd/dppc/'; }
  /* Entries are listed under the PDB's extended ID (pdb_00001a0s). Their folders on file storage keep the name the
     Oxford database gave them, which for most is the four-character code: oxId gives that name. */
  var OXF = {};
  /* baseline entries (index.json 'pending'): systems from CCD2MD, MemPrO and MemPrOD, no MemProtMD simulation yet */
  var PEND = {};
  function oxId(id) { id = String(id); return OXF[id] || id; }
  var DB = null, byId = {}, colById = {}, kids = {}, memberOf = null, searchRecs = null, ALL = null, NOT = {}, NOG = {}, GROUPS = {}, ORGS = [], SYNS = {};
  var app = document.getElementById('mpm-app');
  var DBNAMES = { mpm: 'MemProtMD groups', TCDB: 'TCDB', mpstruc: 'mpstruc', Pfam: 'Pfam', PDB: 'PDB', UniProt: 'Protein', organism: 'Organism', topology: 'Membrane topology', ligand: 'Bound ligand' };
  /* Groupings worked out from the records (by the update job) rather than curated; they have no montage images of their own. */
  var DERIVED = { UniProt: 1, organism: 1, topology: 1, ligand: 1 };
  var DOMAINS = [['Eukaryota', 'Eukaryotes'], ['Bacteria', 'Bacteria'], ['Archaea', 'Archaea'], ['Viruses', 'Viruses']];

  function esc(s) { return String(s == null ? '' : s).replace(/[&<>"]/g, function (c) { return { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]; }); }
  function ttl(s) { return esc(s).replace(/&lt;(\/?)(sub|sup|i|em|b)&gt;/g, '<$1$2>').replace(/&amp;([a-z]+|#\d+);/gi, '&$1;'); }
  function plain(s) { return String(s || '').replace(/<[^>]+>/g, ''); }
  function sentence(s) { s = String(s || ''); return s === s.toUpperCase() && s.length > 4 ? s.charAt(0) + s.slice(1).toLowerCase() : s; }
  function enc(p) { return p.replace(/[^A-Za-z0-9]/g, function (c) { return '-' + ('0' + c.charCodeAt(0).toString(16)).slice(-2); }); }
  function dec(h) { return h.replace(/-([0-9a-f]{2})/g, function (m, x) { return String.fromCharCode(parseInt(x, 16)); }); }
  function href(path) { return CFG.prettyHash ? '#/' + path : '#' + enc(path); }
  function refHref(db, acc) { return href('ref/' + db + '/' + acc); }
  function num(n) { return Number(n).toLocaleString('en-GB'); }
  var PH = 'data:image/svg+xml,' + encodeURIComponent('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 100"><rect width="100" height="100" fill="#fff"/><rect y="38" width="100" height="24" fill="#eaf0fb"/><g fill="#1f499e" opacity=".45"><rect x="33" y="24" width="8" height="52" rx="4"/><rect x="46" y="20" width="8" height="60" rx="4"/><rect x="59" y="24" width="8" height="52" rx="4"/></g></svg>');
  window.mpmPh = function (el) { el.onerror = null; el.src = PH; };
  /* Pictures: each entry's Mol* render in the memprotmd-data bucket (molstarThumb), else the copy of Oxford's picture
     kept with the site. Entries with neither are in noThumb (NOT) and get the placeholder. */
  function pdbThumb(id) { return NOT[id] ? null : 'thumbs/pdb/' + id + '.jpg'; }
  function colThumb(db, acc) { if (DERIVED[db] || NOG[db + '|' + acc]) { var m = sample(db, acc); return m ? pdbThumb(m) : null; } return 'thumbs/' + db + '/' + enc(acc) + '.jpg'; }
  /* a group's picture: its structures in the order the table lists them, each from its own thumbnail, turned over
     as its entry is and linking to it; fitMontage then keeps as many rows as reach down the list beside it */
  function montage(ids) {
    if (CFG.remoteImages === false) return null;
    var pick = ids.filter(function (m) { return byId[m] && !NOT[m]; });
    if (!pick.length) return null;
    return { n: pick.length, html: pick.map(function (m) { return '<a href="' + refHref('PDB', m) + '" title="' + esc(PID(m)) + ': ' + esc(String(byId[m][1] || '').slice(0, 80)) + '">' + imgTag('pdbtile', m, '', 'PDB ' + PID(m) + ' in its simulated bilayer') + '</a>'; }).join('') };
  }
  /* as many whole rows of the group's picture as fit beside its structures list, down to the list's end (its
     "Show more" button); six when the picture sits below the list on a narrow screen */
  function fitMontage() {
    var m = document.querySelector('.montage'), s = document.getElementById('grp-structs');
    if (!m) return;
    var tiles = Array.prototype.slice.call(m.children);
    tiles.forEach(function (t) { t.hidden = false; });
    var cols = Math.max(1, getComputedStyle(m).gridTemplateColumns.split(' ').length), keepN = tiles.length;
    if (s && m.getBoundingClientRect().top < s.getBoundingClientRect().bottom) {
      var bottom = s.getBoundingClientRect().bottom;
      keepN = tiles.filter(function (t) { return t.getBoundingClientRect().bottom <= bottom + 1; }).length;
    } else keepN = Math.min(tiles.length, 6);
    keepN = Math.max(Math.min(tiles.length, cols), keepN - keepN % cols || Math.min(tiles.length, cols));
    tiles.forEach(function (t, i) { t.hidden = i >= keepN; });
  }
  window.addEventListener('resize', function () { clearTimeout(fitMontage.t); fitMontage.t = setTimeout(fitMontage, 150); });
  function sample(db, acc) { var c = colById[db + '|' + acc]; if (!c) return null; var m = members(c); for (var i = 0; i < m.length; i++) if (!NOT[m[i]] && byId[m[i]]) return m[i]; return null; }
  /* one quiet line crediting a description taken from elsewhere: "From Wikipedia: Transmembrane protein · CC BY-SA" */
  function srcCredit(cr) {
    if (!cr || !cr.origin) return '';
    var wiki = /wikipedia\.org/i.test(cr.origin), page = '';
    try { page = decodeURIComponent(cr.origin.split('/').pop()).replace(/_/g, ' '); } catch (e) { page = ''; }
    var who = wiki ? 'Wikipedia' + (page ? ': ' + page : '') : String(cr.owner || 'source').replace(/\s+and contributors$/i, '');
    return '<p class="small muted src-credit">From ' + extA(cr.origin, esc(who) + ' ↗') + (cr.terms ? ' · ' + extA(cr.terms, wiki ? 'CC BY-SA' : 'reuse terms') : '') + '</p>';
  }
  function legacyImgUrl(kind, a) {
    var p = a.split('/');
    if (kind === 'pdb100') return pdbThumb(a);
    if (kind === 'pdbhero' || kind === 'pdbtile' || kind === 'pdbsim') return pdbThumb(a);
    if (kind === 'col100') return colThumb(p[0], p.slice(1).join('/'));
    if (kind === 'colhero') return colThumb(p[0], p.slice(1).join('/'));
    if (kind === 'sim') return CFG.remoteImages === false ? null : simBase(p[0]) + 'images/' + p[1] + '.jpg';
    return null;
  }
  /* entries drawn from their CCD2MD system even where there is a simulation: those built in two membranes, and those
     without a simulation in a curved one (data/snapshot/ccd2md-pictures.json, from snapshot.py: each with the names of the
     sides above, between and below its two membranes) */
  var CPIC = {};
  function molstarThumb(kind, a) {
    if (CFG.remoteImages === false) return null;
    var id, T = 'https://memprotmd-data.s3.eu-north-1.amazonaws.com/databases/PDB/thumbs/';
    if (kind === 'pdbsim') return T + oxId(a) + '-molstar.jpg';      /* the simulation's own */
    if (kind === 'pdb100' || kind === 'pdbhero' || kind === 'pdbtile') id = a;
    else if (kind === 'col100' || kind === 'colhero') {
      var slash = a.indexOf('/'), db = a.slice(0, slash), acc = a.slice(slash + 1);
      if (DERIVED[db] || kind === 'col100') id = sample(db, acc);
    }
    return !id ? null : T + (CPIC[id] ? id + '-ccd2md' : oxId(id)) + '-molstar.jpg';
  }
  function imgUrl(kind, a) { return molstarThumb(kind, a) || legacyImgUrl(kind, a); }
  function legacyAttr(kind, a) {
    var url = molstarThumb(kind, a) && legacyImgUrl(kind, a);
    return url ? ' data-legacy-src="' + esc(url) + '"' : '';
  }
  window.mpmFb = function (el) {
    var legacy = el.getAttribute('data-legacy-src');
    if (legacy) { el.removeAttribute('data-legacy-src'); el.src = legacy; return; }
    var f = el.getAttribute('data-fb'); el.removeAttribute('data-fb'); if (f === 'hide') { el.closest('.well').hidden = true; return; } if (f) { el.src = f; return; } el.onerror = null; el.src = PH; };
  function fbAttr(kind, a) { return legacyAttr(kind, a); }
  function imgTag(kind, a, cls, alt) {
    /* an entry's pictures turn over with the entry (isFlip: its default orientation, or the reader's choice) */
    var who = /^pdb/.test(kind) ? canonId(a) : kind === 'col100' && CFG.remoteImages !== false ? (function (i) { return sample(a.slice(0, i), a.slice(i + 1)); })(a.indexOf('/')) : null;
    if (who && isFlip(who)) cls = (cls ? cls + ' ' : '') + 'flipped';
    return '<img' + (cls ? ' class="' + cls + '"' : '') + ' src="' + (imgUrl(kind, a) || PH) + '"' + fbAttr(kind, a) + ' alt="' + esc(alt || '') + '" loading="lazy" onerror="mpmFb(this)">'; }
  function ago(d) {
    if (!d) return '';
    var days = (Date.now() - new Date(d).getTime()) / 864e5;
    if (days < 1) return 'today';
    if (days < 45) return Math.round(days) + ' days ago';
    if (days < 345) return Math.round(days / 30.4) + ' months ago';
    var y = Math.round(days / 365.25); return y + (y === 1 ? ' year ago' : ' years ago');
  }
  function fmtDate(d) { if (!d) return ''; var t = new Date(d); return isNaN(t) ? esc(d) : t.toLocaleDateString('en-GB', { day: 'numeric', month: 'short', year: 'numeric' }); }
  function getJSON(u) { return fetch(u).then(function (r) { if (!r.ok) throw new Error(u); return r.json(); }); }
  function getText(u) { return fetch(u).then(function (r) { if (!r.ok) throw new Error(u); return r.text(); }); }
  /* RCSB PDB: extended ids (pdb_ plus eight characters); a four-character code is padded with zeros */
  function rcsbId(id) { id = String(id || '').toLowerCase(); return /^pdb_[0-9a-z]{8}$/.test(id) ? id : /^[0-9a-z]{4}$/.test(id) ? 'pdb_0000' + id : ''; }
  function rcsbImg(id) { var r = rcsbId(id); return r ? 'https://cdn.rcsb.org/images/structures/pdb/' + r + '_assembly-1.jpeg' : ''; }
  function rcsbPage(id) { var r = rcsbId(id); return r ? 'https://www.rcsb.org/structure/' + r : ''; }
  /* the entry a pipeline job is for, whichever ID form the job uses */
  function shortId(id) { return canonId(id); }
  /* a ligand by its Chemical Component Dictionary code: the name too where it is short enough to read */
  var LIG_MAX = 40;
  function ligName(code, name) { name = String(name || ''); return name && name.length <= LIG_MAX ? name : String(code); }
  function ligCcd(code) { return 'https://www.rcsb.org/ligand/' + encodeURIComponent(code); }
  function extA(url, text, cls) { return '<a' + (cls ? ' class="' + cls + '"' : '') + ' href="' + esc(url) + '" target="_blank" rel="noopener">' + text + '</a>'; }
  function each(sel, fn) { Array.prototype.forEach.call(app.querySelectorAll(sel), fn); }
  /* YouTube videos play in place, from youtube-nocookie.com, only once someone asks for them */
  function ytFrame(id, title) {
    return '<div class="yt"><iframe src="https://www.youtube-nocookie.com/embed/' + encodeURIComponent(id) + '?autoplay=1&rel=0" title="' + esc(title || 'Video') + '" allow="autoplay; encrypted-media; picture-in-picture; fullscreen" allowfullscreen referrerpolicy="strict-origin-when-cross-origin"></iframe></div>';
  }
  document.addEventListener('click', function (ev) {
    var b = ev.target.closest && ev.target.closest('[data-yt]');
    if (!b) return;
    ev.preventDefault();
    var box = b.closest('figure, .video') || b, html = ytFrame(b.getAttribute('data-yt'), b.getAttribute('data-yt-title'));
    if (box.tagName === 'FIGURE') { box.classList.add('playing'); box.innerHTML = html + '<figcaption class="small">' + esc(b.getAttribute('data-yt-title') || '') + '</figcaption>'; }
    else box.outerHTML = html;
  });
  /* The ready-to-run zips are kept as parts (tools/memprotmd-simfiles/copy_runs.py): a manifest, run/<at|cg>.json,
     lists the zip's members in order; each comes from the entry's own run/ folder, its structures/ folder, or the
     files every zip shares (run-files/<sha256> on this site). runZip fetches them, checks each one's size and
     SHA-256, and builds the zip (deflated where the browser can, else stored). */
  var RUNFILES = CFG.runFiles || 'run-files/';
  var CRC = (function () { var t = new Uint32Array(256); for (var n = 0; n < 256; n++) { var c = n; for (var k = 0; k < 8; k++) c = c & 1 ? 0xEDB88320 ^ (c >>> 1) : c >>> 1; t[n] = c >>> 0; } return t; })();
  function crc32(u8) { var c = 0xFFFFFFFF; for (var i = 0; i < u8.length; i++) c = CRC[(c ^ u8[i]) & 255] ^ (c >>> 8); return (c ^ 0xFFFFFFFF) >>> 0; }
  function hex(buf) { return Array.prototype.map.call(new Uint8Array(buf), function (b) { return ('0' + b.toString(16)).slice(-2); }).join(''); }
  function deflate(u8) {
    if (!window.CompressionStream || u8.length < 64) return Promise.resolve(null);
    try { return new Response(new Blob([u8]).stream().pipeThrough(new CompressionStream('deflate-raw'))).arrayBuffer().then(function (b) { return new Uint8Array(b); }, function () { return null; }); }
    catch (e) { return Promise.resolve(null); }
  }
  function runZip(manUrl, base, progress) {
    return getJSON(manUrl).then(function (m) {
      var parts = [], done = 0;
      return m.members.reduce(function (p, f) {
        return p.then(function () {
          var u = f.source === 'shared' ? RUNFILES + f.sha256 : base + f.source.split('/').map(encodeURIComponent).join('/');
          return fetch(u).then(function (r) { if (!r.ok) throw new Error(f.name + ': ' + r.status); return r.arrayBuffer(); }).then(function (buf) {
            if (buf.byteLength !== f.bytes) throw new Error(f.name + ': wrong size');
            return crypto.subtle.digest('SHA-256', buf).then(function (h) {
              if (hex(h) !== f.sha256) throw new Error(f.name + ': checksum does not match');
              var raw = new Uint8Array(buf);
              return deflate(raw).then(function (z) {
                var use = z && z.length < raw.length;
                parts.push({ f: f, crc: crc32(raw), data: use ? z : raw, method: use ? 8 : 0, size: raw.length });
                done++; if (progress) progress(done, m.members.length);
              });
            });
          });
        });
      }, Promise.resolve()).then(function () { return zipBlob(parts); });
    });
  }
  function zipBlob(parts) {
    var out = [], cd = [], off = 0, te = new TextEncoder();
    function hdr(n) { return new DataView(new ArrayBuffer(n)); }
    parts.forEach(function (p) {
      var name = te.encode(p.f.name), d = p.f.date_time || [1980, 1, 1, 0, 0, 0];
      var time = (d[3] << 11) | (d[4] << 5) | (d[5] >> 1), date = ((Math.max(d[0], 1980) - 1980) << 9) | (d[1] << 5) | d[2];
      var l = hdr(30); l.setUint32(0, 0x04034b50, true); l.setUint16(4, 20, true); l.setUint16(6, 0x0800, true); l.setUint16(8, p.method, true);
      l.setUint16(10, time, true); l.setUint16(12, date, true); l.setUint32(14, p.crc, true); l.setUint32(18, p.data.length, true);
      l.setUint32(22, p.size, true); l.setUint16(26, name.length, true); l.setUint16(28, 0, true);
      var c = hdr(46); c.setUint32(0, 0x02014b50, true); c.setUint16(4, 20, true); c.setUint16(6, 20, true); c.setUint16(8, 0x0800, true);
      c.setUint16(10, p.method, true); c.setUint16(12, time, true); c.setUint16(14, date, true); c.setUint32(16, p.crc, true);
      c.setUint32(20, p.data.length, true); c.setUint32(24, p.size, true); c.setUint16(28, name.length, true); c.setUint32(42, off, true);
      out.push(l.buffer, name, p.data); cd.push(c.buffer, name);
      off += 30 + name.length + p.data.length;
    });
    var cdLen = cd.reduce(function (n, b) { return n + (b.byteLength || b.length); }, 0), e = hdr(22);
    e.setUint32(0, 0x06054b50, true); e.setUint16(8, parts.length, true); e.setUint16(10, parts.length, true);
    e.setUint32(12, cdLen, true); e.setUint32(16, off, true);
    return new Blob(out.concat(cd, [e.buffer]), { type: 'application/zip' });
  }
  /* Downloads are saved under the entry's ID (pdb_00001a0s-ready.pdb). Browsers ignore a link's file name for files
     from another site, so the file is fetched and saved from here; if that fails, the link opens as usual. A link
     with data-zip is built from its parts (runZip); if that fails, the link (Oxford's zip) opens instead. */
  document.addEventListener('click', function (ev) {
    var a = ev.target.closest && ev.target.closest('a[data-save]');
    if (!a || ev.button || ev.ctrlKey || ev.metaKey || ev.shiftKey || ev.altKey || a.classList.contains('saving')) return;
    ev.preventDefault();
    a.classList.add('saving');
    var label = a.textContent, zip = a.getAttribute('data-zip');
    (zip ? runZip(zip, a.getAttribute('data-base'), function (n, t) { a.textContent = label + ' (preparing ' + n + ' of ' + t + ' files)'; })
      : fetch(a.href).then(function (r) { if (!r.ok) throw new Error(r.status); return r.blob(); })).then(function (b) {
      var u = URL.createObjectURL(b), t = document.createElement('a');
      t.href = u; t.download = a.getAttribute('data-save'); document.body.appendChild(t); t.click(); t.remove();
      setTimeout(function () { URL.revokeObjectURL(u); }, 60000);
    }).catch(function () { window.open(a.href, '_blank', 'noopener'); }).then(function () { a.classList.remove('saving'); a.textContent = label; });
  });

  /* ---------- data ---------- */
  function load() {
    var orient = getJSON('data/orientation.json').then(function (o) { AUTOFLIP = o.flip || {}; }).catch(function () {});
    var pics = getJSON('data/snapshot/ccd2md-pictures.json').then(function (d) { CPIC = d; }).catch(function () {});
    var syn = getJSON('data/synonyms.json').then(function (d) { SYNS = d.terms || {}; }).catch(function () {});
    return Promise.all([getJSON('data/index.json'), orient, pics, syn]).then(function (r) { var d = r[0];
      DB = d; ORGS = d.orgs || []; (d.noThumb || []).forEach(function (k) { NOT[k] = 1; }); (d.noGroupThumb || []).forEach(function (k) { NOG[k] = 1; });
      d.pdb.forEach(function (r) { byId[r[0]] = r; });
      (d.shortFiles || '').split(' ').forEach(function (c) { if (c) OXF['pdb_0000' + c] = c; });
      (d.pending || []).forEach(function (k) { PEND[k] = 1; });
      Object.keys(d.cols).forEach(function (db) {
        d.cols[db].forEach(function (c) {
          var o = colById[db + '|' + c[0]] = { db: db, acc: c[0], title: c[1], n: c[2], parent: c[3] || null, sub: c[4] || '', mem: c[5] };
          /* ligands with long chemical names are shown by their CCD code; the full name stays for search and the ligand's page */
          if (db === 'ligand' && c[0] !== 'ligand') { o.full = c[1]; o.title = ligName(c[0], c[1]); }
        });
      });
      Object.keys(colById).forEach(function (id) { var p = colById[id].parent; if (p) (kids[p] = kids[p] || []).push(id); });
    });
  }
  function groupInfo(db) { if (!GROUPS[db]) GROUPS[db] = getJSON('data/groups/' + db + '.json').catch(function () { return {}; }); return GROUPS[db]; }
  /* PDB citation titles lose their superscripts: "Mg 2+ transport" should read "Mg2+ transport" */
  function ionFix(t) { return String(t || '').replace(/\b(Mg|Ca|Zn|Na|K|Cu|Fe|Mn|Ni|Co|Cl|H|Li|Cd|Ba|Sr|Cs|Rb) (\d[+\-\u2212]|[+\-\u2212](?=[,.;:)\/]| [a-z]|$))/g, '$1$2'); }
  /* four-character PDB codes are shown in capitals, extended ones (pdb_00001abc) as the PDB writes them */
  function PID(p) { p = String(p).toLowerCase(); var m = p.match(/^pdb_0000([0-9a-z]{4})$/); return m ? m[1].toUpperCase() : /^pdb_/.test(p) ? p : p.toUpperCase(); }
  /* the extended form, pdb_00001a0s, shown beside the four-character code whichever form the data uses */
  function extId(p) { p = String(p).toLowerCase(); return /^pdb_/.test(p) ? p : altId(p) || p; }
  /* the code other databases (PDBe, PDBj, OPM, PDBTM) look entries up by */
  function pdbCode(p) { p = String(p).toLowerCase(); var m = p.match(/^pdb_0000([0-9a-z]{4})$/); return m ? m[1] : p; }
  /* The PDB's extended IDs pad a code with zeros to eight characters after pdb_: 1k4c is pdb_00001k4c, and a
     longer code such as 1a1a1 is pdb_0001a1a1. Either form finds the entry, whichever the database lists it under. */
  function altId(x) {
    x = String(x).toLowerCase(); var m = x.match(/^pdb_0+([1-9][0-9a-z]{3,6})$/);
    return m ? m[1] : /^[1-9][0-9a-z]{3,6}$/.test(x) ? 'pdb_' + ('0000000' + x).slice(-8) : null;
  }
  function canonId(x) { x = String(x).toLowerCase(); if (byId[x]) return x; var y = altId(x); return y && byId[y] ? y : x; }
  function pdbTitle(t, acc) { return t ? sentence(t) : 'PDB ' + PID(String(acc)); }
  function members(c) { return c.mem ? c.mem.split(' ') : []; }
  function lineage(id) { var out = [], g = 0; while (id && colById[id] && g++ < 20) { out.unshift(id); id = colById[id].parent; } return out; }
  function collectionsOf(pdb) {
    if (!memberOf) { memberOf = {}; Object.keys(colById).forEach(function (id) { members(colById[id]).forEach(function (m) { (memberOf[m] = memberOf[m] || []).push(id); }); }); }
    return memberOf[pdb] || [];
  }

  /* ---------- search ---------- */
  /* Words match whole, singular or plural, and a hyphen may be a space or missing; "quoted phrases" match exactly.
     data/synonyms.json adds other words for some terms. An entry is also found by the name of a group it is in
     (GROUP_DBS; not TCDB's broad classes, as 1.B "β-Barrel Porins" holds every barrel), below the entries whose own text matches. Best matches come first (the score in search). */
  var GROUP_DBS = { mpm: 1, TCDB: 1, mpstruc: 1, Pfam: 1, UniProt: 1 }, SYN = null, VOCAB = null, PNAMES = null, PNLOAD = null;
  /* every name and gene UniProt has for the proteins in the membrane (data/protein-names.json, kept by update.py) */
  function loadNames() {
    if (!PNLOAD) PNLOAD = getJSON('data/protein-names.json').catch(function () { return {}; }).then(function (d) {
      PNAMES = Object.keys(d.names || {}).filter(function (a) { return d.names[a]; }).map(function (a) { return { acc: a, text: norm(a + '; ' + d.names[a]), mem: ((d.entries || {})[a] || '').split(' ') }; });
    });
    return PNLOAD;
  }
  function norm(s) { return plain(s).toLowerCase().replace(/&alpha;|\u03b1/g, 'alpha').replace(/&beta;|\u03b2/g, 'beta').replace(/&gamma;|\u03b3/g, 'gamma').replace(/[\u2010-\u2015\u2212]/g, '-'); }
  function recs() {
    if (searchRecs) return searchRecs;
    searchRecs = [];
    Object.keys(colById).forEach(function (id) { var c = colById[id]; searchRecs.push({ id: id, db: c.db, acc: c.acc, title: c.title, size: c.n, name: norm(c.title), text: norm(c.acc + ' ' + plain(c.title) + ' ' + (c.full ? plain(c.full) + ' ' : '') + c.sub) }); });
    DB.pdb.forEach(function (r) { searchRecs.push({ id: 'PDB|' + r[0], db: 'PDB', acc: r[0], title: r[1], size: 1, date: r[5], name: norm(r[1]), text: norm(r[0] + ' ' + (altId(r[0]) || '') + ' ' + plain(r[1]) + ' ' + (r[2] || '') + ' ' + orgNames(r).join(' ')) }); });
    return searchRecs;
  }
  function orgsOf(r) { return ((r && r[6]) || []).map(function (i) { return ORGS[i]; }).filter(Boolean); }
  function orgNames(r) { return orgsOf(r).map(function (o) { return o[0]; }); }
  function reEsc(t) { return t.replace(/[.*+?^${}()|[\]\\]/g, '\\$&'); }
  function whole(t) { return new RegExp('(^|[^a-z0-9])' + t + '($|[^a-z0-9])'); }
  /* a word without its plural ending; short names such as MscS keep their s */
  function single(w) {
    if (!/^[a-z-]{5,}$/.test(w) || /(ss|us|is)$/.test(w)) return w;
    return /ies$/.test(w) ? w.slice(0, -3) + 'y' : /(x|ch|sh|ss)es$/.test(w) ? w.slice(0, -2) : w.replace(/s$/, '');
  }
  function flex(w) {
    var s = single(w), plural = /^[a-z-]{4,}$/.test(s);
    if (plural && /[^aeiou]y$/.test(s)) return reEsc(s.slice(0, -1)).replace(/-/g, '[- ]?') + '(?:y|ies)';
    return reEsc(s).replace(/([a-z])-(?=[a-z])/g, '$1[- ]?') + (plural ? '(?:s|es)?' : '');
  }
  function phrase(t) { return t.split(' ').map(flex).join('[- ]'); }
  /* the query as clauses, each a list of alternatives (own: the words typed), and the words to leave out */
  function parseQuery(q) {
    var run = [], out = { pos: [], neg: [], words: [], also: [] }, m, re = /(-?)"([^"]+)"|(-?)(\S+)/g;
    if (!SYN) { SYN = {}; Object.keys(SYNS).forEach(function (k) { SYN[norm(k).split(' ').map(single).join(' ')] = SYNS[k].map(norm); }); }
    function flush() {
      for (var i = 0; i < run.length;) {
        for (var n = Math.min(4, run.length - i), hit = null; n > 0 && !hit; n--) hit = SYN[run.slice(i, i + n).map(single).join(' ')];
        n = hit ? n + 1 : 1;
        var c = { own: run.slice(i, i + n).map(function (w) { return whole(flex(w)); }), alt: (hit || []).map(function (a) { return whole(phrase(a)); }), tiny: run.slice(i, i + n).some(function (w) { return w.length < 3; }) };
        if (hit) out.also = out.also.concat(hit);
        out.pos.push(c); i += n;
      }
      run = [];
    }
    q = norm(q.replace(/</g, ' '));
    while ((m = re.exec(q))) {
      if (m[2]) { if (m[1]) out.neg.push(whole(reEsc(m[2]))); else { flush(); out.pos.push({ own: [whole(reEsc(m[2]))], alt: [], exact: 1 }); } continue; }
      var w = m[4].replace(/^[,;:!?(]+|[,;:!?)]+$/g, '');
      if (!w) continue;
      if (m[3]) out.neg.push(whole(flex(w))); else { run.push(w); out.words.push(w); }
    }
    flush();
    return out;
  }
  function hasAll(res, t) { for (var i = 0; i < res.length; i++) if (!res[i].test(t)) return false; return true; }
  function hasAny(res, t) { for (var i = 0; i < res.length; i++) if (res[i].test(t)) return true; return false; }
  function search(q, n, dbs, test) {
    var P = parseQuery(q), pos = P.pos, out = [], all = Math.pow(2, pos.length) - 1;
    out.total = 0; out.family = 0; out.also = [];
    if (pos.length > 30 || (!pos.length && !test)) return out;
    function mask(t, loose) { for (var k = 0, i = 0; i < pos.length; i++) if (!(loose && pos[i].exact) && (hasAll(pos[i].own, t) || hasAny(pos[i].alt, t))) k |= 1 << i; return k; }
    var R = recs(), qn = norm(q).trim(), same = pos.length ? new RegExp('^' + phrase(qn) + '$') : null, inTitle = pos.length ? whole(phrase(qn)) : null;
    /* short words (complex I, photosystem 2) mean little apart, so a group's name must then hold the whole phrase */
    var tight = pos.length > 1 && pos.some(function (c) { return c.tiny && !c.alt.length; });
    /* what each entry's groups say: {entry: [the clauses a group's name matches, ...]}; a group with a left-out word does not count */
    var fam = {};
    if (pos.length) R.forEach(function (r) {
      if (!GROUP_DBS[r.db] || !colById[r.id].parent && r.db !== 'Pfam' || (r.db === 'TCDB' && r.acc.split('.').length < 3) || hasAny(P.neg, r.name)) return;
      var nm = r.name.replace(/\([^()]*\bfamily\)/g, '');      /* Pfam's "7 transmembrane receptor (rhodopsin family)" is every GPCR */
      if (tight && !inTitle.test(nm)) return;
      var k = mask(nm, true); if (!k) return;
      members(colById[r.id]).forEach(function (m) { var f = fam[m] = fam[m] || []; if (f.indexOf(k) < 0) f.push(k); });
    });
    /* the same for the other names of an entry's proteins, and of the proteins that have a page */
    var prot = {}, page = {};
    if (pos.length) (PNAMES || []).forEach(function (p) {
      if (hasAny(P.neg, p.text) || (tight && !inTitle.test(p.text))) return;
      var k = mask(p.text, true); if (!k) return;
      page[p.acc] = k;
      p.mem.forEach(function (m) { (prot[m] = prot[m] || []).push(k); });
    });
    function some(ks, k) { return (ks || []).some(function (f) { return (f | k) === all; }); }
    R.forEach(function (r) {
      var isP = r.db === 'PDB', score = 0;
      if (test) { if (!isP || !test(byId[r.acc])) return; }
      else if (dbs && !dbs[r.db]) return;
      if (hasAny(P.neg, r.text)) return;
      if (pos.length) {
        var k = mask(r.text);
        if (k !== all) {
          if (some(isP ? prot[r.acc] : r.db === 'UniProt' && page[r.acc] ? [page[r.acc]] : null, k)) score = 1;
          else if (isP && some(fam[r.acc], k)) out.family++;
          else return;
        }
        else if (r.acc.toLowerCase() === qn || (isP && altId(r.acc) === qn)) score = 6;
        else if (same.test(r.name)) score = 5;
        else if (inTitle.test(r.name)) score = 4;
        else if (pos.every(function (c) { return hasAll(c.own, r.name); })) score = 3;
        else if (pos.every(function (c) { return hasAll(c.own, r.text); })) score = 2;
        else score = 1;      /* through a synonym, or another name of the protein (above) */
      }
      out.push([score, r]);
    });
    out.sort(function (a, b) { return (b[0] - a[0]) || (b[1].size - a[1].size) || String(b[1].date || '').localeCompare(String(a[1].date || '')); });
    var top = out.slice(0, n).map(function (x) { return x[1]; }); top.total = out.length; top.family = out.family; top.also = P.also; return top;
  }
  /* letters to change, add, drop or swap to get from a to b; more than max counts as max + 1 */
  function edits(a, b, max) {
    if (Math.abs(a.length - b.length) > max) return max + 1;
    var p2, p = [], c, i, j;
    for (j = 0; j <= b.length; j++) p[j] = j;
    for (i = 1; i <= a.length; i++) {
      c = [i];
      for (j = 1; j <= b.length; j++) {
        c[j] = Math.min(p[j] + 1, c[j - 1] + 1, p[j - 1] + (a[i - 1] === b[j - 1] ? 0 : 1));
        if (i > 1 && j > 1 && a[i - 1] === b[j - 2] && a[i - 2] === b[j - 1]) c[j] = Math.min(c[j], p2[j - 2] + 1);
      }
      p2 = p; p = c;
    }
    return p[b.length];
  }
  /* for a search that found nothing: the same search with unknown words swapped for the nearest word in the titles, or null */
  function didYouMean(q) {
    if (/"/.test(q)) return null;
    if (!VOCAB) { VOCAB = {}; recs().forEach(function (r) { (r.text.match(/[a-z][a-z0-9]{3,}/g) || []).forEach(function (w) { w = single(w); VOCAB[w] = (VOCAB[w] || 0) + 1; }); }); }
    var changed = false, words = Object.keys(VOCAB).filter(function (w) { return VOCAB[w] > 2; });
    var fixed = norm(q.replace(/</g, ' ')).trim().split(/\s+/).map(function (w0) {
      var w = single(w0);
      if (!/^[a-z]{4,}$/.test(w) || VOCAB[w]) return w0;
      var max = w.length > 7 ? 2 : 1, best = null, bs = 99;
      words.forEach(function (v) {
        var d = v.indexOf(w) === 0 ? 0.5 : edits(w, v, max);
        if (d <= max && (d < bs || (d === bs && VOCAB[v] > VOCAB[best]))) { bs = d; best = v; }
      });
      if (!best) return w0;
      changed = true; return best;
    }).join(' ');
    return changed && search(fixed, 1).total ? fixed : null;
  }
  function noMatch(q) {
    var s = didYouMean(q);
    return 'No matches. ' + (s ? 'Did you mean <a href="' + href('search/text') + '" data-fix="' + esc(s) + '">' + esc(s) + '</a>?' : 'Search uses whole words, so <code>lipo</code> will not match lipoprotein.');
  }
  /* a "did you mean" link runs the search in the box it came from */
  function wireFix(box, inp) { box.addEventListener('click', function (e) { var a = e.target.closest('a[data-fix]'); if (!a) return; e.preventDefault(); e.stopImmediatePropagation(); inp.value = a.getAttribute('data-fix'); inp.dispatchEvent(new Event('input')); inp.focus(); }); }
  function rowLink(r) {
    var isP = r.db === 'PDB';
    return '<a class="rowlink" href="' + refHref(r.db, r.acc) + '">' + imgTag(isP ? 'pdb100' : 'col100', isP ? r.acc : r.db + '/' + r.acc) +
      '<span><span class="t">' + ttl(isP ? pdbTitle(r.title, r.acc) : sentence(r.title)) + '</span><span class="k">' + esc(isP ? 'PDB ' + PID(r.acc) : (DBNAMES[r.db] || r.db) + ' · ' + r.acc) + '</span></span>' +
      '<span class="m">' + (isP ? esc(ago(r.date)) : num(r.size) + ' structures') + '</span></a>';
  }

  /* ---------- chrome ---------- */
  var NAV = [['search/text', 'Search'], ['about', 'About'], ['learn', 'Learn'], ['methods', 'Methods'], ['stats', 'Statistics'], ['status', 'Status'], ['data', 'Data'], ['api', 'API']];
  function chrome(active, main) {
    return '<header class="bar"><div class="wrap"><a class="logo" href="' + href('home') + '" aria-label="MemProtMD home"><img src="logo.svg" alt="MemProtMD"></a>' +
      '<nav class="nav" aria-label="Main">' + NAV.map(function (n) { return '<a href="' + href(n[0]) + '"' + (active === n[0] ? ' aria-current="page"' : '') + '>' + n[1] + '</a>'; }).join('') + '</nav>' +
      (active === 'home' || active === 'search/text' ? '' : '<div class="bar-search" id="qs"><input id="qs-input" type="search" placeholder="Search ' + num(DB.pdb.length) + ' structures" aria-label="Quick search" autocomplete="off"><div class="pop" id="qs-pop" hidden></div></div>') +
      '</div></header>' + (CFG.banner ? '<div class="draft"><div class="wrap">' + CFG.banner + '</div></div>' : '') +
      '<main class="wrap">' + main + '</main>' +
      '<footer class="foot"><div class="wrap"><div><h3>Reuse this work</h3><p>Except where indicated otherwise, data on this site is part of the MemProtMD database, by Thomas D. Newport, Mark S.P. Sansom and Phillip J. Stansfeld, licensed under ' + extA('https://creativecommons.org/licenses/by/4.0/', 'Creative Commons Attribution 4.0') + '.</p>' +
        '<p style="margin-top:.5rem">Data release <span class="mono">' + esc(String(DB.built || '').slice(0, 10)) + '</span>' + (DB.updated && DB.updated > DB.built ? ', updated <span class="mono">' + esc(String(DB.updated).slice(0, 10)) + '</span>' : '') + ' · ' + num(DB.pdb.length) + ' entries · <a href="' + href('methods') + '">Methods</a> · <a href="' + href('api') + '">API</a> · <a href="' + href('data') + '">Data files</a></p></div>' +
      '<div><h3>Cite</h3><p>Newport TD, Sansom MSP, Stansfeld PJ. The MemProtMD database. <i>Nucleic Acids Research</i> (2019). ' + extA('https://doi.org/10.1093/nar/gky1047', 'doi:10.1093/nar/gky1047') + '</p></div>' +
      '<div><h3>Get in touch</h3><p>' + extA('https://stansfeldlab.github.io/', 'Stansfeld Research Group') + '<br>' + extA('https://bsky.app/profile/pstansfeld.bsky.social', 'Bluesky: @pstansfeld.bsky.social') + '</p><p style="margin-top:.5rem">Supported by BBSRC, Wellcome and EPSRC.</p></div>' +
      '<div class="unis"><h3>Universities</h3><p>MemProtMD was developed at the University of Oxford and continues both there and at the University of Warwick.</p><div class="unilogos">' +
        '<a href="https://warwick.ac.uk/" target="_blank" rel="noopener"><img src="../images/2025/11/cropped-cropped-warwick-logo.jpg" alt="University of Warwick" width="200" height="75" loading="lazy"></a>' +
        '<a href="https://www.ox.ac.uk/" target="_blank" rel="noopener"><img src="oxford-logo.svg" alt="University of Oxford" width="160" height="49" loading="lazy"></a></div></div></div></footer>';
  }
  function show(active, main, title) {
    app.innerHTML = chrome(active, main); document.title = title ? title + ' · MemProtMD' : 'MemProtMD';
    var inp = document.getElementById('qs-input'), pop = document.getElementById('qs-pop');
    if (!inp) return;
    inp.addEventListener('input', function () {
      var q = inp.value.trim(), r = q ? search(q, 7) : [], au = q ? authorHits(q, 3) : [];
      pop.hidden = !q;
      pop.innerHTML = r.length || au.length ? au.map(authorRow).join('') + r.map(rowLink).join('') + '<a class="more" href="' + href('search/text') + '" data-q="' + esc(q) + '">All ' + num(r.total) + ' results</a>' : '<p class="small muted" style="padding:.75rem">' + noMatch(q) + '</p>';
    });
    inp.addEventListener('keydown', function (e) { if (e.key === 'Escape') { pop.hidden = true; } if (e.key === 'Enter' && inp.value.trim()) { pending = inp.value.trim(); location.hash = href('search/text'); } });
    wireFix(pop, inp);
    pop.addEventListener('click', function (e) { var a = e.target.closest('a[data-q]'); if (a) pending = a.getAttribute('data-q'); pop.hidden = true; });
  }
  var pending = '';

  /* ---------- home ---------- */
  /* [name, what it does, GitHub, paper: [authors as cited (two: 'X & Y', more: 'X et al.'), year, journal, DOI or '' when in preparation, title], logo file] */
  var TOOLS = [
    ['MemProtMD notebooks', 'Run the MemProtMD pipeline on your own structure in Google Colab.', 'https://github.com/pstansfeld/memprotmd', ['Stansfeld et al.', '2015', 'Structure', '10.1016/j.str.2015.05.006', 'MemProtMD: automated insertion of membrane protein structures into explicit lipid membranes'], 'memprotmd-notebooks.svg'],
    ['MemPrO', 'Orient a membrane protein in the bilayer, and build a coarse-grained system around it with Insane4MemPrO.', 'https://github.com/pstansfeld/MemPrO', ['Parrag & Stansfeld', '2026', 'J Chem Theory Comput', '10.1021/acs.jctc.5c01433', 'MemPrO: a predictive tool for membrane protein orientation'], 'mempro.svg'],
    ['MemPrOD', 'Predict how the bilayer deforms around a membrane protein.', 'https://github.com/pstansfeld/MemPrOD', ['Parrag et al.', '', 'in preparation', '', ''], 'memprod.svg'],
    ['CCD2MD', 'Set up molecular dynamics simulations from co-folded complexes.', 'https://github.com/pstansfeld/CCD2MD', ['Blow et al.', '2025', 'J Chem Inf Model', '10.1021/acs.jcim.5c02066', 'CCD2MD: a suite of packages for preparing co-folded outputs for molecular dynamics simulations'], 'ccd2md.svg'],
    ['CG2AT-lite', 'Convert coarse-grained systems back to atomistic detail.', 'https://github.com/pstansfeld/cg2at-lite', ['Vickery & Stansfeld', '2021', 'J Chem Theory Comput', '10.1021/acs.jctc.1c00295', 'CG2AT2: an enhanced fragment-based approach for serial multi-scale molecular dynamics simulations'], 'cg2at-lite.svg'],
    ['PyLipID', 'Analyse protein–lipid interactions in membrane protein simulations.', 'https://github.com/pstansfeld/PyLipID', ['Song et al.', '2022', 'J Chem Theory Comput', '10.1021/acs.jctc.1c00708', 'PyLipID: a Python package for analysis of protein–lipid interactions from molecular dynamics simulations'], 'pylipid.svg']
  ];
  var PAPERS = [
    ['The MemProtMD database: a resource for membrane-embedded protein structures and their lipid interactions', 'Newport TD, Sansom MSP, Stansfeld PJ', 'Nucleic Acids Res', '2019', '10.1093/nar/gky1047'],
    ['MemProtMD: automated insertion of membrane protein structures into explicit lipid membranes', 'Stansfeld PJ, Goose JE, Caffrey M, Carpenter EP, Parker JL, Newstead S, Sansom MSP', 'Structure', '2015', '10.1016/j.str.2015.05.006'],
    ['PDBe in 2027: integrating literature annotations, molecular dynamics data, and AI-ready access', 'Afonso MQL, Vollmar M, … Biggin PC, … Lynch CI, … Phan LX, … Stansfeld PJ, … Velankar S', 'Nucleic Acids Res', '2026', '10.1093/nar/gkag1151']
  ];
  function paperLine(p) { return '<li><a href="https://doi.org/' + p[4] + '" target="_blank" rel="noopener">' + esc(p[0]) + '</a><span>' + esc(p[1]) + ' · <i>' + esc(p[2]) + '</i> ' + p[3] + '</span></li>'; }
  function toolCite(c) {
    var t = esc(c[0]) + ' ' + (c[1] ? c[1] + ' ' : '') + (c[3] ? '<i>' + esc(c[2]) + '</i>' : esc(c[2]));
    return c[3] ? '<a href="https://doi.org/' + c[3] + '" target="_blank" rel="noopener" title="' + esc(c[4]) + '">' + t + '</a>' : '<span class="muted">' + t + '</span>';
  }
  /* Homepage classification marks. Each card's heading supplies the accessible name. */
  function classificationMark(key) {
    var art = {
      organism: '<g transform="rotate(-38 21 24)"><rect x="6" y="15" width="30" height="18" rx="9" fill="#cceee4" stroke="#137f69"/><path d="M36 24c10 1 4 12 12 13M9 17l-2-3m13 1v-4m9 5 2-4M13 33l-1 4m12-4v4" stroke="#137f69"/><path d="M13 25q3-8 7-2t8-1" stroke="#137f69"/></g>' +
        '<circle cx="39" cy="39" r="12" fill="#c9dafa" stroke="#2452a2"/><circle cx="41" cy="37" r="5" fill="#3973cd"/><path d="M32 39q1 5 6 7" stroke="#2452a2"/>',
      topology: '<path d="M4 18h48M4 38h48" stroke="#daa126" stroke-width="4" stroke-dasharray=".3 5"/><path d="M4 23h48v10H4z" fill="#f8d888" opacity=".5"/>' +
        '<path d="M5 9q7 0 7 7v22a8 8 0 0 0 16 0V17a8 8 0 0 1 16 0v21q0 8 7 8" stroke="#254f97" stroke-width="3"/>' +
        '<path d="M12 18v20m16-20v20m16-20v20" stroke="#306ac6" stroke-width="9"/><path d="M9 22l6-3m-6 11 6-3m-6 10 6-3m10-12 6-3m-6 11 6-3m-6 10 6-3m10-12 6-3m-6 11 6-3m-6 10 6-3" stroke="#a2c4fa"/>',
      ligand: '<path d="M5 25c4-6 10-3 14 4s11 10 17 6 10-5 14 0c0 9-12 16-23 16S6 42 5 25Z" fill="#bdd6fa" stroke="#2452a2"/>' +
        '<path d="M16 12l10-6 10 6v12l-10 6-10-6zm20 0 10-6m-10 18 8 4M16 12 8 8" stroke="#194381" stroke-width="3"/><circle cx="46" cy="6" r="4" fill="#c8003f"/><circle cx="8" cy="8" r="4" fill="#137f69"/><circle cx="26" cy="18" r="6" fill="#edb340"/>',
      mpm: '<path d="M28 22v8M10 36v-6h36v6M28 30v6" stroke="#3566af" stroke-width="3"/>' +
        '<circle cx="28" cy="14" r="11" fill="#2452a2"/><path d="M23 18v-8l5 5 5-5v8" stroke="#fff"/>' +
        '<rect x="3" y="36" width="14" height="15" rx="4" fill="#3c79c9"/><rect x="21" y="36" width="14" height="15" rx="4" fill="#16846c"/><rect x="39" y="36" width="14" height="15" rx="4" fill="#daa126"/><path d="M8 40v7m4-7v7m14-7v7m4-7v7m14-7v7m4-7v7" stroke="#fff"/>',
      TCDB: '<path d="M4 18h48M4 38h48" stroke="#daa126" stroke-width="4" stroke-dasharray=".3 5"/><path d="M3 23h50v10H3z" fill="#f8d888" opacity=".5"/>' +
        '<path d="M9 11q20 17 0 34h10q13-17 0-34z" fill="#3671c8" stroke="#2452a2"/><path d="M47 11Q27 28 47 45H37q-13-17 0-34z" fill="#219478" stroke="#13735e"/>' +
        '<path d="M28 40V6m-5 6 5-6 5 6" stroke="#c8003f" stroke-width="3"/><circle cx="28" cy="48" r="4" fill="#c8003f"/>',
      mpstruc: '<g fill="none" stroke-linecap="round"><path stroke="#0000dd" stroke-width="2" d="M4 5Q10 5 10 13M22 13C22 3 34 3 34 13M46 13Q46 5 52 5M10 43C10 54 22 54 22 43M34 43C34 54 46 54 46 43"/><path stroke="#ff0000" stroke-width="6" d="M10 13V43M22 13V43M34 13V43M46 13V43"/><path stroke="#0000ff" stroke-width="1.8" d="M3 15H53M3 41H53"/></g>'
    };
    return '<svg aria-hidden="true" focusable="false" width="48" height="48" viewBox="0 0 56 56" fill="none" stroke-width="2.2" stroke-linejoin="round" stroke-linecap="round" style="flex:none;background:#f2f6fc;border-radius:10px;padding:4px">' + art[key] + '</svg>';
  }
  function homeTools() {
    return '<section><div class="head-row"><h2>Run your own simulations</h2><a href="../research-tools.html">All the group\'s tools</a></div><div class="grid3 tools">' +
      TOOLS.map(function (t) {
        var mark = '<img class="tool-mark" src="../images/research-tools/' + t[4] + '" alt="" loading="lazy">';
        return '<div class="panel tool"><h3>' + extA(t[2], mark + esc(t[0])) + '</h3><p class="small muted">' + esc(t[1]) + '</p><p class="small links">' + toolCite(t[3]) + '</p></div>';
      }).join('') + '</div></section>';
  }
  function homePapers() {
    return '<section class="panel papers-wrap"><div class="stack"><div class="head-row" style="margin:0"><h2>Papers</h2><a href="../publications.html">All the group\'s publications</a></div><ul class="papers">' + PAPERS.map(paperLine).join('') + '</ul></div>' +
      '<figure class="mascot"><img src="mr-membrane-protein.svg" alt="Mr Membrane Protein, the MemProtMD mascot, standing in a lipid bilayer" loading="lazy" width="1932" height="1740"></figure></section>';
  }
  /* parts of the home page that need more data: the pipeline, What's new, and a finding from the statistics */
  /* the jobs still being simulated: an entry on the site with only its CCD2MD system is still one of them */
  function simJobs(s) { return (s.jobs || []).filter(function (j) { var id = canonId(j.id); return !byId[id] || PEND[id]; }); }
  function homeExtras() {
    getJSON('data/status.json').then(function (s) {
      var n = simJobs(s).length, el = document.getElementById('home-pipe'), el2 = document.getElementById('home-pipe2');
      if (!n || !el) return;
      el.firstChild.textContent = num(n); el.hidden = false;
      el2.textContent = num(n) + ' being simulated'; el2.hidden = false;
    }).catch(function () {});
    getJSON('news.json').then(function (items) {
      var el = document.getElementById('home-news'); if (!el) return;
      var rel = String(DB.built || '').slice(0, 10);
      el.innerHTML = '<h2>What\'s new</h2><ul class="news">' + items.slice(0, 4).map(newsItem).join('') + '</ul>' +
        (items.length > 4 ? '<p class="small"><a href="' + href('news') + '">All news</a></p>' : '') + (rel ? '<p class="small muted">Current data release: <span class="mono">' + esc(rel) + '</span>. ' + '<a href="' + href('api') + '">Releases</a></p>' : '');
    }).catch(function () { var el = document.getElementById('home-news'); if (el) el.remove(); });
    Promise.all([getJSON('data/residues/all.json').catch(function () { return null; }), getJSON('data/growth.json').catch(function () { return null; })]).then(function (res) {
      var el = document.getElementById('home-find'); if (!el) return;
      var slides = [findDepth(res[0]), findMethods(res[1]), findThick(), findContacts(res[0])].filter(Boolean);
      if (!slides.length) { el.remove(); return; }
      findCycle(el, slides);
    });
  }
  /* the membrane in a depth chart: the core band and the lipid phosphates, at the profiles' own half-thickness, and
     which side is which where the profiles are oriented (cytoplasmic, or periplasmic for outer-membrane proteins, at left) */
  function membraneMarks(d, X, top, bot, left, right) {
    var p = d.phos || 20;
    return '<rect class="band" x="' + X(-p) + '" y="' + top + '" width="' + (X(p) - X(-p)) + '" height="' + (bot - top) + '"/>' +
      '<line class="phos" x1="' + X(-p) + '" x2="' + X(-p) + '" y1="' + top + '" y2="' + bot + '"/><line class="phos" x1="' + X(p) + '" x2="' + X(p) + '" y1="' + top + '" y2="' + bot + '"/>' +
      (d.depth ? '<text class="xtick" x="' + left + '" y="' + (top + 9) + '">Inside</text><text class="xtick" x="' + right + '" y="' + (top + 9) + '" text-anchor="end">Outside</text>' : '');
  }
  /* "What the simulations show" on the home page: a few findings in turn, each a sentence and a small chart */
  var FW = 520, FH = 190;
  function findDepth(d) {
    if (!d) return null;
    var h = {}; d.groups.forEach(function (g) { Object.keys(g.h).forEach(function (aa) { h[aa] = g.h[aa]; }); });
    var show = [['TRP', 'Tryptophan', 's2'], ['LEU', 'Leucine', 's1'], ['LYS', 'Lysine', 's3']].filter(function (a) { return h[a[0]]; });
    if (show.length < 3) return null;
    var mid = d.bins.map(function (b) { return (b[0] + b[1]) / 2; });
    function peak(aa) { var v = h[aa], best = 0; v.forEach(function (x, i) { if (x > v[best]) best = i; }); return Math.round(Math.abs(mid[best])); }
    var L = 8, R = 8, T = 10, B = 28, x0 = d.bins[0][0], x1 = d.bins[d.bins.length - 1][1], ym = 0;
    show.forEach(function (a) { h[a[0]].forEach(function (v) { ym = Math.max(ym, v); }); }); ym *= 1.1;
    function X(z) { return L + (z - x0) / (x1 - x0) * (FW - L - R); }
    function Y(v) { return T + (1 - v / ym) * (FH - T - B); }
    var svg = '<svg class="find-chart" viewBox="0 0 ' + FW + ' ' + FH + '" role="img" aria-label="Where tryptophan, leucine and lysine sit across the membrane, from all simulations">' +
      membraneMarks(d, X, T, FH - B, X(x0) + 2, X(x1) - 2) +
      [-40, -20, 0, 20, 40].map(function (z) { return '<text class="xtick" x="' + X(z) + '" y="' + (FH - B + 14) + '" text-anchor="middle">' + (z < 0 ? '−' + (-z) : z) + '</text>'; }).join('') +
      '<text class="xtick" x="' + (FW - R) + '" y="' + (FH - 2) + '" text-anchor="end">Å from bilayer centre</text>' +
      show.map(function (a) { return '<path class="sline ' + a[2] + '" d="' + h[a[0]].map(function (v, i) { return (i ? 'L' : 'M') + X(mid[i]).toFixed(1) + ',' + Y(v).toFixed(1); }).join('') + '"><title>' + a[1] + '</title></path>'; }).join('') + '</svg>';
    function sides(aa) { var i = 0, o = 0; h[aa].forEach(function (v, k) { if (mid[k] < 0) i += v; else o += v; }); return o ? i / o : 0; }
    var lys = d.depth ? 'Leucine fills the hydrophobic core, and lysine is ' + sides('LYS').toFixed(1) + ' times as common on the inside (cytoplasmic) face as the outside, the positive-inside rule.'
      : 'Leucine fills the hydrophobic core, and lysine sits beyond the phosphates, about ' + peak('LYS') + ' Å out.';
    return { t: 'Amino acid depth in the bilayer', p: 'Across ' + num(d.depth ? d.depth.entries : DB.pdb.length) + ' simulations' + (d.depth ? ' whose cytoplasmic side is known' : '') + ', tryptophan gathers about ' + peak('TRP') + ' Å from the bilayer centre, just inside the lipid phosphates (dotted). ' + lys,
      body: svg + '<div class="hlegend">' + show.map(function (a) { return '<span class="key ' + a[2] + '"><i></i>' + a[1] + '</span>'; }).join('') + '</div>', more: [href('stats'), 'All twenty amino acids, and how often each touches lipid and water'] };
  }
  function findMethods(g) {
    var u = g && g.uniprot, per = u && u.per; if (!per || !per.xray || !per.em) return null;
    var y0 = g.years[0], n = per.xray.length, last = n - 1, cross = null, ym = 0;
    for (var i = 0; i < n; i++) { ym = Math.max(ym, per.xray[i], per.em[i]); if (cross == null && per.em[i] > per.xray[i] && per.em[i] >= 10) cross = i; }
    if (cross == null) return null;
    var full = last - 1, L = 8, R = 8, T = 10, B = 28; ym *= 1.1;
    function X(i) { return L + i / last * (FW - L - R); }
    function Y(v) { return T + (1 - v / ym) * (FH - T - B); }
    function line(v, c) { return '<path class="sline ' + c + '" d="' + v.map(function (x, i) { return (i ? 'L' : 'M') + X(i).toFixed(1) + ',' + Y(x).toFixed(1); }).join('') + '"/>'; }
    var ticks = []; for (var yr = Math.ceil(y0 / 10) * 10; yr <= y0 + last; yr += 10) ticks.push(yr);
    var svg = '<svg class="find-chart" viewBox="0 0 ' + FW + ' ' + FH + '" role="img" aria-label="New membrane proteins each year, by X-ray crystallography and cryo-EM">' +
      '<line class="axis" x1="' + L + '" x2="' + (FW - R) + '" y1="' + (FH - B) + '" y2="' + (FH - B) + '"/>' +
      ticks.map(function (yr) { return '<text class="xtick" x="' + X(yr - y0) + '" y="' + (FH - B + 14) + '" text-anchor="middle">' + yr + '</text>'; }).join('') +
      '<rect class="partial" x="' + X(full) + '" y="' + T + '" width="' + (X(last) - X(full)) + '" height="' + (FH - T - B) + '"><title>' + (y0 + last) + ' so far</title></rect>' +
      line(per.xray, 's1') + line(per.em, 's2') + '</svg>';
    return { t: 'Cryo-EM and X-ray structures', p: 'Cryo-EM overtook X-ray crystallography as the main source of new membrane proteins in ' + (y0 + cross) + '. In ' + (y0 + full) + ' it gave ' + num(per.em[full]) + ' of the ' + num(per.all[full]) + ' proteins seen for the first time, and X-ray ' + num(per.xray[full]) + '.',
      body: svg + '<div class="hlegend"><span class="key s1"><i></i>X-ray</span><span class="key s2"><i></i>Cryo-EM</span><span class="key"><span class="sw-partial"></span>' + (y0 + last) + ' so far</span></div>', more: [href('stats'), 'How the database has grown'] };
  }
  function findThick() {
    var v = DB.pdb.map(function (r) { return r[7] && +r[7][0]; }).filter(function (x) { return x > 15 && x < 50; });
    if (v.length < 100) return null;
    v.sort(function (a, b) { return a - b; });
    var med = v[v.length >> 1], lo = 20, hi = 46, bins = []; for (var b = lo; b < hi; b++) bins.push(0);
    v.forEach(function (x) { var k = Math.floor(x) - lo; if (k >= 0 && k < bins.length) bins[k]++; });
    function famMed(k) {
      var h = DB.thick && DB.thick[k]; if (!h) return null;
      var z = Object.keys(h).map(Number).sort(function (a, b) { return a - b; }), n = 0, t = 0; z.forEach(function (x) { n += h[String(x)] || h[x.toFixed(1)] || 0; });
      if (n < 30) return null;
      for (var i = 0; i < z.length; i++) { t += h[String(z[i])] || h[z[i].toFixed(1)] || 0; if (t >= n / 2) return z[i]; }
      return null;
    }
    var bb = famMed('beta_barrel'), gp = famMed('gpcrs');
    var L = 8, R = 8, T = 10, B = 28, ym = Math.max.apply(null, bins) * 1.1, bw = (FW - L - R) / bins.length;
    function X(x) { return L + (x - lo) / (hi - lo) * (FW - L - R); }
    var svg = '<svg class="find-chart" viewBox="0 0 ' + FW + ' ' + FH + '" role="img" aria-label="How thick the bilayer is next to each protein">' +
      bins.map(function (c, i) { var h = c / ym * (FH - T - B); return '<rect class="fbar" x="' + (L + i * bw + 1).toFixed(1) + '" y="' + (FH - B - h).toFixed(1) + '" width="' + (bw - 2).toFixed(1) + '" height="' + h.toFixed(1) + '"><title>' + (lo + i) + '–' + (lo + i + 1) + ' Å: ' + num(c) + '</title></rect>'; }).join('') +
      '<line class="phos" x1="' + X(med) + '" x2="' + X(med) + '" y1="' + T + '" y2="' + (FH - B) + '"/>' +
      [20, 25, 30, 35, 40, 45].map(function (z) { return '<text class="xtick" x="' + X(z) + '" y="' + (FH - B + 14) + '" text-anchor="middle">' + z + '</text>'; }).join('') +
      '<text class="xtick" x="' + (FW - R) + '" y="' + (FH - 2) + '" text-anchor="end">bilayer thickness next to the protein, Å</text></svg>';
    return { t: 'Bilayer thickness', p: 'Next to the protein, the bilayer is typically ' + med.toFixed(1) + ' Å thick (dotted)' + (bb && gp ? '. β-barrel proteins thin it to about ' + bb + ' Å, while GPCRs hold it at about ' + gp + ' Å.' : ', and each protein thins or thickens it to fit.'),
      body: svg, more: [href('methods'), 'How the thickness is measured'] };
  }
  function findContacts(d) {
    var o = d && d.overview; if (!o || !o.rows || !o.cols) return null;
    var order = ['Tail', 'Head', 'Solvent'], rows = order.map(function (k) { return o.rows.filter(function (r) { return r.label === k; })[0]; });
    if (rows.some(function (r) { return !r; })) return null;
    var names = { Tail: 'Lipid tails', Head: 'Head groups', Solvent: 'Water' }, L = 86, R = 4, T = 6, cw = (FW - L - R) / o.cols.length, ch = 34;
    var H = T + ch * 3 + 24;
    var svg = '<svg class="find-chart" viewBox="0 0 ' + FW + ' ' + H + '" role="img" aria-label="Which amino acids touch lipid tails, head groups and water">' +
      rows.map(function (r, ri) {
        return '<text class="xtick" x="' + (L - 6) + '" y="' + (T + ri * ch + ch / 2 + 4) + '" text-anchor="end">' + names[order[ri]] + '</text>' + r.v.map(function (v, ci) {
          var a = Math.max(0, Math.min(1, v / 100));
          return '<rect class="fcell" x="' + (L + ci * cw + 1).toFixed(1) + '" y="' + (T + ri * ch + 1) + '" width="' + (cw - 2).toFixed(1) + '" height="' + (ch - 2) + '" style="fill-opacity:' + (0.06 + 0.94 * a).toFixed(2) + '"><title>' + o.cols[ci] + ', ' + names[order[ri]].toLowerCase() + ': ' + v + '</title></rect>';
        }).join('');
      }).join('') +
      o.cols.map(function (c, ci) { return '<text class="xtick" x="' + (L + ci * cw + cw / 2).toFixed(1) + '" y="' + (T + ch * 3 + 15) + '" text-anchor="middle">' + (AA1[c] || c) + '</text>'; }).join('') + '</svg>';
    function cap(t) { return t.charAt(0).toUpperCase() + t.slice(1); }
    function top(r) { var b = 0; r.v.forEach(function (v, i) { if (v > r.v[b]) b = i; }); return o.cols[b]; }
    var nm = { ALA: 'alanine', ARG: 'arginine', ASN: 'asparagine', ASP: 'aspartate', CYS: 'cysteine', GLN: 'glutamine', GLU: 'glutamate', GLY: 'glycine', HIS: 'histidine', ILE: 'isoleucine', LEU: 'leucine', LYS: 'lysine', MET: 'methionine', PHE: 'phenylalanine', PRO: 'proline', SER: 'serine', THR: 'threonine', TRP: 'tryptophan', TYR: 'tyrosine', VAL: 'valine' };
    var tt = nm[top(rows[0])] || top(rows[0]), th = nm[top(rows[1])] || top(rows[1]), tw = nm[top(rows[2])] || top(rows[2]);
    var lead = tt === th ? cap(tt) + ' leads in both the tails and the head groups, and ' + tw + ' in the water.' : cap(tt) + ' leads in the tails, ' + th + ' at the head groups and ' + tw + ' in the water.';
    return { t: 'Amino acid contacts with lipid and water', p: 'How often each amino acid meets lipid tails, head groups and water, darker for more. ' + lead,
      body: svg, more: [href('stats'), 'Contacts with each part of the lipid'] };
  }
  function findCycle(el, slides) {
    var i = 0, timer = null, still = window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches, held = false;
    el.innerHTML = '<div class="find-head"><h2>What the simulations show</h2>' + (slides.length > 1 ? '<div class="find-nav"><button type="button" class="btn ghost" data-f="-1" aria-label="Previous finding">‹</button>' +
      slides.map(function (s, k) { return '<button type="button" class="find-dot" data-k="' + k + '" aria-label="' + esc(s.t) + '"></button>'; }).join('') + '<button type="button" class="btn ghost" data-f="1" aria-label="Next finding">›</button></div>' : '') + '</div>' +
      '<div class="find-slide" aria-live="polite"></div>';
    var box = el.querySelector('.find-slide');
    function draw(k) {
      i = (k + slides.length) % slides.length; var s = slides[i];
      box.innerHTML = '<h3 class="find-t">' + esc(s.t) + '</h3><p class="small">' + s.p + '</p>' + s.body + '<p class="small"><a href="' + s.more[0] + '">' + s.more[1] + '</a></p>';
      each('.find-dot', function (d) { d.setAttribute('aria-current', +d.getAttribute('data-k') === i ? 'true' : 'false'); });
    }
    function run() { clearInterval(timer); if (!still && slides.length > 1) timer = setInterval(function () { if (!held && document.getElementById('home-find') === el && !document.hidden) draw(i + 1); else if (!document.body.contains(el)) clearInterval(timer); }, 9000); }
    el.addEventListener('mouseenter', function () { held = true; }); el.addEventListener('mouseleave', function () { held = false; });
    el.addEventListener('focusin', function () { held = true; }); el.addEventListener('focusout', function () { held = false; });
    el.addEventListener('click', function (ev) {
      var b = ev.target.closest('[data-f],[data-k]'); if (!b) return;
      draw(b.hasAttribute('data-f') ? i + +b.getAttribute('data-f') : +b.getAttribute('data-k')); run();
    });
    draw(0); run();
  }
  function pageHome() {
    var latest = DB.pdb.slice().sort(function (a, b) { return String(b[5] || '').localeCompare(String(a[5] || '')); }).slice(0, 8);
    var tiles = [['gpcrs', '5t1a', 'G protein-coupled receptors'], ['ion_channels', '1k4c', 'Ion channels'], ['beta_barrel', '4kr4', 'β-barrel proteins'], ['aquaporins', '5i32', 'Aquaporins'], ['abc_transporter', '4q4h', 'ABC transporters'], ['ligand_gated_ion_channels', '5tio', 'Ligand-gated ion channels']];
    var roots = [['organism', 'organism', 'Organisms', 'By the source species of the membrane chains'],
      ['topology', 'topology', 'Membrane topology', 'By the number of transmembrane helices or β-strands'], ['ligand', 'ligand', 'Bound ligands', 'Structures sharing a ligand, lipid, detergent or ion'],
      ['mpm', 'membrane_proteins', 'MemProtMD groups', 'Fold and family groups assigned from the simulations'], ['TCDB', 'TCDB', 'Transporter Classification Database', 'Channels, carriers and pumps by transport mechanism'], ['mpstruc', 'mpstruc', 'mpstruc', 'Membrane proteins of known structure, curated by family']];
    /* an entry picked at random, with an image, beside the introduction on wide screens; it can open in 3D in place */
    var pool = DB.pdb.filter(function (r) { return !NOT[r[0]]; }), nw = pool.length ? pool[Math.floor(Math.random() * pool.length)] : null;
    var card = nw ? '<aside class="hero-new" aria-label="A structure from the database"><div class="well herowell" id="mol-host" data-compact="1"><a class="hero-img" href="' + refHref('PDB', nw[0]) + '">' + imgTag('pdbhero', nw[0], '', 'PDB ' + nw[0] + ' in its simulated bilayer') + '</a>' +
      '<button type="button" class="btn mol-open" id="mol-open"><svg viewBox="0 0 20 20" aria-hidden="true"><path d="M10 2 17 6v8l-7 4-7-4V6z M10 2v8m0 0 7-4m-7 4-7-4m7 4v8" fill="none" stroke="currentColor" stroke-width="1.5" stroke-linejoin="round"/></svg>3D view</button></div><a class="t" href="' + refHref('PDB', nw[0]) + '">' + ttl(pdbTitle(nw[1], nw[0])) + '</a><span class="k">PDB ' + esc(PID(nw[0])) + (nw[5] ? ' · released ' + esc(fmtDate(nw[5])) : '') + '</span><div id="mol-ctrl"></div></aside>' : '';
    var h = '<div class="stack-lg"><section class="hero"><div class="hero-main stack"><img class="hero-mark" src="../images/research-tools/memprotmd-wordmark.svg" alt="MemProtMD"><h1>Membrane proteins, simulated in their lipid bilayer</h1>' +
      '<p class="lede">Membrane protein structures from the Protein Data Bank, inserted into lipid bilayers. Browse the analysis, or download the files to run your own coarse-grained and atomistic simulations.</p>' +
      '<div class="find"><input class="field big" id="home-q" type="search" placeholder="Search by protein, family or PDB code, for example LeuT or 1a0s" aria-label="Search MemProtMD" autocomplete="off"><div class="rowlist" id="home-res" style="margin-top:.5rem"></div></div>' +
      '<div class="figures"><a class="fig-link" href="' + href('search/text') + '?all=1"><b>' + num(DB.pdb.length) + '</b><span>entries</span></a><a class="fig-link" href="' + href('search/text') + '?s=sim" title="Entries with a full MemProtMD simulation; the others have a static CCD2MD system so far"><b>' + num(DB.pdb.filter(function (r) { return !PEND[r[0]]; }).length) + '</b><span>full simulations</span></a><a class="fig-link" id="home-prot" href="' + refHref('UniProt', 'UniProt') + '" hidden><b></b><span>distinct proteins</span></a><a class="fig-link" href="' + refHref('PDB', latest[0][0]) + '" title="' + esc(pdbTitle(latest[0][1], latest[0][0]) + ' (PDB ' + PID(latest[0][0]) + ')') + '"><b>' + esc(fmtDate(latest[0][5])) + '</b><span>most recent structure</span></a><a id="home-pipe" class="fig-link" href="' + href('status') + '" hidden><b></b><span>in the pipeline now</span></a></div>' +
      '<p class="small muted">The original MemProtMD site, at the University of Oxford: ' + extA('https://memprotmd.bioch.ox.ac.uk/', 'memprotmd.bioch.ox.ac.uk<span class="xa" aria-hidden="true">↗</span>') + '</p></div>' + card + '</section>' +
      '<section><div class="head-row"><h2>Browse by family</h2><a href="' + refHref('mpm', 'membrane_proteins') + '">All MemProtMD groups</a></div><div class="tiles">' + tiles.map(function (t) {
        var c = colById['mpm|' + t[0]];
        return '<a class="tile" href="' + refHref('mpm', t[0]) + '"><div class="well">' + imgTag('pdbtile', canonId(t[1]), '', 'PDB ' + PID(t[1])) + '</div><span class="t">' + t[2] + '</span><span class="k">' + (c ? num(c.n) + ' structures' : '') + '</span></a>';
      }).join('') + '</div></section>' +
      '<section class="grid2 home-pair"><div class="panel stack" id="home-news"><h2>What\'s new</h2><p class="small muted">Loading…</p></div><div class="panel stack" id="home-find"><h2>What the simulations show</h2><p class="small muted">Loading…</p></div></section>' +
      '<section><div class="head-row"><h2>Latest entries</h2><a id="home-pipe2" href="' + href('status') + '" hidden></a></div><div class="panel"><div class="grid2">' + [latest.slice(0, 4), latest.slice(4)].map(function (g) { return '<div class="rowlist">' + g.map(function (r) { return rowLink({ db: 'PDB', acc: r[0], title: r[1], date: r[5] }); }).join('') + '</div>'; }).join('') + '</div></div></section>' +
      '<section><div class="head-row"><h2>Browse by classification</h2></div><div class="grid3">' + roots.map(function (r) {
        var c = colById[r[0] + '|' + r[1]];
        return c ? '<a class="panel" style="display:flex;flex-direction:column;text-decoration:none;color:inherit" href="' + refHref(r[0], r[1]) + '"><h3 style="display:flex;align-items:center;gap:.8rem">' + classificationMark(r[0]) + '<span>' + r[2] + '</span></h3><p class="small muted">' + r[3] + '</p><p class="small" style="margin-top:auto;padding-top:.5rem"><span class="tag">' + num(c.n) + ' structures</span></p></a>' : '';
      }).join('') + '</div></section>' + homeTools() + homePapers() + '</div>';
    show('home', h);
    homeExtras();
    if (nw) {
      if (molMount.pdb !== nw[0]) { molMount.pdb = nw[0]; molMount.lipids = molMount.chains = null; }
      molMount(nw[0], simBase(nw[0]));
    }
    var q = document.getElementById('home-q');
    getJSON('data/growth.json').then(function (g) { var el = document.getElementById('home-prot'); if (el && g.uniprot && g.uniprot.total) { el.firstChild.textContent = num(g.uniprot.total); el.hidden = false; } }).catch(function () {});
    wireFix(document.getElementById('home-res'), q);
    q.addEventListener('input', function () {
      var v = q.value.trim(), r = v ? search(v, 8) : [];
      var au = v ? authorHits(v, 3) : []; document.getElementById('home-res').innerHTML = !v ? '' : r.length || au.length ? au.map(authorRow).join('') + r.map(rowLink).join('') + (r.total > r.length ? '<p class="small" style="padding-top:.6rem"><a href="' + href('search/text') + '" id="home-all">All ' + num(r.total) + ' results</a></p>' : '') : '<p class="small muted">' + noMatch(v) + '</p>';
      var a = document.getElementById('home-all'); if (a) a.addEventListener('click', function () { pending = v; });
    });
  }

  /* ---------- search ---------- */
  var SOURCES = [['PDB', 'PDB structures'], ['mpm', 'MemProtMD groups'], ['TCDB', 'TCDB'], ['mpstruc', 'mpstruc'], ['Pfam', 'Pfam'], ['UniProt', 'Proteins'], ['organism', 'Organisms'], ['topology', 'Topology'], ['ligand', 'Ligands']];
  var METHODS = [['xray', 'X-ray'], ['em', 'Cryo-EM'], ['nmr', 'NMR'], ['other', 'Other']];
  var RES = [2, 2.5, 3, 3.5, 4];
  function mgroup(m) { m = String(m || ''); return /X-RAY/.test(m) ? 'xray' : /ELECTRON MICROSCOPY/.test(m) ? 'em' : /NMR/.test(m) ? 'nmr' : 'other'; }
  function qsParse(t) { var o = {}; String(t || '').split('&').forEach(function (kv) { if (!kv) return; var i = kv.indexOf('='); try { o[decodeURIComponent(i < 0 ? kv : kv.slice(0, i))] = i < 0 ? '' : decodeURIComponent(kv.slice(i + 1).replace(/\+/g, ' ')); } catch (e) {} }); return o; }
  function qsBuild(o) { return Object.keys(o).filter(function (k) { return o[k] !== '' && o[k] != null; }).map(function (k) { return encodeURIComponent(k) + '=' + encodeURIComponent(o[k]).replace(/%2C/g, ',').replace(/%7C/g, '|'); }).join('&'); }
  /* from-to filters: [key in the address, label, unit, the entry's value (null: not known), whole numbers (both ends count)].
     Written lo:hi in the address, either end may be missing; measured values run from lo to under hi, as the histograms' bins do */
  var RANGES = [
    ['rr', 'Resolution range', 'Å', function (r) { return r[4] > 0 ? r[4] : null; }, 0],
    ['dt', 'Thickness change', 'Å', function (r) { return r[7] ? r[7][1] : null; }, 0],
    ['th', 'Thickness', 'Å', function (r) { return r[7] ? r[7][0] : null; }, 0],
    ['tm', 'TM helices', '', function (r) { return r[7] && !r[7][3] ? r[7][2] : null; }, 1]];
  function spanOf(t) {
    var m = String(t || '').match(/^(-?\d*\.?\d*):(-?\d*\.?\d*)$/); if (!m) return null;
    var lo = m[1] === '' ? NaN : +m[1], hi = m[2] === '' ? NaN : +m[2];
    return isNaN(lo) && isNaN(hi) ? null : [isNaN(lo) ? null : lo, isNaN(hi) ? null : hi];
  }
  function spanText(x, t) {
    var v = spanOf(t), u = x[2] ? ' ' + x[2] : ''; if (!v) return '';
    function n(a) { return String(a).replace('-', '\u2212'); }
    return x[1] + ' ' + (x[4] && v[0] === v[1] ? n(v[0]) : v[1] == null ? n(v[0]) + u + ' or more' : (v[0] == null ? '' : n(v[0]) + ' to ') + (x[4] ? (v[0] == null ? 'up to ' : '') : 'under ') + n(v[1]) + u);
  }
  function filterTest(F) {
    if (!(F.m.length || F.r || F.y0 || F.y1 || F.f || F.o || F.d.length || F.x || F.s || F.l || F.p || F.c || F.a || F.b || RANGES.some(function (x) { return F[x[0]]; }))) return null;
    var rg = RANGES.map(function (x) { return [x, spanOf(F[x[0]])]; }).filter(function (x) { return x[1]; });
    var md = DB.mddb || {};
    var oq = (F.o || '').trim().toLowerCase();
    var fam = null; if (F.f && colById[F.f]) { fam = {}; members(colById[F.f]).forEach(function (x) { fam[x] = 1; }); }
    return function (row) {
      if (!row) return false;
      if (F.m.length && F.m.indexOf(mgroup(row[3])) < 0) return false;
      if (F.x && !md[row[0]]) return false;
      if (F.s === 'sim' && PEND[row[0]]) return false;
      if (F.s === 'static' && !PEND[row[0]] && !HAS.both[row[0]]) return false;
      if (F.s === 'both' && !HAS.both[row[0]]) return false;
      if (F.l && !(HAS.lip[row[0]] && (F.l === 'any' || HAS.lip[row[0]] === F.l))) return false;
      if (F.c && HAS.shape[row[0]] !== F.c) return false;
      if (F.p && !(F.p === 'plug' ? HAS.plug[row[0]] : F.p === 'dry' ? HAS.dry[row[0]] : HAS.pore[row[0]] && (F.p === 'any' || HAS.pore[row[0]] === F.p))) return false;
      if (F.r && !(row[4] > 0 && row[4] <= F.r)) return false;
      if (F.b && !(row[7] && row[7][2] != null && row[7][3])) return false;
      for (var i = 0; i < rg.length; i++) {
        var v = rg[i][0][3](row), lo = rg[i][1][0], hi = rg[i][1][1];
        if (v == null || (lo != null && v < lo) || (hi != null && (rg[i][0][4] ? v > hi : v >= hi))) return false;
      }
      var y = +String(row[5] || '').slice(0, 4);
      if (F.y0 && !(y >= F.y0)) return false;
      if (F.y1 && !(y <= F.y1)) return false;
      if (oq || F.d.length) {
        var os = orgsOf(row);
        if (oq && !os.some(function (o) { return o[0].toLowerCase().indexOf(oq) >= 0; })) return false;
        if (F.d.length && !os.some(function (o) { return F.d.indexOf(o[1]) >= 0; })) return false;
      }
      return !fam || !!fam[row[0]];
    };
  }
  function famOptions(sel) {
    var all = Object.keys(colById).map(function (k) { return colById[k]; });
    function opt(c, label) { var v = c.db + '|' + c.acc; return '<option value="' + esc(v) + '"' + (v === sel ? ' selected' : '') + '>' + esc(label) + ' (' + num(c.n) + ')</option>'; }
    var mpm = all.filter(function (c) { return c.db === 'mpm' && c.acc !== 'membrane_proteins'; }).sort(function (a, b) { return b.n - a.n; });
    var mps = all.filter(function (c) { var pa = c.parent && colById[c.parent]; return c.db === 'mpstruc' && pa && pa.parent === 'mpstruc|mpstruc'; }).sort(function (a, b) { return plain(a.title).localeCompare(plain(b.title)); });
    var tc = all.filter(function (c) { return c.db === 'TCDB' && /^\d\.[A-Z]$/.test(c.acc); }).sort(function (a, b) { return a.acc.localeCompare(b.acc); });
    var cs = colById[sel], listed = cs && (mpm.indexOf(cs) >= 0 || mps.indexOf(cs) >= 0 || tc.indexOf(cs) >= 0);
    return '<option value="">Any family</option>' + (cs && !listed ? '<optgroup label="' + esc(DBNAMES[cs.db] || cs.db) + '">' + opt(cs, plain(cs.title)) + '</optgroup>' : '') +
      '<optgroup label="MemProtMD">' + mpm.map(function (c) { return opt(c, plain(c.title)); }).join('') + '</optgroup>' +
      '<optgroup label="mpstruc">' + mps.map(function (c) { return opt(c, sentence(plain(c.title))); }).join('') + '</optgroup>' +
      '<optgroup label="TCDB">' + tc.map(function (c) { return opt(c, c.acc + ' ' + plain(c.title)); }).join('') + '</optgroup>';
  }
  /* data/snapshot/filters.json (snapshot.py): simulated entries that also have a CCD2MD system, entries built in
     physiological lipids (by membrane), permeation paths, and entries built in a curved membrane or in two */
  var HAS = { both: {}, pore: {}, plug: {}, dry: {}, lip: {}, shape: {}, n: null };
  function loadHas() {
    if (!HAS.p) HAS.p = Promise.all([getJSON('data/snapshot/filters.json'), getJSON('data/lumens/filters.json').catch(function () { return null; })]).then(function (both) {
      var d = both[0], every = both[1];
      if (every) d.pore = every.pore;
      HAS.n = { sim: DB.pdb.length - Object.keys(PEND).length, both: 0, any: 0, lipany: 0 };
      (d.both || []).forEach(function (k) { if (byId[k] && !PEND[k]) { HAS.both[k] = 1; HAS.n.both++; } });
      Object.keys(d.pore || {}).forEach(function (w) { HAS.n[w] = 0; d.pore[w].forEach(function (k) { if (byId[k] && (every || PEND[k])) { HAS.pore[k] = w; HAS.n[w]++; HAS.n.any++; } }); });
      HAS.n.dry = 0; (every && every.dry || []).forEach(function (k) { if (byId[k]) { HAS.dry[k] = 1; HAS.n.dry++; } });
      HAS.n.plug = 0; (every ? every.plug : []).forEach(function (k) { if (byId[k]) { HAS.plug[k] = 1; HAS.n.plug++; } });
      Object.keys(d.lipids || {}).forEach(function (w) { HAS.n[w] = 0; d.lipids[w].forEach(function (k) { if (byId[k]) { HAS.lip[k] = w; HAS.n[w]++; HAS.n.lipany++; } }); });
      Object.keys(d.shape || {}).forEach(function (w) { HAS.n[w] = 0; d.shape[w].forEach(function (k) { if (byId[k]) { HAS.shape[k] = w; HAS.n[w]++; } }); });
      HAS.n['static'] = Object.keys(PEND).length + HAS.n.both;
    }).catch(function () {});
    return HAS.p;
  }
  var SHAPES = [['curved', 'Curved membrane'], ['double', 'Two membranes']];
  var MEMB = [['sim', 'Simulated'], ['static', 'Static model (CCD2MD)'], ['both', 'Both']], LIPS = [['any', 'Physiological'], ['gram_negative_outer', 'Gram-negative outer membrane'], ['gram_negative_inner', 'Gram-negative inner membrane']], PATHS = [['any', 'Any'], ['wide', 'Wide enough for water'], ['closed', 'Closed'], ['dry', 'Hydrophobic gate'], ['plug', 'Lipid plug']];
  function pageSearch() {
    var on = {}, shown = 30; SOURCES.forEach(function (s) { on[s[0]] = true; });
    var Q = qsParse(route.query), years = [];
    DB.pdb.forEach(function (r) { var y = +String(r[5] || '').slice(0, 4); if (y && years.indexOf(y) < 0) years.push(y); }); years.sort();
    var F = { m: (Q.m || '').split(',').filter(function (x) { return METHODS.some(function (m) { return m[0] === x; }); }), r: +Q.r || 0, y0: +Q.y0 || 0, y1: +Q.y1 || 0, f: Q.f && colById[Q.f] ? Q.f : '',
      o: Q.o || '', d: (Q.d || '').split(',').filter(function (x) { return DOMAINS.some(function (d) { return d[0] === x; }); }), x: Q.x === '1' ? 1 : 0, s: MEMB.some(function (x) { return x[0] === Q.s; }) ? Q.s : '', p: PATHS.some(function (x) { return x[0] === Q.p; }) ? Q.p : '', l: LIPS.some(function (x) { return x[0] === Q.l; }) ? Q.l : '', c: SHAPES.some(function (x) { return x[0] === Q.c; }) ? Q.c : '', a: Q.all === '1' ? 1 : 0, b: Q.b === '1' ? 1 : 0 };
    RANGES.forEach(function (x) { F[x[0]] = spanOf(Q[x[0]]) ? Q[x[0]] : ''; });
    var nMd = Object.keys(DB.mddb || {}).length;
    if (pending) { Q.q = pending; pending = ''; }
    var folded = fromBar; fromBar = false;
    function yopts(sel, blank) { return '<option value="">' + blank + '</option>' + years.map(function (y) { return '<option' + (y === sel ? ' selected' : '') + '>' + y + '</option>'; }).join(''); }
    var active = F.m.length || F.r || F.y0 || F.y1 || F.f || F.o || F.d.length || F.x || F.s || F.l || F.p || F.c || F.a || F.b || RANGES.some(function (x) { return F[x[0]]; });
    show('search/text', '<div class="stack"><div class="pagehead"><h1>Search integral membrane proteins</h1><p class="muted" style="max-width:44rem">' + num(DB.pdb.length) + ' structures, each set in a lipid bilayer. Look them up by protein, family, organism, author or PDB code, or <a href="' + href('search/sequence') + '">by sequence</a>, then filter by membrane, lipids or permeation path.</p></div>' +
      '<input class="field big" id="ts-q" type="search" placeholder="Protein, family, process or PDB code" aria-label="Search term" autocomplete="off">' +
      '<div class="chips" id="ts-src" role="group" aria-label="Sources">' + SOURCES.map(function (s) { return '<button class="chip" type="button" aria-pressed="true" data-db="' + s[0] + '">' + s[1] + '</button>'; }).join('') + '</div>' +
      '<details class="filters"' + (active && !folded ? ' open' : '') + '><summary>Filter structures <span class="muted" id="f-sum"></span></summary><div class="fbody">' +
        '<div class="frow"><span class="eyebrow">Membrane</span><div class="chips" role="group" aria-label="How the membrane was modelled">' + MEMB.map(function (x) { return '<button class="chip" type="button" data-s="' + x[0] + '" aria-pressed="' + (F.s === x[0]) + '">' + x[1] + '</button>'; }).join('') + '</div></div>' +
        '<div class="frow" id="f-shape"' + (F.c ? '' : ' hidden') + '><span class="eyebrow">Shape</span><div class="chips" role="group" aria-label="Shape of the membrane">' + SHAPES.map(function (x) { return '<button class="chip" type="button" data-c="' + x[0] + '" aria-pressed="' + (F.c === x[0]) + '">' + x[1] + '</button>'; }).join('') + '</div></div>' +
        '<div class="frow"><span class="eyebrow">Lipids</span><div class="chips" role="group" aria-label="Lipid composition">' + LIPS.map(function (x) { return '<button class="chip" type="button" data-l="' + x[0] + '" aria-pressed="' + (F.l === x[0]) + '">' + x[1] + '</button>'; }).join('') + '</div></div>' +
        '<div class="frow"><span class="eyebrow">Permeation path</span><div class="chips" role="group" aria-label="Permeation path">' + PATHS.map(function (x) { return '<button class="chip" type="button" data-p="' + x[0] + '" aria-pressed="' + (F.p === x[0]) + '">' + x[1] + '</button>'; }).join('') + '</div></div>' +
        '<div class="frow"><span class="eyebrow">Method</span><div class="chips" role="group" aria-label="Experimental method">' + METHODS.map(function (m) { return '<button class="chip" type="button" data-m="' + m[0] + '" aria-pressed="' + (F.m.indexOf(m[0]) >= 0) + '">' + m[1] + '</button>'; }).join('') + '</div></div>' +
        '<div class="frow"><label class="eyebrow" for="f-res">Resolution</label><select class="field sel" id="f-res"><option value="">Any</option>' + RES.map(function (v) { return '<option value="' + v + '"' + (F.r === v ? ' selected' : '') + '>' + v.toFixed(1) + ' Å or better</option>'; }).join('') + '</select></div>' +
        RANGES.map(function (x) {
          var v = spanOf(F[x[0]]) || [null, null], id = 'f-' + x[0];
          function box(i, lab) { return '<input class="field sel num" type="number" step="' + (x[4] ? 1 : 'any') + '" id="' + id + i + '" data-rg="' + x[0] + '" aria-label="' + x[1] + ' ' + lab + '" value="' + (v[i] == null ? '' : v[i]) + '">'; }
          return '<div class="frow"><span class="eyebrow">' + x[1] + '</span><div class="yr">' + box(0, 'from') + '<span class="muted">' + (x[4] ? 'to' : 'to under') + '</span>' + box(1, 'to') + (x[2] ? '<span class="muted">' + x[2] + '</span>' : '') +
            (x[0] === 'dt' ? '<span class="small muted">below 0: thinner at the protein</span>' : x[0] === 'tm' ? '<button class="chip" type="button" id="f-barrel" aria-pressed="' + !!F.b + '">\u03b2-barrels</button>' : '') + '</div></div>';
        }).join('') +
        '<div class="frow"><span class="eyebrow" id="f-ylab">Released</span><div class="yr"><select class="field sel" id="f-y0" aria-labelledby="f-ylab">' + yopts(F.y0, 'From') + '</select><span class="muted">to</span><select class="field sel" id="f-y1" aria-label="Released up to">' + yopts(F.y1, 'To') + '</select></div></div>' +
        '<div class="frow"><label class="eyebrow" for="f-fam">Family</label><select class="field sel" id="f-fam">' + famOptions(F.f) + '</select></div>' +
        '<div class="frow"><label class="eyebrow" for="f-org">Organism</label><div class="yr"><input class="field sel" id="f-org" type="search" list="f-orgs" placeholder="For example Homo sapiens" autocomplete="off" value="' + esc(F.o) + '"><datalist id="f-orgs">' + ORGS.slice(0, 300).map(function (o) { return '<option value="' + esc(o[0]) + '">'; }).join('') + '</datalist></div></div>' +
        '<div class="frow"><span class="eyebrow">Domain</span><div class="chips" role="group" aria-label="Domain of life">' + DOMAINS.map(function (d) { return '<button class="chip" type="button" data-dom="' + d[0] + '" aria-pressed="' + (F.d.indexOf(d[0]) >= 0) + '">' + d[1] + '</button>'; }).join('') + '</div></div>' +
        (nMd ? '<div class="frow"><span class="eyebrow">Simulations</span><div class="chips" role="group" aria-label="Simulations elsewhere"><button class="chip" type="button" id="f-mddb" aria-pressed="' + !!F.x + '">Also in MDDB · ' + num(nMd) + '</button></div></div>' : '') +
        '<p class="small muted">Filters apply to PDB structures only. Entries with no resolution, such as NMR structures, drop out when you filter by resolution. Thickness is measured from the simulations, so entries still waiting for one drop out too. Permeation paths are measured only for entries without a simulation so far. Entries with physiological lipids have a DPPC system too.</p>' +
        '<div class="btns"><button class="btn ghost" type="button" id="f-clear">Clear filters</button><button class="btn ghost" type="button" id="f-copy">Copy link to this search</button><span class="small muted" id="f-msg" role="status"></span></div>' +
      '</div></details>' +
      '<p class="small muted" id="ts-msg">Try <a href="#" data-try="GPCR">GPCR</a>, <a href="#" data-try="porin">porin</a>, <a href="#" data-try="&quot;ion channel&quot; -sodium">"ion channel" -sodium</a> or <a href="#" data-try="1a0s">1a0s</a>. Search matches whole words, singular or plural: use quotes for an exact phrase, and a minus sign to leave a word out.</p><div class="panel" id="ts-panel" hidden><div class="rowlist" id="ts-res"></div><p style="margin-top:1rem"><button class="btn ghost" id="ts-more" type="button" hidden>Show more</button> <button class="btn ghost" id="ts-csv" type="button" hidden>Download list (CSV)</button></p></div></div>', 'Search');
    var q = document.getElementById('ts-q'), msg = document.getElementById('ts-msg'), tip = msg.innerHTML;
    q.value = Q.q || '';
    function state() { return qsBuild({ q: q.value.trim(), m: F.m.join(','), r: F.r || '', y0: F.y0 || '', y1: F.y1 || '', f: F.f, o: F.o.trim(), d: F.d.join(','), x: F.x ? 1 : '', s: F.s, l: F.l, p: F.p, c: F.c, all: F.a ? 1 : '', b: F.b ? 1 : '', rr: F.rr, dt: F.dt, th: F.th, tm: F.tm }); }
    function sync() { var t = state(); try { history.replaceState(null, '', location.pathname + location.search + '#/search/text' + (t ? '?' + t : '')); } catch (e) {} }
    function run() {
      var v = q.value.trim(), test = filterTest(F), r = v || test ? search(v, shown, on, test) : [];
      document.getElementById('ts-src').hidden = !!test;
      var sum = [F.m.length ? F.m.map(function (k) { return METHODS.filter(function (m) { return m[0] === k; })[0][1]; }).join(', ') : '', F.r ? '≤ ' + F.r.toFixed(1) + ' Å' : '', F.y0 || F.y1 ? (F.y0 || '…') + '–' + (F.y1 || '…') : '', F.f ? plain(colById[F.f].title) : '', F.o.trim() ? F.o.trim() : '', F.d.length ? F.d.map(function (k) { return DOMAINS.filter(function (d) { return d[0] === k; })[0][1]; }).join(', ') : '', F.x ? 'Also in MDDB' : '', F.b ? '\u03b2-barrels' : '',
        F.s ? { sim: 'Simulated', 'static': 'Static model', both: 'Simulated and static model' }[F.s] : '', F.c ? SHAPES.filter(function (x) { return x[0] === F.c; })[0][1] : '', F.l ? (F.l === 'any' ? 'Physiological lipids' : LIPS.filter(function (x) { return x[0] === F.l; })[0][1]) : '', F.p ? 'Permeation path' + (F.p === 'any' ? '' : ': ' + PATHS.filter(function (x) { return x[0] === F.p; })[0][1].toLowerCase()) : ''].concat(RANGES.map(function (x) { return spanText(x, F[x[0]]); })).filter(Boolean);
      if (!sum.length && F.a) sum.push('All structures, newest first');
      document.getElementById('f-sum').textContent = sum.length ? '· ' + sum.join(' · ') : '';
      var au = v && !test ? authorHits(v, 6) : [];
      if (v && !PNAMES) loadNames().then(function () { if (document.getElementById('ts-res')) run(); });
      if (v && !test && !AUTHD) loadAuthors().then(function () { if (document.getElementById('ts-res')) run(); });
      document.getElementById('ts-panel').hidden = !r.length && !au.length;
      document.getElementById('ts-res').innerHTML = (au.length ? '<p class="eyebrow" style="margin:.25rem 0">Authors</p>' + au.map(authorRow).join('') + (r.length ? '<p class="eyebrow" style="margin:1rem 0 .25rem">Structures and groups</p>' : '') : '') + r.map(rowLink).join('');
      document.getElementById('ts-more').hidden = r.total <= r.length;
      document.getElementById('ts-csv').hidden = !r.length || (!test && !on.PDB);
      var fix = v && !r.length && !au.length ? didYouMean(v) : null;
      if (fix) msg.innerHTML = 'No results. Did you mean <a href="#" data-try="' + esc(fix) + '">' + esc(fix) + '</a>?';
      else if (v || test) msg.textContent = r.length ? 'Showing ' + num(r.length) + ' of ' + num(r.total) + (test ? ' structures' : ' results') + (r.family ? ', best matches first; ' + num(r.family) + ' found by family name only' : '') + '.' + (r.also.length ? ' Also searched for ' + r.also.join(', ') + '.' : '') : 'No results. Try another spelling, a related term or fewer filters.';
      else msg.innerHTML = tip;
      wireTry();
      sync();
    }
    function wireTry() { each('[data-try]', function (a) { if (a.dataset.w) return; a.dataset.w = 1; a.addEventListener('click', function (e) { e.preventDefault(); q.value = a.getAttribute('data-try'); shown = 30; run(); }); }); }
    q.addEventListener('input', function () { shown = 30; run(); });
    each('[data-db]', function (b) { b.addEventListener('click', function () { var d = b.getAttribute('data-db'); on[d] = !on[d]; b.setAttribute('aria-pressed', on[d]); run(); }); });
    each('[data-m]', function (b) { b.addEventListener('click', function () { var k = b.getAttribute('data-m'), i = F.m.indexOf(k); if (i < 0) F.m.push(k); else F.m.splice(i, 1); b.setAttribute('aria-pressed', i < 0); shown = 30; run(); }); });
    each('[data-dom]', function (b) { b.addEventListener('click', function () { var k = b.getAttribute('data-dom'), i = F.d.indexOf(k); if (i < 0) F.d.push(k); else F.d.splice(i, 1); b.setAttribute('aria-pressed', i < 0); shown = 30; run(); }); });
    [['data-s', 's'], ['data-l', 'l'], ['data-p', 'p'], ['data-c', 'c']].forEach(function (x) {
      each('[' + x[0] + ']', function (b) { b.addEventListener('click', function () {
        var k = b.getAttribute(x[0]); F[x[1]] = F[x[1]] === k ? '' : k;
        each('[' + x[0] + ']', function (c) { c.setAttribute('aria-pressed', c.getAttribute(x[0]) === F[x[1]]); });
        shown = 30; run();
      }); });
    });
    loadHas().then(function () {
      if (!HAS.n || !document.getElementById('ts-res')) return;
      document.getElementById('f-shape').hidden = !(HAS.n.curved || HAS.n['double'] || F.c);     /* until the first is built */
      each('[data-s], [data-l], [data-p], [data-c]', function (b) { var l = b.getAttribute('data-l'), n = HAS.n[l === 'any' ? 'lipany' : l || b.getAttribute('data-s') || b.getAttribute('data-p') || b.getAttribute('data-c')]; if (b.textContent.indexOf(' · ') < 0) b.textContent += ' · ' + num(n || 0); });
      if (F.s || F.l || F.p || F.c) run();
    });
    var fx = document.getElementById('f-mddb');
    if (fx) fx.addEventListener('click', function () { F.x = F.x ? 0 : 1; fx.setAttribute('aria-pressed', !!F.x); shown = 30; run(); });
    var fo = document.getElementById('f-org'), fot = null;
    fo.addEventListener('input', function () { clearTimeout(fot); fot = setTimeout(function () { F.o = fo.value; shown = 30; run(); }, 200); });
    [['f-res', 'r'], ['f-y0', 'y0'], ['f-y1', 'y1'], ['f-fam', 'f']].forEach(function (x) {
      document.getElementById(x[0]).addEventListener('change', function (e) { F[x[1]] = x[1] === 'f' ? e.target.value : +e.target.value || 0; shown = 30; run(); });
    });
    document.getElementById('f-clear').addEventListener('click', function () {
      F = { m: [], r: 0, y0: 0, y1: 0, f: '', o: '', d: [], x: 0, s: '', l: '', p: '', c: '', a: 0, b: 0, rr: '', dt: '', th: '', tm: '' };
      each('[data-m], [data-dom], [data-s], [data-l], [data-p], [data-c], #f-mddb, #f-barrel', function (b) { b.setAttribute('aria-pressed', 'false'); });
      each('[data-rg]', function (i) { i.value = ''; });
      ['f-res', 'f-y0', 'f-y1', 'f-fam', 'f-org'].forEach(function (id) { document.getElementById(id).value = ''; });
      shown = 30; run();
    });
    document.getElementById('f-copy').addEventListener('click', function () {
      var t = state(), u = SITE + '#/search/text' + (t ? '?' + t : ''), m = document.getElementById('f-msg');
      function done(ok) { m.textContent = ok ? 'Link copied.' : u; }
      if (navigator.clipboard && navigator.clipboard.writeText) navigator.clipboard.writeText(u).then(function () { done(true); }, function () { done(false); }); else done(false);
    });
    document.getElementById('ts-more').addEventListener('click', function () { shown += 30; run(); });
    each('[data-rg]', function (i) { i.addEventListener('input', function () {
      var k = i.getAttribute('data-rg'), t = document.getElementById('f-' + k + '0').value + ':' + document.getElementById('f-' + k + '1').value;
      F[k] = spanOf(t) ? t : ''; shown = 30; run();
    }); });
    document.getElementById('f-barrel').addEventListener('click', function (e) { F.b = F.b ? 0 : 1; e.currentTarget.setAttribute('aria-pressed', !!F.b); shown = 30; run(); });
    /* every structure the search finds, not only those shown */
    document.getElementById('ts-csv').addEventListener('click', function () {
      var rows = search(q.value.trim(), 1e9, { PDB: 1 }, filterTest(F)).map(function (r) {
        var e = byId[r.acc], s = e[7] || [];
        return [e[0], pdbCode(e[0]), plain(e[1] || ''), (Array.isArray(e[3]) ? e[3] : [e[3] || '']).join('; '), e[4] || '', e[5], orgNames(e).join('; '), s[0], s[1], s[3] ? '' : s[2], s[2] == null ? '' : s[3] ? 'yes' : 'no', s[4], PEND[e[0]] ? 'no' : 'yes'].map(csvCell).join(',');
      });
      saveBlob('memprotmd_entries.csv', new Blob(['pdb,code,title,method,resolution_A,released,organisms,thickness_A,thickness_change_A,tm_helices_in_one_chain,beta_barrel,membrane_chains,simulated\n' + rows.join('\n') + '\n'], { type: 'text/csv' }));
    });
    wireTry();
    if (q.value || active) run();
    if (!folded) q.focus();
  }

  /* ---------- static pages ---------- */
  /* a news item (news.json): optional link (a page of this site), url (elsewhere, with urlText) and img (shown under the text, linked) */
  function newsItem(n) {
    var go = n.url || (n.link ? href(n.link) : null), ext = n.url ? ' target="_blank" rel="noopener"' : '';
    return '<li><span class="mono small muted">' + esc(fmtDate(n.date)) + '</span><span>' + esc(n.text) + (n.link ? ' <a href="' + href(n.link) + '">More</a>' : '') + (n.url ? ' <a href="' + esc(n.url) + '"' + ext + '>' + esc(n.urlText || 'Open') + ' \u2197</a>' : '') +
      (n.img ? '<a class="news-img" href="' + esc(go || n.img) + '"' + ext + '><img src="' + esc(n.img) + '" alt="' + esc(n.imgAlt || '') + '" loading="lazy"></a>' : '') + '</span></li>';
  }
  function pageNews() {
    show('news', '<p class="muted">Loading…</p>', 'News');
    getJSON('news.json').then(function (items) {
      if (route.current !== 'news') return;
      var months = [], by = {};
      items.forEach(function (n) { var k = String(n.date).slice(0, 7); if (!by[k]) { by[k] = []; months.push(k); } by[k].push(n); });
      show('news', '<article class="prose news-page"><h1>News</h1><p class="muted">What has changed on the MemProtMD site, newest first.</p>' +
        months.map(function (k) { var d = new Date(k + '-01T00:00:00Z'); return '<h2>' + d.toLocaleString('en-GB', { month: 'long', year: 'numeric', timeZone: 'UTC' }) + '</h2><ul class="news">' + by[k].map(newsItem).join('') + '</ul>'; }).join('') + '</article>', 'News');
    }).catch(function () { show('news', '<p class="muted">The news could not be loaded.</p>', 'News'); });
  }
  /* in-page contents links on static pages (the hash is the route, so they scroll instead) */
  document.addEventListener('click', function (e) { var a = e.target.closest && e.target.closest('[data-jump]'); if (!a) return; var t = document.getElementById(a.getAttribute('data-jump')); if (t) { e.preventDefault(); t.scrollIntoView({ behavior: 'smooth', block: 'start' }); } });
  function pageStatic(name, active, title) {
    show(active, '<p class="muted">Loading…</p>', title);
    getText('pages/' + name + '.html').then(function (t) { if (route.current === active) show(active, t, title); });
  }
  var STAGES = ['identified', 'simulating', 'converting', 'analysing', 'done'];
  function pageStatus() {
    show('status', '<p class="muted">Loading…</p>', 'Pipeline status');
    getJSON('data/status.json').then(function (s) {
      if (route.current !== 'status') return;
      /* the waiting and stopped jobs are for the team: shown only at #/status?all */
      var stalled = /(^|&)all(&|=|$)/.test(route.query) ? (s.stalled || []) : [], age = s.written ? Math.floor((Date.now() - new Date(s.written).getTime()) / 864e5) : 0, old = age > 14;
      var nSt = {}; stalled.forEach(function (j) { nSt[j.status] = (nSt[j.status] || 0) + 1; });
      var parts = [['identified', 'identified and waiting to be simulated'], ['simulating', 'stopped during simulation'], ['converting', 'stopped during conversion'], ['analysing', 'stopped during analysis']].filter(function (x) { return nSt[x[0]]; }).map(function (x) { return num(nSt[x[0]]) + ' ' + x[1]; });
      var jobs = simJobs(s);
      show('status', '<div class="stack"><div class="pagehead"><h1>Pipeline status</h1><p class="muted" style="max-width:44rem">New membrane protein structures in the PDB are picked up by the MemProtMD pipeline, simulated and analysed. The simulations of the proteins shown here are not finished. Those already on the site have a CCD2MD system for now.</p>' +
        (old ? '<p class="panel" role="status" style="max-width:44rem"><strong>The pipeline last reported on ' + esc(fmtDate(s.written)) + '.</strong> It has not reported since, so this page shows where each job stood on that date.</p>' : '') + '</div>' +
        '<input class="field" id="st-q" type="search" placeholder="Filter by PDB code" aria-label="Filter by PDB code" style="max-width:20rem"><h2>' + (old ? 'In progress at the last report' : 'In progress') + '</h2><div class="jobs">' + jobs.map(function (j) {
          var at = STAGES.indexOf(j.status);
          var sid = shortId(j.id), page = rcsbPage(j.id);
          return '<div class="panel" data-job="' + esc(j.id) + '"><div class="job-top">' +
            (page ? '<a href="' + esc(page) + '" target="_blank" rel="noopener" title="' + esc(j.id) + ' at the RCSB PDB"><img src="' + esc(rcsbImg(j.id)) + '" alt="' + esc(j.id) + ' at the RCSB PDB" loading="lazy" onerror="this.onerror=null;this.src=\'' + PH + '\'"></a>' : imgTag('pdb100', sid)) + '<div>' +
            (byId[sid] ? '<a class="mono" style="font-size:1.25rem;font-weight:500;text-decoration:none" href="' + refHref('PDB', sid) + '">' + esc(PID(j.id)) + '</a>' : '<span class="mono" style="font-size:1.25rem;font-weight:500">' + esc(PID(j.id)) + '</span>') +
            (PID(j.id) !== extId(j.id) ? ' <span class="mono small muted">' + esc(extId(j.id)) + '</span>' : '') +
            '<p class="small muted">' + esc(j.status.charAt(0).toUpperCase() + j.status.slice(1)) + ' since ' + esc(fmtDate(j.time)) + (page ? '<br>' + extA(page, 'RCSB PDB ↗') : '') + '</p></div></div>' +
            '<div class="steps">' + STAGES.map(function (st, i) { return '<span class="' + (i < at ? 'done' : i === at ? 'now' : '') + '">' + st.charAt(0).toUpperCase() + st.slice(1) + '</span>'; }).join('') + '</div></div>';
        }).join('') + '</div>' + (jobs.length ? '' : '<p class="muted">' + (old ? 'Nothing was part-way through the pipeline at the last report.' : 'Nothing is running through the pipeline at the moment.') + '</p>') +
        (stalled.length ? '<details class="stalled" id="st-stalled"><summary>Waiting or stopped <span class="muted">· ' + num(stalled.length) + '</span></summary><p class="small muted">Structures the pipeline has found but not finished, so they are not in the database yet: ' + parts.join(', ') + '. Stopped jobs need restarting by hand.</p><ul>' + stalled.map(function (j) {
          var sid = shortId(j.id), page = rcsbPage(j.id);
          return '<li data-job="' + esc(j.id) + '">' + (byId[sid] ? '<a class="mono" href="' + refHref('PDB', sid) + '">' + esc(j.id) + '</a>' : page ? extA(page, esc(j.id), 'mono') : '<span class="mono">' + esc(j.id) + '</span>') + '<span>' + esc(j.status.charAt(0).toUpperCase() + j.status.slice(1)) + ' since ' + esc(fmtDate(j.time)) + '</span><span class="muted">' + esc(j.error || '') + '</span></li>';
        }).join('') + '</ul></details>' : '') +
        '<p class="small muted" id="st-none" hidden>No pipeline job matches that code.</p><p class="small muted">Pipeline last reported ' + esc(fmtDate(s.written)) + '.</p></div>', 'Pipeline status');
      var f = document.getElementById('st-q');
      f.addEventListener('input', function () { var n = 0, d = document.getElementById('st-stalled'); if (d && f.value.trim()) d.open = true; each('[data-job]', function (c) { c.hidden = c.getAttribute('data-job').indexOf(f.value.trim().toLowerCase()) === -1; if (!c.hidden) n++; }); document.getElementById('st-none').hidden = n > 0; });
    });
  }

  /* ---------- histograms ---------- */
  /* the search page's filter for one bar of a histogram (tally's bins): from a value to under the next, open at the ends of a scale */
  function binQs(kind, k) {
    var v = parseFloat(k), o = {};
    function span(lo, hi, half, step) { return (v <= lo ? '' : v - half) + ':' + (v >= hi ? '' : v - half + step); }
    if (kind === 'th') o.th = span(28, 44, 0.5, 1);
    else if (kind === 'dt') o.dt = span(-10, 6, 0.5, 1);
    else if (kind === 'res') o.rr = v + ':' + (v >= 12 ? '' : v + 0.5);
    else if (kind === 'tm') { if (k === 'β-barrel') o.b = 1; else o.tm = k === 'none' ? '0:0' : k === '15+' ? '15:' : k + ':' + k; }
    else if (kind === 'year') { o.y0 = k; o.y1 = k; }
    else if (kind === 'method') o.m = (METHODS.filter(function (m) { return m[1] === k; })[0] || [])[0];
    else if (kind === 'dom') o.d = (DOMAINS.filter(function (d) { return d[0] === k; })[0] || [])[0];
    return qsBuild(o);
  }
  /* sel: this group, against all entries; without it, all entries alone. Each bar links to its entries (in group fam) */
  var fromBar = false;     /* the search page then opens with the filters folded, so the list is in view */
  document.addEventListener('click', function (e) { if (e.target.closest && e.target.closest('.hist a')) fromBar = true; });
  function hist(title, all, sel, kind, fam) {
    var keys = Object.keys(all).sort(function (a, b) { return parseFloat(a) - parseFloat(b) || String(a).localeCompare(String(b)); });
    function tot(o) { var s = 0; keys.forEach(function (k) { s += o[k] || 0; }); return s || 1; }
    var one = sel || all, sa = tot(all), ss = tot(one), mx = 0;
    keys.forEach(function (k) { mx = Math.max(mx, (all[k] || 0) / sa, (one[k] || 0) / ss); });
    var bh = Math.max(9, Math.min(18, Math.floor(260 / keys.length))), W = 260, L = 84, H = keys.length * bh + 8, step = Math.ceil(keys.length / Math.floor(260 / 18));
    var s = '<svg width="' + W + '" height="' + H + '" viewBox="0 0 ' + W + ' ' + H + '" role="group" aria-label="' + esc(title) + (sel ? ': this group against all entries' : '') + '">';
    keys.forEach(function (k, i) {
      var y = 4 + i * bh, n = one[k] || 0, wa = (all[k] || 0) / sa / mx * (W - L - 4), ws = n / ss / mx * (W - L - 4), lab = sentence(k);
      var tip = esc(k) + ': ' + num(n) + (sel ? ' in this group, ' + num(all[k] || 0) + ' of all entries' : n === 1 ? ' entry' : ' entries'), q = n && binQs(kind, k), g = '';
      if (i % step === 0) g += '<text x="' + (L - 6) + '" y="' + (y + bh / 2 + 3.5) + '" text-anchor="end">' + esc(lab.length > 15 ? lab.slice(0, 14) + '…' : lab) + '</text>';
      if (sel) g += '<rect class="all" x="' + L + '" y="' + y + '" width="' + wa.toFixed(1) + '" height="' + (bh - 1) + '"/>';
      g += '<rect class="sel" x="' + L + '" y="' + (sel ? y + bh * 0.28 : y).toFixed(1) + '" width="' + ws.toFixed(1) + '" height="' + (sel ? Math.max(2, bh * 0.44) : bh - 1.5).toFixed(1) + '" rx="1"/>';
      s += q ? '<a href="' + esc(href('search/text') + '?' + q + (fam ? '&' + qsBuild({ f: fam }) : '')) + '" aria-label="' + tip + '. List them"><title>' + tip + '. Select to list them</title><rect class="hit" x="0" y="' + y + '" width="' + W + '" height="' + bh + '"/>' + g + '</a>' : '<g><title>' + tip + '</title>' + g + '</g>';
    });
    return '<div class="hist"><h3>' + title + '</h3>' + s + '</svg></div>';
  }
  /* the seven histograms of a tally */
  function hists(all, sel, fam) {
    function one(t, k, kind) { return hist(t, all[k], sel && sel[k], kind, fam); }
    return one('Bilayer thickness next to the protein (Å)', 'thick', 'th') + one('Thickness change from bulk (Å)', 'thin', 'dt') + one('Most TM helices in one chain', 'tm', 'tm') +
      one('Domain of life', 'dom', 'dom') + one('Release year', 'year', 'year') + one('Experimental method', 'method', 'method') + one('Resolution (Å)', 'res', 'res');
  }
  function tally(ids) {
    var y = {}, m = {}, r = {}, th = {}, dt = {}, tm = {}, dom = {}, tv = [];
    ids.forEach(function (id) {
      var e = byId[id]; if (!e) return;
      if (e[5]) { var yr = String(e[5]).slice(0, 4); y[yr] = (y[yr] || 0) + 1; }
      var mk = mgroup(e[3]), ml = METHODS.filter(function (x) { return x[0] === mk; })[0][1]; m[ml] = (m[ml] || 0) + 1;
      if (e[4]) { var b = Math.min(12, Math.floor(e[4] * 2) / 2).toFixed(1); r[b] = (r[b] || 0) + 1; }
      var s = e[7];
      if (s) {
        if (s[0] != null) { var t = Math.max(28, Math.min(44, Math.round(s[0]))); th[t] = (th[t] || 0) + 1; tv.push(s[0]); }
        if (s[1] != null) { var c = Math.max(-10, Math.min(6, Math.round(s[1]))); dt[c] = (dt[c] || 0) + 1; }
        if (s[2] != null) {   // null: the chains were not analysed
          var k = s[3] ? 'β-barrel' : s[2] ? (s[2] > 14 ? '15+' : String(s[2])) : 'none';
          tm[k] = (tm[k] || 0) + 1;
        }
      }
      var seen = {}; orgsOf(e).forEach(function (o) { var d = o[1] || 'Other'; if (!seen[d]) { seen[d] = 1; dom[d] = (dom[d] || 0) + 1; } });
    });
    tv.sort(function (a, b) { return a - b; });
    return { year: y, method: m, res: r, thick: th, thin: dt, tm: tm, dom: dom, median: tv.length ? tv[Math.floor(tv.length / 2)] : null };
  }

  /* ---------- collection ---------- */
  function crumbs(parts) { return '<nav class="crumbs" aria-label="Breadcrumb">' + parts.map(function (p, i) { return (i ? '<span class="sep">/</span>' : '') + (p[1] ? '<a href="' + p[1] + '">' + p[0] + '</a>' : '<span>' + p[0] + '</span>'); }).join('') + '</nav>'; }
  function pageCollection(db, acc) {
    var id = db + '|' + acc, c = colById[id];
    if (!c) return notFound(id);
    var line = lineage(id), mem = members(c).filter(function (m) { return byId[m]; });
    var children = (kids[id] || []).slice().sort(function (a, b) { return colById[b].n - colById[a].n; });
    var st = { n: 25, kidsAll: false, sort: 'date', dir: -1, full: null };
    if (!ALL) ALL = tally(DB.pdb.map(function (r) { return r[0]; }));
    var mine = tally(mem);
    function sorted() {
      var k = st.sort, d = st.dir;
      return mem.slice().sort(function (a, b) {
        var x = byId[a], y = byId[b];
        if (k === 'id') return d * a.localeCompare(b);
        if (k === 'res') return d * ((x[4] || 99) - (y[4] || 99));
        return d * String(x[5] || '').localeCompare(String(y[5] || ''));
      });
    }
    function th(k, label, cls) { return '<th class="' + (cls || '') + '"><button type="button" data-sort="' + k + '"' + (st.sort === k ? ' aria-sort="' + (st.dir > 0 ? 'ascending' : 'descending') + '"' : '') + '>' + label + (st.sort === k ? (st.dir > 0 ? ' ↑' : ' ↓') : '') + '</button></th>'; }
    function render() {
      var f = st.full || {}, list = sorted(), pics = montage(list.slice(0, 300)), hero = pics || imgUrl('colhero', db + '/' + acc);
      var kshow = st.kidsAll ? children : children.slice(0, 10);
      var h = '<div class="stack-lg"><div class="pagehead">' + crumbs([['Home', href('home')]].concat(line.slice(0, -1).map(function (l) { return [ttl(colById[l].title), refHref(colById[l].db, colById[l].acc)]; })).concat([[ttl(c.title), null]])) +
        '<h1>' + (c.full && c.full !== c.title ? 'Ligand ' + esc(c.title) : ttl(c.title)) + '</h1><div class="idline"><span class="tag">' + esc((DBNAMES[db] || db) + ' · ' + acc) + '</span><span>' + num(c.n) + (c.n === 1 ? ' entry' : ' entries') + '</span>' + (c.sub ? '<span>' + esc(c.sub) + '</span>' : '')  + '</div>' +
        (c.full && c.full !== c.title ? (c.full.length > 160 ? '<details class="lig-full"><summary class="small">Full chemical name</summary><p class="small muted">' + esc(c.full) + '</p></details>' : '<p class="small muted lig-full">' + esc(c.full) + '</p>') : '') +
        (f.description ? '<p style="max-width:46rem">' + esc(f.description) + '</p>' + srcCredit(f.description_copyright) : '') +
        (f.keywords_string || f.auto_keywords ? '<p class="small muted">Keywords: ' + esc(f.keywords_string || f.auto_keywords) + '</p>' : '') +
        (f.href ? '<p class="small">' + extA(f.href, 'View this group at ' + esc((f.copyright && f.copyright.owner) || 'its source') + ' ↗') + '</p>' : '') + '</div>' +
        '<div class="' + (hero ? 'cols' : 'stack') + '"><div class="stack">' +
        (children.length ? '<section class="panel"><h2>Subgroups</h2><div class="rowlist">' + kshow.map(function (k) { var kc = colById[k]; return rowLink({ db: kc.db, acc: kc.acc, title: kc.title, size: kc.n }); }).join('') + '</div>' + (children.length > 10 ? '<p style="margin-top:.9rem"><button class="btn ghost" type="button" data-act="kids">' + (st.kidsAll ? 'Show fewer' : 'Show all ' + children.length + ' subgroups') + '</button></p>' : '') + '</section>' : '') +
        (mem.length ? '<section class="panel" id="grp-structs"><h2>Structures in this group</h2><div class="scroll"><table class="tbl"><thead><tr>' + th('id', 'PDB') + '<th>Title</th>' + th('date', 'Released', 'opt') + '<th class="opt">Method</th>' + th('res', 'Å', 'num') + '</tr></thead><tbody>' +
          list.slice(0, st.n).map(function (m) { var e = byId[m]; return '<tr><td class="id"><a href="' + refHref('PDB', m) + '">' + m + '</a></td><td>' + ttl(pdbTitle(e[1], m)) + '</td><td class="nw opt">' + esc(e[5] || '') + '</td><td class="opt small muted method">' + esc(sentence(e[3] || '')) + '</td><td class="num">' + (e[4] ? Number(e[4]).toFixed(1) : '') + '</td></tr>'; }).join('') +
          '</tbody></table></div>' + (mem.length > st.n ? '<p style="margin-top:1rem"><button class="btn ghost" type="button" data-act="more">Show 25 more of ' + num(mem.length) + '</button></p>' : '') + '</section>' : '') +
        (mem.length ? groupDlPanel(db, acc, mem) : '') +
        '</div>' + (pics ? '<aside class="stack"><div class="well montage n' + pics.n + '">' + pics.html + '</div></aside>' :
          hero ? '<aside class="stack"><div class="well"><img class="heroimg" src="' + hero + '"' + legacyAttr('colhero', db + '/' + acc) + ' data-fb="hide" alt="Example structures from this group in their bilayers" onerror="mpmFb(this)"></div></aside>' : '') + '</div>' +
        /* full width, its plots side by side: in the side column they ran far below everything else and left a gap */
        '<section class="panel stack cmp-wide"><h2>How this group compares</h2><div class="legend"><span><i class="s"></i>This group</span><span><i></i>All entries</span></div><div class="hists">' +
        (mine.median != null && ALL.median != null ? '<p class="small">Median bilayer thickness next to the protein: <b>' + mine.median.toFixed(1) + ' Å</b> <span class="muted">(all entries ' + ALL.median.toFixed(1) + ' Å)</span></p>' : '') +
        hists(ALL, mine, id) +
        '</div><p class="small muted">Each set is normalised separately. Thickness is measured from the simulations; values beyond the ends of each scale are counted in the end bars. Select a bar to list its entries.</p></section>' + (st.aln ? alignPanel(st.aln, st) + consPanel(st.aln, st) : '') + (st.aa ? aaPanel(st.aa, st.aaAll, 'grp', 'in this group') : '') + '</div>';
      show(null, h, plain(c.title));
      fitMontage(); if (document.fonts && document.fonts.ready) document.fonts.ready.then(fitMontage);
      if (st.aa) aaWire(st.aa, 'grp', st.aaAll);
      if (st.aln) { alignWire(st.aln, st, keep); consWire(st.aln, st, keep); }
      groupDlWire(db, acc, mem);
      each('[data-act]', function (b) { b.addEventListener('click', function () { var a = b.getAttribute('data-act'); if (a === 'more') st.n += 25; else st.kidsAll = !st.kidsAll; keep(); }); });
      each('[data-sort]', function (b) { b.addEventListener('click', function () { var k = b.getAttribute('data-sort'); if (st.sort === k) st.dir = -st.dir; else { st.sort = k; st.dir = k === 'date' ? -1 : 1; } keep(); }); });
    }
    function keep() { var y = window.scrollY; render(); window.scrollTo(0, y); }
    render();
    groupInfo(db).then(function (g) { if (g[id]) { st.full = g[id]; if (route.current === 'ref/' + db + '/' + acc) keep(); } });
    if ((db === 'UniProt' || db === 'Pfam') && acc !== db) getJSON('data/' + (db === 'Pfam' ? 'pfam/' : 'align/') + enc(acc) + '.json').then(function (d) { if (d && d.rows && d.rows.length && route.current === 'ref/' + db + '/' + acc) { if (d.rows.length >= 2) d.rows.unshift(alnConsensus(d)); st.aln = d; if (st.alnOv == null) st.alnOv = 1; if (st.alnTrack == null) st.alnTrack = true; keep(); } }).catch(function () {});
    if (mem.length >= 5) Promise.all([aaData(db, acc), aaData(null)]).then(function (r) { if (r[0] && route.current === 'ref/' + db + '/' + acc) { st.aa = r[0]; st.aaAll = r[1]; keep(); } });
  }


  /* ---------- one protein's structures aligned on its UniProt sequence (data/align/<accession>.json, from residues.py) ---------- */
  var ALN_OV = [['Secondary structure', 'ss'], ['Lipids', 'lipids'], ['Tails', 'tail'], ['Heads', 'head'], ['Solvent', 'solvent'], ['Upper leaflet', 'upper'], ['Lower leaflet', 'lower']];
  var ALN_CW = 11, ALN_RH = 14, ALN_LH = 64;
  /* a Pfam family's alignment is on the family's profile (consensus), a protein's on its UniProt sequence */
  function alnPf(d) { return d.kind === 'pfam'; }
  function alnPair(d) { return d.kind === 'pair'; }
  function alnQuery(d) { return d.kind === 'query'; }
  function alnRefName(d) { return alnPair(d) ? 'Match' : alnPf(d) ? 'Profile' : alnQuery(d) ? 'Query' : 'UniProt'; }
  function alnDiffers(d, aa, c) { return alnPair(d) ? d.seq[c] !== '|' && d.seq[c] !== ' ' : !alnPf(d) && aa !== d.seq[c]; }
  function alnLevel(ch) { return ch && ch !== '-' ? (ch.charCodeAt(0) - 65) / 20 : null; }
  /* ---------- a group's consensus: one row worked out from its aligned structures ----------
     Each column: the most common residue and how conserved it is (share of the structures with a residue there), the
     mean and spread of every contact measure, the majority secondary structure, the mean depth in the membrane (files
     from align.py version 5 on) and the membrane elements most structures agree on. Columns where fewer than half the
     structures have a residue are left out. In a Pfam family each protein counts once: chains at least 90% identical
     share one weight, so a protein with many structures does not swamp the rest. */
  function alnWeights(rows, byProtein) {
    var w = rows.map(function () { return 1; }); if (!byProtein) return w;
    var reps = [], grp = [];
    rows.forEach(function (r, i) {
      var g = -1;
      for (var k = 0; k < reps.length && g < 0; k++) {
        var a = rows[reps[k]].aa, b = r.aa, both = 0, same = 0;
        for (var c = 0; c < a.length; c++) if (a[c] !== '-' && b[c] !== '-') { both++; if (a[c] === b[c]) same++; }
        if (both >= 30 && same >= 0.9 * both) g = k;
      }
      if (g < 0) { reps.push(i); grp.push([i]); } else grp[g].push(i);
    });
    grp.forEach(function (m) { m.forEach(function (i) { w[i] = 1 / m.length; }); });
    w.groups = grp.length;
    return w;
  }
  function alnConsensus(d) {
    var rows = d.rows.filter(function (r) { return !r.cons && !r.q && !r.avg; }), L = d.seq.length;
    var w = alnWeights(rows, alnPf(d)), keys = ALN_OV.slice(1).map(function (o) { return o[1]; });
    var C = { id: 'consensus', ch: '', cons: true, avg: true, aa: '', ss: '', m: {}, mean: {}, sd: {}, num: [], el: [], k: [], cv: [], z: [], groups: w.groups || rows.length, n: rows.length };
    keys.forEach(function (k) { C.m[k] = ''; C.mean[k] = []; C.sd[k] = []; });
    var inEl = [], kinds = [], cover = [];
    /* some simulations sit the other way up in the box (their z runs the other way): turn each structure to agree
       with the family's mean depth profile before averaging, and swap its upper and lower leaflets with it */
    var zs = rows.map(function (r) { var o = []; for (var c = 0; c < L; c++) { var q = r.z ? r.z.charCodeAt(c) : 0; o.push(q >= 48 && q <= 126 ? q - 87 : null); } return o; });
    var sgn = rows.map(function () { return 1; });
    for (var pass = 0; pass < 3; pass++) {
      var mz = [], mk = [];
      for (var c0 = 0; c0 < L; c0++) { mz.push(0); mk.push(0); }
      zs.forEach(function (z, i) { z.forEach(function (v, c) { if (v != null) { mz[c] += sgn[i] * w[i] * v; mk[c] += w[i]; } }); });
      var flipped = 0;
      zs.forEach(function (z, i) {
        var dot = 0; z.forEach(function (v, c) { if (v != null && mk[c]) dot += v * mz[c] / mk[c]; });
        var want = dot < 0 ? -1 : 1; if (want !== sgn[i]) { sgn[i] = want; flipped++; }
      });
      if (!flipped) break;
    }
    C.turned = sgn.filter(function (x) { return x < 0; }).length;
    function lev(r, i, k, c) { if (sgn[i] < 0 && (k === 'upper' || k === 'lower')) k = k === 'upper' ? 'lower' : 'upper'; return alnLevel(r.m[k][c]); }
    for (var c = 0; c < L; c++) {
      var cnt = {}, tw = 0, ssw = {}, zsum = 0, zw = 0, n = 0, ew = 0, ek = {}, zs_ = zs;
      rows.forEach(function (r, i) {
        var a = r.aa[c]; if (a === '-') return;
        tw += w[i]; n++; cnt[a] = (cnt[a] || 0) + w[i]; ssw[r.ss[c]] = (ssw[r.ss[c]] || 0) + w[i];
        if (zs_[i][c] != null) { zsum += w[i] * sgn[i] * zs_[i][c]; zw += w[i]; }
        (r.el || []).forEach(function (e) { if (c >= e[0] && c <= e[1]) { ew += w[i]; ek[e[3]] = (ek[e[3]] || 0) + w[i]; } });
      });
      var Wt = 0; w.forEach(function (x) { Wt += x; });
      C.k.push(n); cover.push(Wt ? tw / Wt : 0);
      if (!tw || tw < 0.5 * Wt) {
        C.aa += '-'; C.ss += '-'; C.cv.push(0); C.z.push(NaN); inEl.push(0); kinds.push('');
        keys.forEach(function (k) { C.m[k] += '-'; C.mean[k].push(null); C.sd[k].push(null); });
        continue;
      }
      var best = null; Object.keys(cnt).forEach(function (a) { if (best == null || cnt[a] > cnt[best]) best = a; });
      var bs = null; Object.keys(ssw).forEach(function (x) { if (bs == null || ssw[x] > ssw[bs]) bs = x; });
      C.aa += best; C.ss += bs || 'C'; C.cv.push(cnt[best] / tw); C.z.push(zw ? zsum / zw : NaN);
      inEl.push(ew / tw); var bk = ''; Object.keys(ek).forEach(function (x) { if (!bk || ek[x] > ek[bk]) bk = x; }); kinds.push(bk);
      keys.forEach(function (k) {
        var sw = 0, sv = 0, sv2 = 0;
        rows.forEach(function (r, i) { var v = lev(r, i, k, c); if (v == null) return; sw += w[i]; sv += w[i] * v; sv2 += w[i] * v * v; });
        var mu = sw ? sv / sw : 0, sd = sw ? Math.sqrt(Math.max(0, sv2 / sw - mu * mu)) : 0;
        C.mean[k].push(mu); C.sd[k].push(sd); C.m[k] += String.fromCharCode(65 + Math.round(mu * 20));
      });
    }
    /* numbering: UniProt or profile positions */
    C.num = [[0, d.start]];
    /* membrane elements most structures agree on */
    var nT = 0, nH = 0;
    for (c = 0; c < L; c++) {
      if (!(inEl[c] >= 0.5)) continue;
      var a0 = c, kd = kinds[c];
      while (c + 1 < L && (inEl[c + 1] >= 0.5 || C.aa[c + 1] === '-') && kinds[c + 1] !== (kd === 'B' ? 'T' : 'B')) c++;
      while (c > a0 && !(inEl[c] >= 0.5)) c--;
      var len = 0; for (var j = a0; j <= c; j++) if (C.aa[j] !== '-') len++;
      if (len < (kd === 'B' ? 5 : 7)) continue;
      C.el.push([a0, c, kd === 'h' ? 'HH' + (++nH) : (kd === 'B' ? 'β' : 'TM') + (++nT), kd]);
    }
    C.cover = cover;
    return C;
  }
  /* the consensus as residue rows, in the shape the snake plot and wheels draw */
  function consRows(C, d) {
    var A3 = {}; Object.keys(AA1).forEach(function (k) { if (!A3[AA1[k]]) A3[AA1[k]] = k; });
    var out = [], at = {};
    for (var c = 0; c < C.aa.length; c++) {
      if (C.aa[c] === '-') continue;
      var r = { resName: A3[C.aa[c]] || 'UNK', resSeq: String(d.start + c), DSSP: C.ss[c] === 'H' ? 'H' : C.ss[c] === 'E' ? 'E' : '-', z: C.z[c], x: NaN, y: NaN, _c: c, cv: C.cv[c] };
      Object.keys(PAIR_KEYS).forEach(function (k) { r[PAIR_KEYS[k]] = C.mean[k][c]; });
      at[c] = out.length; out.push(r);
    }
    out.at = at;
    return out;
  }
  /* idealised helical wheels, one per consensus TM helix (100 degrees a residue, the middle 18), each turned so the
     side with the most lipid contact faces up */
  function consWheels(rows, C, ov) {
    var hel = C.el.filter(function (e) { return e[3] === 'T' || e[3] === 'h'; });
    if (!hel.length) return '';
    var R = 50, cell = 150, per = 4, h = '', n = 0;
    hel.forEach(function (e) {
      var idx = []; for (var c = e[0]; c <= e[1]; c++) if (rows.at[c] != null) idx.push(rows.at[c]);
      if (idx.length > 18) { var cut = Math.floor((idx.length - 18) / 2); idx = idx.slice(cut, cut + 18); }
      if (idx.length < 3) return;
      var vx = 0, vy = 0; idx.forEach(function (i, k) { var t = k * 100 * Math.PI / 180, v = +rows[i].lipids || 0; vx += v * Math.cos(t); vy += v * Math.sin(t); });
      var rot = -Math.PI / 2 - Math.atan2(vy, vx), cx = (n % per) * cell + cell / 2, cy = Math.floor(n / per) * (cell + 18) + cell / 2 + 14;
      var pts = idx.map(function (i, k) { var t = k * 100 * Math.PI / 180 + rot; return [cx + R * Math.cos(t), cy + R * Math.sin(t)]; });
      h += '<polyline class="wh-path" points="' + pts.map(function (q) { return q[0].toFixed(1) + ',' + q[1].toFixed(1); }).join(' ') + '" fill="none" stroke="var(--line)" stroke-width="0.8"/>';
      h += '<text class="wh-lbl" x="' + cx + '" y="' + (cy - R - 14) + '" text-anchor="middle">' + esc(e[2]) + '</text><text class="sn-num" x="' + cx + '" y="' + (cy + R + 18) + '" text-anchor="middle">' + rows[idx[0]].resSeq + '–' + rows[idx[idx.length - 1]].resSeq + '</text>';
      for (var k = idx.length - 1; k >= 0; k--) h += resDot(rows[idx[k]], idx[k], pts[k][0], pts[k][1], ov, null, '', SN_R);
      n++;
    });
    if (!n) return '';
    var W = Math.min(n, per) * cell, H = Math.ceil(n / per) * (cell + 18) + 10;
    return '<svg class="snake" viewBox="0 0 ' + W + ' ' + H + '" width="' + W + '" height="' + H + '" role="img" aria-label="Helical wheels of the consensus TM helices">' + h + '</svg>';
  }
  /* columns with a conserved basic, aromatic or polar residue (the kinds that hold lipid head groups) in steady contact
     with head groups: candidate family-wide lipid sites */
  function consSites(C, d) {
    var out = [];
    for (var c = 0; c < C.aa.length; c++) {
      if (C.aa[c] === '-' || C.cv[c] < 0.7 || 'KRHWYSTNQ'.indexOf(C.aa[c]) < 0) continue;
      var hd = C.mean.head[c], lp = C.mean.lipids[c];
      if (hd >= 0.6) out.push({ c: c, aa: C.aa[c], pos: d.start + c, cv: C.cv[c], head: hd, lip: lp, sd: C.sd.head[c] });
    }
    return out.sort(function (a, b) { return b.head - a.head || b.cv - a.cv; });
  }
  function consPanel(d, st) {
    var C = d.rows[0]; if (!C || !C.cons) return '';
    var rows = consRows(C, d), key = ALN_OV[st.alnOv || 1][1], ov = key === 'ss' ? null : PAIR_KEYS[key], view = st.consView || 'snake';
    var hasZ = rows.some(function (r) { return isFinite(r.z); }), sites = consSites(C, d), pf = alnPf(d);
    var svg = view === 'wheel' ? consWheels(rows, C, ov) : hasZ ? snakeSvg(rows, null, ov, null) : '';
    var pct = function (v) { return Math.round(100 * v) + '%'; };
    return '<section class="panel stack cons-panel"><h2>Consensus</h2><p class="small muted" style="max-width:52rem">Worked out from the ' + C.n + ' aligned structures' + (pf ? ', each protein counted once (' + C.groups + ' proteins: chains at least 90% identical share one weight)' : '') + '. Each position: the most common residue, the mean contact over the structures with a residue there, the majority secondary structure and mean depth in the membrane. Positions where fewer than half the structures have a residue are left out.' + (C.turned ? ' ' + C.turned + ' structure' + (C.turned > 1 ? 's sit' : ' sits') + ' the other way up in its simulation box and ' + (C.turned > 1 ? 'were' : 'was') + ' turned over to match the rest (upper and lower leaflets swapped with it).' : '') + ' The consensus row sits at the top of the alignment above.</p>' +
      '<div class="aln-tools"><div class="seg" role="group" aria-label="Consensus view"><button type="button" data-cv="snake" aria-pressed="' + (view === 'snake') + '">Snake plot</button><button type="button" data-cv="wheel" aria-pressed="' + (view === 'wheel') + '">Helical wheels</button></div><span class="small muted">Coloured as the alignment: ' + esc(ALN_OV[st.alnOv || 1][0].toLowerCase()) + '</span></div>' +
      (svg ? '<div class="topo-box scroll" id="cons-box">' + svg + '</div>' + (view === 'wheel' ? '<p class="small muted">Idealised wheels, 100° a residue, the middle 18 residues of each consensus helix, turned so the side with the most lipid contact faces up.</p>' : '') :
        '<p class="small muted">' + (view === 'snake' && !hasZ ? 'The consensus snake plot needs each residue’s depth in the membrane, which the alignment files carry from their next rebuild.' : 'No transmembrane helices that most structures agree on.') + '</p>') +
      '<h3>Conserved lipid sites</h3>' + (sites.length ? '<p class="small muted">Basic, aromatic and polar residues (K, R, H, W, Y, S, T, N, Q) that are the same in at least 70% of the structures and, on average, in contact with lipid head groups for 60% of the simulation or more. Spread: the standard deviation of head-group contact across the structures; a large spread can mark a site that changes with the protein\u2019s state.</p><div class="scroll"><table class="tbl"><thead><tr><th>Position</th><th>Conserved</th><th>Heads</th><th>Lipids</th><th>Spread</th></tr></thead><tbody>' +
        sites.slice(0, 25).map(function (x) { return '<tr><td><b>' + esc(x.aa) + x.pos + '</b>' + (pf ? ' <span class="muted small">profile</span>' : '') + '</td><td>' + pct(x.cv) + '</td><td>' + pct(x.head) + '</td><td>' + pct(x.lip) + '</td><td>±' + pct(x.sd) + '</td></tr>'; }).join('') + '</tbody></table></div>' + (sites.length > 25 ? '<p class="small muted">The 25 strongest of ' + sites.length + '.</p>' : '') :
        '<p class="small muted">No conserved basic, aromatic or polar residue is in steady contact with lipid head groups.</p>') + '</section>';
  }
  function consWire(d, st, redo) {
    each('[data-cv]', function (b) { b.addEventListener('click', function () { st.consView = b.getAttribute('data-cv'); redo(); }); });
    var box = document.getElementById('cons-box'); if (box) zoomBox(box, st.consZoom || (st.consZoom = { z: 1 }));
  }
  function alnResNum(row, c) { var n = null; (row.num || []).forEach(function (x) { if (x[0] <= c) n = x[1] + (c - x[0]); }); return n; }
  /* ---------- two chains aligned in the browser: global alignment with free end gaps, BLOSUM62, affine gaps ---------- */
  var B62 = (function () {
    var aa = 'ARNDCQEGHILKMFPSTWYVBZX', t = [
      '4 -1 -2 -2 0 -1 -1 0 -2 -1 -1 -1 -1 -2 -1 1 0 -3 -2 0 -2 -1 0', '-1 5 0 -2 -3 1 0 -2 0 -3 -2 2 -1 -3 -2 -1 -1 -3 -2 -3 -1 0 -1',
      '-2 0 6 1 -3 0 0 0 1 -3 -3 0 -2 -3 -2 1 0 -4 -2 -3 3 0 -1', '-2 -2 1 6 -3 0 2 -1 -1 -3 -4 -1 -3 -3 -1 0 -1 -4 -3 -3 4 1 -1',
      '0 -3 -3 -3 9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1 -3 -3 -2', '-1 1 0 0 -3 5 2 -2 0 -3 -2 1 0 -3 -1 0 -1 -2 -1 -2 0 3 -1',
      '-1 0 0 2 -4 2 5 -2 0 -3 -3 1 -2 -3 -1 0 -1 -3 -2 -2 1 4 -1', '0 -2 0 -1 -3 -2 -2 6 -2 -4 -4 -2 -3 -3 -2 0 -2 -2 -3 -3 -1 -2 -1',
      '-2 0 1 -1 -3 0 0 -2 8 -3 -3 -1 -2 -1 -2 -1 -2 -2 2 -3 0 0 -1', '-1 -3 -3 -3 -1 -3 -3 -4 -3 4 2 -3 1 0 -3 -2 -1 -3 -1 3 -3 -3 -1',
      '-1 -2 -3 -4 -1 -2 -3 -4 -3 2 4 -2 2 0 -3 -2 -1 -2 -1 1 -4 -3 -1', '-1 2 0 -1 -3 1 1 -2 -1 -3 -2 5 -1 -3 -1 0 -1 -3 -2 -2 0 1 -1',
      '-1 -1 -2 -3 -1 0 -2 -3 -2 1 2 -1 5 0 -2 -1 -1 -1 -1 1 -3 -1 -1', '-2 -3 -3 -3 -2 -3 -3 -3 -1 0 0 -3 0 6 -4 -2 -2 1 3 -1 -3 -3 -1',
      '-1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4 7 -1 -1 -4 -3 -2 -2 -1 -2', '1 -1 1 0 -1 0 0 0 -1 -2 -2 0 -1 -2 -1 4 1 -3 -2 -2 0 0 0',
      '0 -1 0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1 1 5 -2 -2 0 -1 -1 0', '-3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1 1 -4 -3 -2 11 2 -3 -4 -3 -2',
      '-2 -2 -2 -3 -2 -1 -2 -3 2 -1 -1 -2 -1 3 -3 -2 -2 2 7 -1 -3 -2 -1', '0 -3 -3 -3 -1 -2 -2 -3 -3 3 1 -2 1 -1 -2 -2 0 -3 -1 4 -3 -2 -1',
      '-2 -1 3 4 -3 0 1 -1 0 -3 -4 0 -3 -3 -2 0 -1 -4 -3 -3 4 1 -1', '-1 0 0 1 -3 3 4 -2 0 -3 -3 1 -1 -3 -1 0 -1 -3 -2 -2 1 4 -1',
      '0 -1 -1 -1 -2 -1 -1 -1 -1 -1 -1 -1 -1 -1 -2 0 0 -2 -1 -1 -1 -1 -1'];
    var m = {}; for (var i = 0; i < 23; i++) { var r = t[i].split(' ').map(Number); for (var j = 0; j < 23; j++) m[aa[i] + aa[j]] = r[j]; }
    return function (x, y) { var v = m[x + y]; return v == null ? -1 : v; };
  })();
  /* pairs of indices [i, j] along the alignment, -1 for a gap; free gaps at either end of either sequence */
  function pairAlign(A, B) {
    var n = A.length, m = B.length, GO = 10, GE = 1, NEG = -1e9, W = m + 1;
    var M = new Float64Array((n + 1) * W), X = new Float64Array((n + 1) * W), Y = new Float64Array((n + 1) * W), T = new Uint8Array((n + 1) * W * 3);
    for (var i = 0; i <= n; i++) for (var j = 0; j <= m; j++) {
      var k = i * W + j;
      if (i === 0 || j === 0) { M[k] = (i === 0 && j === 0) ? 0 : NEG; X[k] = i > 0 && j === 0 ? 0 : NEG; Y[k] = j > 0 && i === 0 ? 0 : NEG; continue; }
      var d = (i - 1) * W + (j - 1), s = B62(A[i - 1], B[j - 1]), best = M[d], tb = 0;
      if (X[d] > best) { best = X[d]; tb = 1; } if (Y[d] > best) { best = Y[d]; tb = 2; }
      M[k] = best + s; T[k * 3] = tb;
      var u = (i - 1) * W + j, xo = M[u] - GO, xe = X[u] - GE, yo = Y[u] - GO;            /* X: a gap in B (A[i-1] against nothing) */
      if (xo >= xe && xo >= yo) { X[k] = xo; T[k * 3 + 1] = 0; } else if (xe >= yo) { X[k] = xe; T[k * 3 + 1] = 1; } else { X[k] = yo; T[k * 3 + 1] = 2; }
      var l = i * W + j - 1, yo2 = M[l] - GO, ye = Y[l] - GE, xo2 = X[l] - GO;          /* Y: a gap in A */
      if (yo2 >= ye && yo2 >= xo2) { Y[k] = yo2; T[k * 3 + 2] = 0; } else if (ye >= xo2) { Y[k] = ye; T[k * 3 + 2] = 2; } else { Y[k] = xo2; T[k * 3 + 2] = 1; }
    }
    /* free end gaps: the best score on the last row or column */
    var bi = n, bj = m, bs = NEG, bm = 0;
    function cand(i2, j2) { var k2 = i2 * W + j2; [M[k2], X[k2], Y[k2]].forEach(function (v, q) { if (v > bs) { bs = v; bi = i2; bj = j2; bm = q; } }); }
    for (var j2 = 0; j2 <= m; j2++) cand(n, j2); for (var i2 = 0; i2 <= n; i2++) cand(i2, m);
    var out = [], ii, jj;
    for (ii = n; ii > bi; ii--) out.push([ii - 1, -1]); for (jj = m; jj > bj; jj--) out.push([-1, jj - 1]);
    i = bi; j = bj; var st = bm;
    while (i > 0 && j > 0) {
      var kk = i * W + j;
      if (st === 0) { var p = T[kk * 3]; out.push([i - 1, j - 1]); i--; j--; st = p; }
      else if (st === 1) { var p1 = T[kk * 3 + 1]; out.push([i - 1, -1]); i--; st = p1 === 1 ? 1 : p1 === 0 ? 0 : 2; }
      else { var p2 = T[kk * 3 + 2]; out.push([-1, j - 1]); j--; st = p2 === 2 ? 2 : p2 === 0 ? 0 : 1; }
    }
    for (; i > 0; i--) out.push([i - 1, -1]); for (; j > 0; j--) out.push([-1, j - 1]);
    return out.reverse();
  }
  /* the two chains as an alignment the alignment panel can show (kind "pair") */
  var PAIR_KEYS = { lipids: 'lipids', tail: 'group=Tail', head: 'group=Head', solvent: 'group=Solvent', upper: 'leaflet=a', lower: 'leaflet=b' };
  function pairData(P, ch, rowsAB, thAB) {
    var seqs = rowsAB.map(function (rows) { return rows.map(function (r) { return AA1[r.resName] || 'X'; }).join(''); });
    var al = pairAlign(seqs[0], seqs[1]), same = 0, both = 0;
    al.forEach(function (p) { if (p[0] >= 0 && p[1] >= 0) { both++; if (seqs[0][p[0]] === seqs[1][p[1]]) same++; } });
    var rows = [0, 1].map(function (s) {
      var rws = rowsAB[s], aa = '', ss = '', m = {}, num = [], prev = null, idx = {};
      Object.keys(PAIR_KEYS).forEach(function (k) { m[k] = ''; });
      al.forEach(function (p, c) {
        var i = p[s];
        if (i < 0) { aa += '-'; ss += '-'; Object.keys(PAIR_KEYS).forEach(function (k) { m[k] += '-'; }); prev = null; return; }
        var r = rws[i]; idx[i] = c; aa += AA1[r.resName] || 'X'; ss += isHelix(r.DSSP) ? 'H' : isStrand(r.DSSP) ? 'E' : 'C';
        Object.keys(PAIR_KEYS).forEach(function (k) { var v = parseFloat(r[PAIR_KEYS[k]]); v = isFinite(v) ? Math.max(0, Math.min(1, v)) : 0; m[k] += String.fromCharCode(65 + Math.round(v * 20)); });
        var nn = parseInt(r.resSeq, 10); if (prev == null || nn !== prev + 1) num.push([c, nn]); prev = nn;
      });
      var el = tmSpans(rws, thAB[s]).map(function (t) { var cs = []; for (var q = t.a; q <= t.b; q++) if (idx[q] != null) cs.push(idx[q]); return cs.length ? [Math.min.apply(null, cs), Math.max.apply(null, cs), t.lbl, t.half ? 'h' : t.k === 'H' ? 'T' : 'B'] : null; }).filter(Boolean);
      return { id: P[s], ch: ch[s], aa: aa, ss: ss, m: m, num: num, el: el };
    });
    var match = al.map(function (p) { if (p[0] < 0 || p[1] < 0) return ' '; var x = seqs[0][p[0]], y = seqs[1][p[1]]; return x === y ? '|' : B62(x, y) > 0 ? ':' : '\u00b7'; }).join('');
    var short = Math.min(seqs[0].length, seqs[1].length), weak = both < 0.5 * short || same < 0.2 * both;
    return { weak: weak, acc: P[0] + '_' + P[1], title: PID(P[0]) + ' chain ' + ch[0] + ' and ' + PID(P[1]) + ' chain ' + ch[1], kind: 'pair', start: 1, seq: match, rows: rows, same: same, both: both, al: al, P: P };
  }

  /* ---------- search by sequence: every simulated chain's sequence (data/seqs.json), a 3-mer pre-filter, then alignment ---------- */
  var SEQS = null;
  function seqData() { if (!SEQS) SEQS = getJSON('data/seqs.json').catch(function (e) { SEQS = null; throw e; }); return SEQS; }
  function cleanSeq(t) {
    t = String(t || '').split(/\r?\n/).filter(function (l) { return l.charAt(0) !== '>'; }).join('');
    return t.toUpperCase().replace(/[^A-Z]/g, '');
  }
  function seqSearch(q, data, max) {
    var K = 3, set = {}, n = 0, i;
    for (i = 0; i + K <= q.length; i++) { var k = q.substr(i, K); if (!set[k]) { set[k] = 1; n++; } }
    var cand = [];
    data.s.forEach(function (s, j) {
      var hit = 0, seen = {};
      for (var p = 0; p + K <= s.length; p++) { var k2 = s.substr(p, K); if (set[k2] && !seen[k2]) { seen[k2] = 1; hit++; } }
      if (hit >= Math.min(4, n)) cand.push([hit / Math.sqrt(Math.max(1, Math.min(n, s.length))), j]);
    });
    cand.sort(function (a, b) { return b[0] - a[0]; });
    return cand.slice(0, 80).map(function (c) {
      var s = data.s[c[1]], al = pairAlign(q, s), same = 0, both = 0, sc = 0, qa = 1e9, qb = -1;
      al.forEach(function (p) { if (p[0] >= 0 && p[1] >= 0) { both++; sc += B62(q[p[0]], s[p[1]]); if (q[p[0]] === s[p[1]]) same++; qa = Math.min(qa, p[0]); qb = Math.max(qb, p[0]); } });
      /* against the same chain shuffled (same composition, no shared ancestry), five times: a real match scores far above */
      var seed = 7 + c[1], sh = [], arr = s.split('');
      for (var t = 0; t < 5; t++) {
        for (var k = arr.length - 1; k > 0; k--) { seed = (seed * 1103515245 + 12345) % 2147483648; var x = seed % (k + 1), tmp = arr[k]; arr[k] = arr[x]; arr[x] = tmp; }
        var rs = arr.join(''), rsc = 0; pairAlign(q, rs).forEach(function (p) { if (p[0] >= 0 && p[1] >= 0) rsc += B62(q[p[0]], rs[p[1]]); }); sh.push(rsc);
      }
      var mu = sh.reduce(function (a, b) { return a + b; }, 0) / sh.length, sd = Math.sqrt(sh.reduce(function (a, b) { return a + (b - mu) * (b - mu); }, 0) / sh.length) || 1;
      return { j: c[1], seq: s, al: al, same: same, both: both, score: sc, z: (sc - mu) / Math.max(sd, 5), sig: (sc - mu) / Math.max(sd, 5) >= 10, id: both ? same / both : 0, cov: both / q.length, where: data.w[c[1]].split(';').map(function (x) { var y = x.split(' '); return [y[0], y[1].split(',')]; }) };
    }).filter(function (h) { return h.sig && h.both >= 10; }).sort(function (a, b) { return b.score - a.score; }).slice(0, max || 30);
  }
  /* your sequence and one chain, in the alignment panel; your sequence has no contacts, so it is drawn plain */
  function queryPair(q, pdb, ch, rows, th) {
    var s = rows.map(function (r) { return AA1[r.resName] || 'X'; }).join(''), al = pairAlign(q, s), same = 0, both = 0;
    al.forEach(function (p) { if (p[0] >= 0 && p[1] >= 0) { both++; if (q[p[0]] === s[p[1]]) same++; } });
    var none = {}; Object.keys(PAIR_KEYS).forEach(function (k) { none[k] = ''; });
    var qa = '', qn = [], prev = null;
    al.forEach(function (p, c) { if (p[0] < 0) { qa += '-'; prev = null; return; } qa += q[p[0]]; if (prev == null || p[0] !== prev + 1) qn.push([c, p[0] + 1]); prev = p[0]; });
    Object.keys(none).forEach(function (k) { none[k] = qa.replace(/[^-]/g, 'A'); });
    var hit, idx = {}, aa = '', ss = '', m = {}, num = [], pv = null;
    Object.keys(PAIR_KEYS).forEach(function (k) { m[k] = ''; });
    al.forEach(function (p, c) {
      var i = p[1];
      if (i < 0) { aa += '-'; ss += '-'; Object.keys(PAIR_KEYS).forEach(function (k) { m[k] += '-'; }); pv = null; return; }
      var r = rows[i]; idx[i] = c; aa += AA1[r.resName] || 'X'; ss += isHelix(r.DSSP) ? 'H' : isStrand(r.DSSP) ? 'E' : 'C';
      Object.keys(PAIR_KEYS).forEach(function (k) { var v = parseFloat(r[PAIR_KEYS[k]]); v = isFinite(v) ? Math.max(0, Math.min(1, v)) : 0; m[k] += String.fromCharCode(65 + Math.round(v * 20)); });
      var nn = parseInt(r.resSeq, 10); if (pv == null || nn !== pv + 1) num.push([c, nn]); pv = nn;
    });
    var el = tmSpans(rows, th).map(function (t) { var cs = []; for (var k = t.a; k <= t.b; k++) if (idx[k] != null) cs.push(idx[k]); return cs.length ? [Math.min.apply(null, cs), Math.max.apply(null, cs), t.lbl, t.half ? 'h' : t.k === 'H' ? 'T' : 'B'] : null; }).filter(Boolean);
    hit = { id: pdb, ch: ch, aa: aa, ss: ss, m: m, num: num, el: el };
    var match = al.map(function (p) { if (p[0] < 0 || p[1] < 0) return ' '; var x = q[p[0]], y = s[p[1]]; return x === y ? '|' : B62(x, y) > 0 ? ':' : '·'; }).join('');
    return { kind: 'pair', acc: 'query_' + pdb, title: 'Your sequence and ' + PID(pdb) + ' chain ' + ch, start: 1, seq: match, same: same, both: both, al: al, P: ['query', pdb], weak: false,
      rows: [{ id: 'query', ch: '', q: true, aa: qa, ss: qa.replace(/./g, '-'), m: none, num: qn, el: [] }, hit] };
  }
  /* one entry's chain, with its thinning, turned over if the entry is shown flipped */
  function chainRows(pdb, ch) {
    return Promise.all([chainData(simBase(pdb)), getJSON('data/entries/' + pdb + '.json').catch(function () { return {}; })]).then(function (res) {
      var d = res[0], rec = res[1], rows = d && d.csv ? chainRows(d.csv.rows, ch) : [];
      var th = rec.sim && rec.sim.thinning; if (typeof th === 'string') { try { th = JSON.parse(th.replace(/'/g, '"')); } catch (e) { th = null; } }
      if (isFlip(pdb)) { rows = flipRows(rows); th = flipTh(th); }
      return { pdb: pdb, ch: ch, rows: rows, th: th };
    });
  }
  /* the closest chains placed on your sequence, and their mean contact for each of your residues */
  function queryMap(q, got) {
    var L = q.length, keys = Object.keys(PAIR_KEYS), sum = {}, cnt = [], ssc = [];
    keys.forEach(function (k) { sum[k] = new Float64Array(L); });
    for (var c = 0; c < L; c++) { cnt.push(0); ssc.push({}); }
    var rows = got.filter(function (g) { return g.rows.length; }).map(function (g) {
      var s = g.rows.map(function (r) { return AA1[r.resName] || 'X'; }).join(''), al = pairAlign(q, s), at = {}, idx = {};
      al.forEach(function (p) { if (p[0] >= 0 && p[1] >= 0) at[p[0]] = p[1]; });
      var aa = '', ss = '', m = {}, num = [], pv = null;
      keys.forEach(function (k) { m[k] = ''; });
      for (var c = 0; c < L; c++) {
        var i = at[c];
        if (i == null) { aa += '-'; ss += '-'; keys.forEach(function (k) { m[k] += '-'; }); pv = null; continue; }
        var r = g.rows[i], sc = isHelix(r.DSSP) ? 'H' : isStrand(r.DSSP) ? 'E' : 'C'; idx[i] = c;
        aa += AA1[r.resName] || 'X'; ss += sc; cnt[c]++; ssc[c][sc] = (ssc[c][sc] || 0) + 1;
        keys.forEach(function (k) { var v = parseFloat(r[PAIR_KEYS[k]]); v = isFinite(v) ? Math.max(0, Math.min(1, v)) : 0; sum[k][c] += v; m[k] += String.fromCharCode(65 + Math.round(v * 20)); });
        var nn = parseInt(r.resSeq, 10); if (pv == null || nn !== pv + 1) num.push([c, nn]); pv = nn;
      }
      var el = tmSpans(g.rows, g.th).map(function (t) { var cs = []; for (var k = t.a; k <= t.b; k++) if (idx[k] != null) cs.push(idx[k]); return cs.length ? [Math.min.apply(null, cs), Math.max.apply(null, cs), t.lbl, t.half ? 'h' : t.k === 'H' ? 'T' : 'B'] : null; }).filter(Boolean);
      return { id: g.pdb, ch: g.ch, aa: aa, ss: ss, m: m, num: num, el: el };
    });
    var avg = { id: 'query', ch: '', avg: true, aa: q, ss: '', m: {}, num: [[0, 1]], el: [], k: cnt };
    keys.forEach(function (k) { avg.m[k] = ''; });
    for (c = 0; c < L; c++) {
      var best = 'C', bn = 0; Object.keys(ssc[c]).forEach(function (x) { if (ssc[c][x] > bn) { bn = ssc[c][x]; best = x; } });
      avg.ss += cnt[c] ? best : 'C';
      keys.forEach(function (k) { avg.m[k] += cnt[c] ? String.fromCharCode(65 + Math.round(sum[k][c] / cnt[c] * 20)) : 'A'; });
    }
    return { kind: 'query', acc: 'query', title: 'Your sequence', start: 1, seq: q, rows: [avg].concat(rows) };
  }
  function pageSeqSearch() {
    var st = { alnOv: 2, alnTrack: true }, q = sessGet('seq-q') || '';
    show('search/text', '<div class="stack"><div class="pagehead">' + crumbs([['Home', href('home')], ['Search', href('search/text')], ['By sequence', null]]) + '<h1>Search by sequence</h1><p class="muted" style="max-width:46rem">Paste a protein sequence (plain or FASTA) to find the simulated chains most like it. Every chain in the database is searched in your browser: chains sharing short stretches with yours are aligned to it in full and ranked by alignment score. Open a match to see your sequence aligned against it, coloured by that chain\'s contacts in the simulation.</p></div>' +
      '<section class="panel stack"><textarea class="field" id="sq" rows="6" spellcheck="false" placeholder="&gt;my protein&#10;MPPMLSGLLARLVKLLLGRHGSALHWRAAGAATVLLVIVLLAGSYLAVLAERGAPGAQLITYPRALWWSVETATTVGYGDLYPVTLWGRLVAVVVMVAGITSFGLVTAALATWFVGREQERRGHFVRHSEKAAEEAYTRTTRALHERFDRLERMLDDNRR" style="width:100%;font-family:var(--mono, monospace);font-size:.85rem"></textarea>' +
      '<div class="btns"><button type="button" class="btn" id="sq-go">Search</button><button type="button" class="btn ghost" id="sq-ex">Try KcsA</button><span class="small muted" id="sq-msg"></span></div></section>' +
      '<div id="sq-out"></div><div id="sq-aln"></div></div>', 'Search by sequence');
    var ta = document.getElementById('sq'), msg = document.getElementById('sq-msg'), out = document.getElementById('sq-out');
    ta.value = q;
    function run() {
      var s = cleanSeq(ta.value); sessSet('seq-q', ta.value);
      if (s.length < 10) { msg.textContent = 'Paste a sequence of at least 10 residues.'; return; }
      msg.textContent = 'Searching ' + (SEQS ? '' : '(loading the sequences first) ') + '…'; out.innerHTML = ''; document.getElementById('sq-aln').innerHTML = '';
      seqData().then(function (data) {
        setTimeout(function () {
          var t0 = performance.now(), hits = seqSearch(s, data, 30);
          msg.textContent = num(data.s.length) + ' distinct chain sequences searched in ' + Math.round(performance.now() - t0) + ' ms.';
          if (!hits.length) { out.innerHTML = '<section class="panel"><p class="muted">No simulated chain is similar enough to your sequence.</p></section>'; return; }
          var close = hits.filter(function (h) { return h.id >= 0.3 && h.cov >= 0.5; }).slice(0, 12);   /* cov: share of your residues aligned */
          out.innerHTML = '<section class="panel stack"><h2>Closest chains</h2><div class="scroll"><table class="tbl sq-tbl"><thead><tr><th>Entries</th><th>Identity</th><th>Of your sequence</th><th>Aligned</th><th>Score</th><th>Z</th><th></th></tr></thead><tbody>' +
            hits.map(function (h, k) {
              var first = h.where[0], more = h.where.length - 1, t = byId[first[0]] ? pdbTitle(byId[first[0]][1], first[0]) : '';
              return '<tr><td><a href="' + refHref('PDB', first[0]) + '/chain/' + enc(first[1][0]) + '"><b>' + PID(first[0]) + '</b> ' + esc(first[1].join(', ')) + '</a>' + (more ? ' <span class="small muted">and ' + more + ' more ' + (more === 1 ? 'entry' : 'entries') + '</span>' : '') + '<div class="small muted">' + esc(t) + '</div></td>' +
                '<td>' + Math.round(h.id * 100) + '%</td><td>' + Math.round(h.cov * 100) + '%</td><td>' + num(h.both) + '</td><td>' + num(h.score) + '</td><td>' + Math.round(h.z) + '</td><td><button type="button" class="btn ghost" data-sqh="' + k + '">Align</button></td></tr>';
            }).join('') + '</tbody></table></div>' + (close.length ? '<p><button type="button" class="btn" id="sq-map">Map contacts onto your sequence</button> <span class="small muted">from the ' + close.length + ' closest chains (at least 30% identical over half your sequence)</span></p>' : '<p class="small muted">No chain is close enough (30% identical over half your sequence) to map contacts onto yours.</p>') + '<p class="small muted">Identity: identical residues as a share of the aligned residues. Of your sequence: the share of your residues aligned to it. Score: BLOSUM62 total over the aligned residues; Z: how many standard deviations the score is above the same chain shuffled; only chains with Z of 10 or more are listed, which removes chance matches between hydrophobic membrane segments. Each row is one distinct sequence; identical chains in other entries are counted under it.</p></section>';
          each('[data-sqh]', function (b) { b.addEventListener('click', function () { openHit(hits[+b.getAttribute('data-sqh')]); }); });
          var mb = document.getElementById('sq-map');
          if (mb) mb.addEventListener('click', function () {
            var host = document.getElementById('sq-aln'); mb.disabled = true;
            host.innerHTML = '<p class="muted">Loading ' + close.length + ' chains\u2026</p>';
            Promise.all(close.map(function (h) { return chainRows(h.where[0][0], h.where[0][1][0]).catch(function () { return { rows: [] }; }); })).then(function (got) {
              mb.disabled = false;
              if (!got.some(function (g) { return g.rows.length; })) { host.innerHTML = '<p class="muted">The per-residue files could not be loaded from file storage.</p>'; return; }
              st.aln = queryMap(s, got); st.alnTrack = true;
              function paint() { host.innerHTML = alignPanel(st.aln, st); alignWire(st.aln, st, paint); }
              paint(); host.scrollIntoView({ behavior: 'smooth', block: 'start' });
            });
          });
        }, 20);
      }).catch(function () { msg.textContent = 'The sequence file could not be loaded.'; });
      function openHit(h) {
        var pdb = h.where[0][0], ch = h.where[0][1][0], host = document.getElementById('sq-aln');
        host.innerHTML = '<p class="muted">Loading ' + PID(pdb) + ' chain ' + esc(ch) + '…</p>';
        chainRows(pdb, ch).then(function (g) {
          var rows = g.rows, th = g.th;
          if (!rows.length) { host.innerHTML = '<p class="muted">The per-residue file for this chain could not be loaded from file storage.</p>'; return; }
          st.aln = queryPair(s, pdb, ch, rows, th);
          function paint() { host.innerHTML = alignPanel(st.aln, st); alignWire(st.aln, st, paint); }
          paint(); host.scrollIntoView({ behavior: 'smooth', block: 'start' });
        });
      }
    }
    document.getElementById('sq-go').addEventListener('click', run);
    document.getElementById('sq-ex').addEventListener('click', function () { ta.value = '>KcsA (UniProt P0A334)\nMPPMLSGLLARLVKLLLGRHGSALHWRAAGAATVLLVIVLLAGSYLAVLAERGAPGAQLITYPRALWWSVETATTVGYGDLYPVTLWGRLVAVVVMVAGITSFGLVTAALATWFVGREQERRGHFVRHSEKAAEEAYTRTTRALHERFDRLERMLDDNRR'; run(); });
    ta.addEventListener('keydown', function (e) { if (e.key === 'Enter' && (e.metaKey || e.ctrlKey)) run(); });
    if (cleanSeq(q).length >= 10) run();
  }

  /* a structure's secondary structure as a one-line diagram, with its membrane elements labelled (TM1, HH1, β1):
     marks for columns c0..c1, drawn by each of the canvas, PDF and SVG */
  function alnTrack(r, c0, c1) {
    var out = [], a = null, k = null;
    for (var c = c0; c <= c1 + 1; c++) {
      var s = c <= c1 ? r.ss[c] : '-';
      if (s !== k || s === '-') { if (k && k !== '-') out.push({ t: k === 'H' ? 'helix' : k === 'E' ? 'strand' : 'line', a: a, b: c - 1 }); a = c; k = s; }
    }
    (r.el || []).forEach(function (e) { var x = Math.max(e[0], c0), y = Math.min(e[1], c1); if (x <= y) out.push({ t: 'el', a: x, b: y, lab: e[2], kd: e[3], tip: e[1] <= c1 }); });
    return out;
  }
  var TRK = { helixSoft: 'color-mix(in oklab, var(--ss-helix) 35%, var(--surface))', strandSoft: 'color-mix(in oklab, var(--ss-strand) 40%, var(--surface))', half: 'color-mix(in oklab, var(--ss-helix) 55%, var(--surface))' };
  /* draws the marks with a small drawing interface: line(x0, x1, y), box(x, y, w, h, fill, round), tri(x0, y0, x1, y1, x2, y2, fill), text(s, x, y, size, fill, bold) */
  function trackPaint(marks, X, cw, y, rh, D) {
    marks.forEach(function (m) {
      var x = X(m.a), w = (m.b - m.a + 1) * cw, cy = y + rh / 2;
      if (m.t === 'line') D.line(x, x + w, cy);
      else if (m.t === 'helix') D.box(x + cw * 0.1, cy - rh * 0.22, w - cw * 0.2, rh * 0.44, TRK.helixSoft, true);
      else if (m.t === 'strand') { D.box(x, cy - rh * 0.14, Math.max(0, w - cw * 0.9), rh * 0.28, TRK.strandSoft, false); D.tri(x + w - cw * 0.9, cy - rh * 0.3, x + w, cy, x + w - cw * 0.9, cy + rh * 0.3, TRK.strandSoft); }
    });
    marks.forEach(function (m) {
      if (m.t !== 'el') return;
      var x = X(m.a), w = (m.b - m.a + 1) * cw, cy = y + rh / 2, dark = m.kd !== 'h';
      if (m.kd === 'B') { var tw = m.tip ? cw * 1.2 : 0; D.box(x, cy - rh * 0.26, w - tw, rh * 0.52, 'var(--ss-strand)', false); if (m.tip) D.tri(x + w - tw, cy - rh * 0.42, x + w, cy, x + w - tw, cy + rh * 0.42, 'var(--ss-strand)'); }
      else D.box(x, cy - rh * 0.36, w, rh * 0.72, m.kd === 'h' ? TRK.half : 'var(--ss-helix)', true);
      if (w > m.lab.length * rh * 0.42 + 2) D.text(m.lab, x + w / 2, cy, rh * 0.6, dark ? '#ffffff' : 'var(--ink)', true);
    });
  }
  function alignPanel(d, st) {
    var n = d.rows.filter(function (r) { return !r.cons; }).length, a = d.start, b = d.start + d.seq.length - 1;
    return '<section class="panel stack aln-panel"><h2>' + (alnPair(d) ? 'Sequence alignment' : alnQuery(d) ? 'Contacts mapped onto your sequence' : 'Structures aligned') + '</h2><p class="small muted" style="max-width:52rem">' + (alnPair(d) ? 'The two chains aligned by sequence in your browser: ' + Math.round(100 * d.same / Math.max(1, d.both)) + '% identical over ' + num(d.both) + ' aligned residues.' + (d.weak ? ' <b>These sequences share too little for the alignment to mean much</b>; the plots below compare them by position along each chain instead.' : '') + ' Residues that differ are outlined; the Match row marks identical (|) and similar (:) pairs. Each chain has its structure diagram above it.' : alnQuery(d) ? 'Your sequence with the ' + num(n - 1) + ' closest simulated chains (at least 30% identical over half your sequence) placed on it; residues they have beyond yours are left out. The top row gives each of your residues the average contact of the residues aligned to it, its structure the most common among them: a prediction of how your protein sits in a membrane, as good as the matches are close.' : alnPf(d) ? 'The simulated chains of ' + num(n) + ' structures in this family, aligned on the Pfam profile (positions ' + a + '–' + b + '; residues the profile has no position for are left out, and each structure contributes its best-matching domain). Rows of the same protein sit together.' : 'The simulated chain of ' + num(n) + ' structures of ' + esc(d.title || d.acc) + ', aligned on its UniProt sequence (residues ' + a + '–' + b + ').') + (alnPair(d) ? '' : ' Each row is one structure; the logo shows the residues at each position, stacked by how often they occur, with the height of each column the average contact across the structures (for secondary structure, how conserved the residue is).' + (alnPf(d) ? '' : (alnQuery(d) ? ' Residues that differ from yours are outlined.' : ' Residues that differ from UniProt are outlined.'))) + ' Hover for detail; click a row to open that chain.</p>' +
      '<div class="aln-tools"><div class="seg" role="group" aria-label="Colour by">' + ALN_OV.map(function (o, i) { return '<button type="button" data-aov="' + i + '" aria-pressed="' + (i === st.alnOv) + '">' + o[0] + '</button>'; }).join('') + '</div><label class="small aln-trk"><input type="checkbox" id="aln-track"' + (st.alnTrack ? ' checked' : '') + '> Structure diagrams</label><span id="aln-dl"></span></div>' +
      (st.alnOv ? '<div class="ct-key" aria-hidden="true"><span>0%</span><i class="seq-key"></i><span>100%</span></div>' : '<div class="ct-key aln-sskey" aria-hidden="true"><span><i class="h"></i>Helix</span><span><i class="e"></i>Strand</span><span><i class="c"></i>Other</span></div>') +
      '<div class="aln-scroll" id="aln-scroll"><div class="aln-head"><div class="aln-corner small muted">' + alnRefName(d) + '</div><canvas id="aln-logo"></canvas></div>' +
      '<div class="aln-body"><div class="aln-labs">' + d.rows.map(function (r) { return r.cons ? '<a class="aln-cons" style="height:' + (st.alnTrack ? 2 : 1) * ALN_RH + 'px"><b>Consensus</b> <span class="muted">' + (alnPf(d) ? 'by protein' : 'mean') + '</span></a>' : r.q || r.avg ? '<a style="height:' + (st.alnTrack ? 2 : 1) * ALN_RH + 'px"><b>Your sequence</b>' + (r.avg ? ' <span class="muted">mean</span>' : '') + '</a>' : '<a href="' + refHref('PDB', r.id) + '/chain/' + enc(r.ch) + '" style="height:' + (st.alnTrack ? 2 : 1) * ALN_RH + 'px">' + PID(r.id) + ' <span class="muted">' + esc(r.ch) + '</span></a>'; }).join('') + '</div><div id="aln-grid" class="aln-grid"></div></div></div></section>';
  }
  /* after the panel is on the page: draw it, keep its scroll place, and wire its buttons; redo() repaints the page */
  function alignWire(d, st, redo) {
    var sc = document.getElementById('aln-scroll'); if (sc && st.alnX != null) { sc.scrollLeft = st.alnX; sc.scrollTop = st.alnY; }
    if (sc) sc.addEventListener('scroll', function () { st.alnX = sc.scrollLeft; st.alnY = sc.scrollTop; var p = document.getElementById('res-pop'); if (p) p.hidden = true; }, { passive: true });
    alignDraw(d, st);
    var tk = document.getElementById('aln-track'); if (tk) tk.addEventListener('change', function () { st.alnTrack = tk.checked; redo(); });
    var ad = document.getElementById('aln-dl'), akey = ALN_OV[st.alnOv][1];
    if (ad) { var aitems = [['Alignment as SVG', function () { alnSvgFile(d, akey, st.alnTrack); }], ['Alignment as PDF (A4, 100 residues a line)', function () { return alnPdfFile(d, akey, st.alnTrack); }], ['Alignment as FASTA', function () { alnFastaFile(d); }]]; ad.innerHTML = dlMenu(aitems); dlWire(ad, aitems); }
    each('[data-aov]', function (b) { b.addEventListener('click', function () { st.alnOv = +b.getAttribute('data-aov'); redo(); }); });
  }
  function alignDraw(d, st) {
    var logo = document.getElementById('aln-logo'), grid = document.getElementById('aln-grid'); if (!logo || !grid) return;
    var key = ALN_OV[st.alnOv][1], L = d.seq.length, N = d.rows.length, W = L * ALN_CW;
    /* canvases have size limits (Safari on iPhone and iPad: about 16 million pixels each; any browser: 32,767 across),
       so the grid is drawn in bands of rows, and the resolution is lowered only when a canvas would be too wide */
    var dpr = Math.max(1, Math.min(window.devicePixelRatio || 1, 32000 / Math.max(1, W)));
    var probe = document.createElement('i'); probe.style.display = 'none'; document.body.appendChild(probe);
    var CSSC = {}; function css(v) { if (!CSSC[v]) { probe.style.color = v; CSSC[v] = getComputedStyle(probe).color; } return CSSC[v]; }
    var heat = []; for (var k = 0; k <= 20; k++) heat.push(css(heatCss(k)));
    var C = { helix: css('var(--ss-helix)'), strand: css('var(--ss-strand)'), coil: css('var(--line)'), ink: css('var(--ink)'), muted: css('var(--muted)'), line: css('var(--line)'), sel: css('var(--sel)') };
    function size(cv, w, h) { cv.width = Math.round(w * dpr); cv.height = Math.round(h * dpr); cv.style.width = w + 'px'; cv.style.height = h + 'px'; var x = cv.getContext('2d'); x.setTransform(dpr, 0, 0, dpr, 0, 0); return x; }
    /* the grid */
    var TR = st.alnTrack ? 1 : 0, RHH = (TR + 1) * ALN_RH, ff = getComputedStyle(document.body).fontFamily;
    var font = '600 8.5px ' + ff, g = null;
    var band = Math.max(1, Math.floor(12e6 / (W * RHH * dpr * dpr)));
    grid.innerHTML = ''; grid.style.width = W + 'px';
    var CD = {
      line: function (x0, x1, y) { g.fillStyle = C.muted; g.fillRect(x0, y - 0.5, x1 - x0, 1); },
      box: function (x, y, w, h, f, round) { g.fillStyle = css(f); g.beginPath(); if (round && g.roundRect) g.roundRect(x, y, w, h, h / 2.2); else g.rect(x, y, w, h); g.fill(); },
      tri: function (a, b, c2, d2, e2, f2, f) { g.fillStyle = css(f); g.beginPath(); g.moveTo(a, b); g.lineTo(c2, d2); g.lineTo(e2, f2); g.closePath(); g.fill(); },
      text: function (t, x, y, sz, f) { g.fillStyle = css(f); g.font = '700 ' + sz + 'px ' + ff; g.fillText(t, x, y + 0.5); g.font = font; }
    };
    d.rows.forEach(function (r, i) {
      var j = i % band;
      if (!j) { var cv = document.createElement('canvas'); grid.appendChild(cv); g = size(cv, W, Math.min(band, N - i) * RHH); g.font = font; g.textAlign = 'center'; g.textBaseline = 'middle'; }
      if (TR) trackPaint(alnTrack(r, 0, L - 1), function (c) { return c * ALN_CW; }, ALN_CW, j * RHH, ALN_RH, CD);
      var y = j * RHH + TR * ALN_RH, m = key === 'ss' ? null : r.m[key];
      for (var c = 0; c < L; c++) {
        var aa = r.aa[c]; if (aa === '-') continue;
        var x = c * ALN_CW, dark = false;
        if (r.q) { g.fillStyle = C.coil; }
        else if (key === 'ss') { var s2 = r.ss[c]; g.fillStyle = s2 === 'H' ? C.helix : s2 === 'E' ? C.strand : C.coil; dark = s2 !== 'C'; }
        else { var lv = m.charCodeAt(c) - 65; g.fillStyle = heat[lv]; dark = lv > 9; }
        g.fillRect(x + 0.5, y + 0.5, ALN_CW - 1, ALN_RH - 1);
        if (alnDiffers(d, aa, c)) { g.strokeStyle = C.ink; g.lineWidth = 1.2; g.strokeRect(x + 1.1, y + 1.1, ALN_CW - 2.2, ALN_RH - 2.2); }
        g.fillStyle = dark ? '#fff' : C.ink; g.fillText(aa, x + ALN_CW / 2, y + ALN_RH / 2 + 0.5);
      }
    });
    /* the logo and the UniProt numbering under it (two chains: the numbering only) */
    var LH = alnPair(d) ? 14 : ALN_LH;
    var RL = 18, lg = size(logo, W, LH + RL + 5), big = 40; lg.translate(0, 5);
    lg.font = '700 ' + big + 'px ' + getComputedStyle(document.body).fontFamily; lg.textBaseline = 'alphabetic'; lg.textAlign = 'left';
    var COL = function (a) { return aaCol(a, C.ink); };
    var capH = big * 0.72;
    for (var c = 0; c < (alnPair(d) ? 0 : L); c++) {
      var cnt = {}, tot = 0, sum = 0, nv = 0;
      d.rows.forEach(function (r) { var aa = r.aa[c]; if (aa === '-' || r.cons) return; cnt[aa] = (cnt[aa] || 0) + 1; tot++; if (key !== 'ss') { var v = alnLevel(r.m[key][c]); if (v != null) { sum += v; nv++; } } });
      if (!tot) continue;
      var order = Object.keys(cnt).sort(function (p, q) { return cnt[p] - cnt[q]; });
      var H = (key === 'ss' ? cnt[order[order.length - 1]] / tot : (nv ? sum / nv : 0)) * LH, y = LH;
      order.forEach(function (aa) {
        var h = H * cnt[aa] / tot; if (h < 0.8) { y -= h; return; }
        var w = lg.measureText(aa).width;
        lg.save(); lg.translate(c * ALN_CW + 0.5, y); lg.scale((ALN_CW - 1) / w, h / capH); lg.fillStyle = COL(aa); lg.fillText(aa, 0, 0); lg.restore();
        y -= h;
      });
    }
    if (alnPair(d)) { lg.fillStyle = C.ink; lg.font = '700 10px ' + getComputedStyle(document.body).fontFamily; lg.textAlign = 'center'; lg.textBaseline = 'middle'; for (var q = 0; q < L; q++) if (d.seq[q] !== ' ') lg.fillText(d.seq[q], q * ALN_CW + ALN_CW / 2, LH / 2); }
    lg.fillStyle = C.muted; lg.font = '9px ' + getComputedStyle(document.body).fontFamily; lg.textAlign = 'center'; lg.textBaseline = 'top';
    lg.fillRect(0, LH + 0.5, W, 0.6);
    for (c = 0; c < L; c++) { var u = d.start + c; if (u % 10 === 0) { lg.fillRect(c * ALN_CW + ALN_CW / 2, LH, 0.8, 4); lg.fillText(String(u), c * ALN_CW + ALN_CW / 2, LH + 5); } }
    if (probe.parentNode) probe.parentNode.removeChild(probe);
    /* detail on hover; a click opens the chain */
    var pop = document.getElementById('res-pop');
    if (!pop) { pop = document.createElement('div'); pop.id = 'res-pop'; pop.className = 'res-pop'; pop.setAttribute('role', 'status'); document.body.appendChild(pop); }
    function bars(vals) { return ALN_OV.slice(1).map(function (o) { var v = vals[o[1]]; return v == null ? '' : '<div class="rc-row"><span>' + o[0] + '</span><i><b style="width:' + Math.round(v * 100) + '%"></b></i><span>' + Math.round(v * 100) + '%</span></div>'; }).join(''); }
    function place(e) { pop.hidden = false; var w = pop.offsetWidth, hh = pop.offsetHeight, x = e.clientX - w / 2, y = e.clientY - hh - 14; if (y < 8) y = e.clientY + 16; pop.style.left = Math.max(8, Math.min(x, innerWidth - w - 8)) + 'px'; pop.style.top = y + 'px'; }
    function at(e, cv) { var b = cv.getBoundingClientRect(), yy = e.clientY - b.top; return [Math.floor((e.clientX - b.left) / ALN_CW), Math.floor(yy / RHH), TR && yy % RHH < ALN_RH]; }
    grid.onmousemove = function (e) {
      var p = at(e, grid), c = p[0], r = d.rows[p[1]]; if (!r || c < 0 || c >= L || r.aa[c] === '-') { pop.hidden = true; grid.style.cursor = ''; return; }
      if (r.q) { if (p[2]) { pop.hidden = true; return; } pop.innerHTML = '<b>Your sequence \u00b7 ' + esc(r.aa[c]) + alnResNum(r, c) + '</b>'; grid.style.cursor = ''; place(e); return; }
      if (r.cons) {
        if (p[2]) { var ce = r.el.filter(function (x) { return c >= x[0] && c <= x[1]; })[0]; if (!ce) { pop.hidden = true; return; } pop.innerHTML = '<b>Consensus \u00b7 ' + esc(ce[2]) + '</b> <span class="muted">positions ' + (d.start + ce[0]) + '\u2013' + (d.start + ce[1]) + ', where most structures have it</span>'; grid.style.cursor = ''; place(e); return; }
        var cvv = {}; ALN_OV.slice(1).forEach(function (o) { cvv[o[1]] = r.mean[o[1]][c]; });
        pop.innerHTML = '<b>Consensus \u00b7 ' + esc(r.aa[c]) + (d.start + c) + '</b> <span class="muted">' + Math.round(100 * r.cv[c]) + '% conserved' + (alnPf(d) ? ' (by protein)' : '') + ' \u00b7 ' + r.k[c] + ' of ' + r.n + ' structures' + (isFinite(r.z[c]) ? ' \u00b7 ' + (r.z[c] > 0 ? '+' : '') + r.z[c].toFixed(0) + ' \u00c5' : '') + '</span>' + bars(cvv) +
          '<div class="small muted">Spread (SD) of lipid contact: \u00b1' + Math.round(100 * r.sd.lipids[c]) + '%</div>';
        grid.style.cursor = ''; place(e); return;
      }
      if (r.avg) { if (p[2]) { pop.hidden = true; return; } var va = {}; ALN_OV.slice(1).forEach(function (o) { va[o[1]] = alnLevel(r.m[o[1]][c]); }); pop.innerHTML = '<b>Your sequence \u00b7 ' + esc(r.aa[c]) + (c + 1) + '</b> <span class="muted">mean of the ' + (r.k[c] || 0) + ' residues aligned to it</span>' + bars(va); grid.style.cursor = ''; place(e); return; }
      if (p[2]) {
        var el = (r.el || []).filter(function (x) { return c >= x[0] && c <= x[1]; })[0], k0 = c, k1 = c, s0 = r.ss[c];
        while (k0 > 0 && r.ss[k0 - 1] === s0) k0--; while (k1 < L - 1 && r.ss[k1 + 1] === s0) k1++;
        var n0 = alnResNum(r, el ? el[0] : k0), n1 = alnResNum(r, el ? el[1] : k1);
        pop.innerHTML = '<b>' + PID(r.id) + ' ' + esc(r.ch) + (el ? ' \u00b7 ' + esc(el[2]) : '') + '</b> <span class="muted">' + (el ? { T: 'transmembrane helix', h: 'half helix', B: 'transmembrane strand' }[el[3]] : s0 === 'H' ? 'helix' : s0 === 'E' ? 'strand' : 'loop') + (n0 != null && n1 != null ? ', residues ' + n0 + '\u2013' + n1 : '') + '</span>';
        grid.style.cursor = 'pointer'; place(e); return;
      }
      grid.style.cursor = 'pointer';
      var vals = {}; ALN_OV.slice(1).forEach(function (o) { vals[o[1]] = alnLevel(r.m[o[1]][c]); });
      var ss = r.ss[c] === 'H' ? 'Helix' : r.ss[c] === 'E' ? 'Strand' : 'Loop', n = alnResNum(r, c);
      pop.innerHTML = '<b>' + PID(r.id) + ' ' + esc(r.ch) + ' · ' + esc(r.aa[c]) + (n != null ? n : '') + '</b> <span class="muted">' + ss + (alnPf(d) ? ' · profile position ' + (d.start + c) + ', consensus ' + esc(d.seq[c]) : ' · UniProt ' + esc(d.seq[c]) + (d.start + c) + (r.aa[c] !== d.seq[c] ? ' (differs)' : '')) + '</span>' + bars(vals);
      place(e);
    };
    grid.onmouseleave = function () { pop.hidden = true; };
    grid.onclick = function (e) { var p = at(e, grid), r = d.rows[p[1]]; if (r && !r.q && !r.avg) location.hash = refHref('PDB', r.id).slice(1) + '/chain/' + enc(r.ch); };
    logo.onmousemove = function (e) {
      var b = logo.getBoundingClientRect(), c = Math.floor((e.clientX - b.left) / ALN_CW); if (c < 0 || c >= L) { pop.hidden = true; return; }
      var vals = {}, nr = 0, cnt = {};
      ALN_OV.slice(1).forEach(function (o) { var s3 = 0, k3 = 0; d.rows.forEach(function (r) { if (r.cons) return; var v = alnLevel(r.m[o[1]][c]); if (v != null) { s3 += v; k3++; } }); vals[o[1]] = k3 ? s3 / k3 : null; });
      d.rows.forEach(function (r) { if (!r.cons && r.aa[c] !== '-') { nr++; cnt[r.aa[c]] = (cnt[r.aa[c]] || 0) + 1; } });
      if (!nr) { pop.hidden = true; return; }
      pop.innerHTML = '<b>' + (alnPf(d) ? 'Profile position ' + (d.start + c) + ', consensus ' + esc(d.seq[c]) : 'UniProt ' + esc(d.seq[c]) + (d.start + c)) + '</b> <span class="muted">' + nr + ' of ' + N + ' structures · ' + Object.keys(cnt).sort(function (p, q) { return cnt[q] - cnt[p]; }).map(function (k) { return k + ' ' + cnt[k]; }).join(', ') + '</span>' + bars(vals) + '<div class="small muted" style="margin-top:.3rem">Average across the structures</div>';
      place(e);
    };
    logo.onmouseleave = function () { pop.hidden = true; };
  }

  /* ---------- downloads: plots as SVG, and as PDF on A4 pages (jsPDF and svg2pdf.js, loaded only when asked for) ---------- */
  var DL = {};
  function loadScript(src) { return new Promise(function (ok, no) { var s = document.createElement('script'); s.src = src; s.onload = ok; s.onerror = no; document.head.appendChild(s); }); }
  function pdfLibs() {
    if (!DL.libs) DL.libs = loadScript('vendor/jspdf.umd.min.js').then(function () { return Promise.all([loadScript('vendor/svg2pdf.umd.min.js'), loadScript('vendor/roboto-pdf.js')]); });
    return DL.libs;
  }
  function newPdf(landscape) {
    var doc = new window.jspdf.jsPDF({ unit: 'mm', format: 'a4', orientation: landscape ? 'landscape' : 'portrait', compress: true });
    doc.addFileToVFS('Roboto-Regular.ttf', window.MPM_ROBOTO.regular); doc.addFont('Roboto-Regular.ttf', 'Roboto', 'normal');
    doc.addFileToVFS('Roboto-Bold.ttf', window.MPM_ROBOTO.bold); doc.addFont('Roboto-Bold.ttf', 'Roboto', 'bold');
    doc.setFont('Roboto', 'normal');
    return doc;
  }
  function saveBlob(name, blob) {
    var a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name; document.body.appendChild(a); a.click();
    setTimeout(function () { URL.revokeObjectURL(a.href); a.remove(); }, 2000);
  }
  function slug(s) { return String(s).toLowerCase().replace(/[^a-z0-9]+/g, '-').replace(/^-|-$/g, ''); }
  /* any CSS colour (custom properties and color-mix included) as [r, g, b, alpha] in sRGB */
  var RGB = {};
  function rgbOf(c) {
    if (RGB[c]) return RGB[c];
    var p = DL.probe || (DL.probe = document.createElement('i')); p.style.display = 'none'; if (!p.parentNode) document.body.appendChild(p);
    p.style.color = ''; p.style.color = c; var cc = getComputedStyle(p).color;
    var cv = DL.cv || (DL.cv = document.createElement('canvas')); cv.width = cv.height = 1;
    var x = cv.getContext('2d', { willReadFrequently: true }); x.clearRect(0, 0, 1, 1); x.fillStyle = '#000'; x.fillStyle = cc; x.fillRect(0, 0, 1, 1);
    var d = x.getImageData(0, 0, 1, 1).data, a = d[3] / 255;
    /* the canvas stores colour multiplied by alpha; undo it */
    return (RGB[c] = a ? [Math.round(d[0] / a), Math.round(d[1] / a), Math.round(d[2] / a), a] : [0, 0, 0, 0]);
  }
  function hexOf(c) { var v = rgbOf(c); return '#' + v.slice(0, 3).map(function (n) { return ('0' + Math.min(255, n).toString(16)).slice(-2); }).join(''); }
  /* contact shading is linear, as in the 3D view: a residue in contact 30% of the time is 30% of the way to full colour */
  function heatCss(k) { return 'color-mix(in oklab, var(--heat-pos) ' + Math.round(k / 20 * 100) + '%, var(--surface))'; }
  /* a copy of an on-page SVG that stands alone: computed styles written in as attributes, colours as hex */
  var SPROPS = ['fill', 'stroke', 'fill-opacity', 'stroke-opacity', 'stroke-width', 'stroke-dasharray', 'stroke-linecap', 'stroke-linejoin', 'opacity', 'font-size', 'font-weight', 'font-style', 'text-anchor', 'dominant-baseline'];
  function flatSvg(svg) {
    var out = svg.cloneNode(true), src = [svg].concat([].slice.call(svg.querySelectorAll('*'))), dst = [out].concat([].slice.call(out.querySelectorAll('*'))), drop = [];
    src.forEach(function (e, i) {
      var d = dst[i], cs = getComputedStyle(e);
      if (d.tagName.toLowerCase() === 'title' || cs.display === 'none' || cs.visibility === 'hidden') { drop.push(d); return; }
      SPROPS.forEach(function (p) {
        var v = cs.getPropertyValue(p); if (!v) return;
        if ((p === 'fill' || p === 'stroke') && v !== 'none' && v.indexOf('url(') < 0) {
          var c = rgbOf(v), op = parseFloat(cs.getPropertyValue(p + '-opacity')); if (!isFinite(op)) op = 1;
          d.setAttribute(p, hexOf(v)); if (c[3] * op < 0.999) d.setAttribute(p + '-opacity', (c[3] * op).toFixed(3));
          return;
        }
        if ((p === 'fill-opacity' || p === 'stroke-opacity')) return;
        if (p === 'opacity' && v === '1') return;
        if (p === 'stroke-dasharray' && v === 'none') return;
        d.setAttribute(p, v);
      });
      /* text drawn with a halo (paint-order: stroke) becomes a halo copy behind plain text, which every program draws alike */
      if (d.tagName.toLowerCase() === 'text' && /^stroke/.test(cs.getPropertyValue('paint-order')) && d.getAttribute('stroke') && d.getAttribute('stroke') !== 'none') {
        var h = d.cloneNode(true); h.setAttribute('fill', d.getAttribute('stroke')); d.parentNode.insertBefore(h, d); d.setAttribute('stroke', 'none');
      }
      ['class', 'style', 'tabindex', 'role', 'aria-label', 'aria-hidden', 'aria-pressed'].forEach(function (a) { d.removeAttribute(a); });
      [].slice.call(d.attributes).forEach(function (a) { if (/^data-/.test(a.name)) d.removeAttribute(a.name); });
    });
    drop.forEach(function (d) { if (d.parentNode) d.parentNode.removeChild(d); });
    out.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
    out.setAttribute('font-family', 'Roboto, Helvetica, Arial, sans-serif');
    out.removeAttribute('width'); out.removeAttribute('height');
    return out;
  }
  function vbOf(svg) { var v = (svg.getAttribute('viewBox') || '').split(/[\s,]+/).map(Number); return v.length === 4 && v[2] > 0 ? v : [0, 0, +svg.getAttribute('width') || 600, +svg.getAttribute('height') || 400]; }
  /* the colour key under a plot: a 0–100% ramp, or the secondary structure colours */
  function keySvg(key, x, y, label) {
    var h = '';
    if (key === 'ss') {
      [['Helix', 'var(--ss-helix)'], ['Strand', 'var(--ss-strand)'], ['Loop', 'var(--line)']].forEach(function (k, i) { h += '<rect x="' + (x + i * 70) + '" y="' + (y - 9) + '" width="14" height="10" rx="2" fill="' + hexOf(k[1]) + '"/><text x="' + (x + i * 70 + 19) + '" y="' + y + '" font-size="11">' + k[0] + '</text>'; });
      return h;
    }
    var P = PROPS[key], X = x + (P ? 64 : 24); if (P) label = '';
    h += '<text x="' + x + '" y="' + y + '" font-size="11">' + (P ? P.ends[0] : '0%') + '</text>';
    for (var k = 0; k <= 20; k++) h += '<rect x="' + (X + k * 7) + '" y="' + (y - 9) + '" width="7.4" height="10" fill="' + hexOf(P ? gradCol(key, k / 20) : heatCss(k)) + '"/>';
    return h + '<text x="' + (X + 21 * 7 + 5) + '" y="' + y + '" font-size="11">' + (P ? P.ends[1] : '100%') + '</text>' + (label ? '<text x="' + (x + 24 + 21 * 7 + 40) + '" y="' + y + '" font-size="11" fill="' + hexOf('var(--muted)') + '">' + esc(label) + '</text>' : '');
  }
  /* SVG download: the plot with its title above and colour key below */
  function plotSvgFile(svg, meta) {
    var f = flatSvg(svg), v = vbOf(svg), W = Math.max(v[2], 420), top = 44, bot = meta.key ? 30 : 8, ink = hexOf('var(--ink)'), mu = hexOf('var(--muted)');
    f.setAttribute('x', ((W - v[2]) / 2).toFixed(1)); f.setAttribute('y', top); f.setAttribute('width', v[2]); f.setAttribute('height', v[3]);
    var s = '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ' + W + ' ' + (v[3] + top + bot) + '" width="' + W + '" height="' + (v[3] + top + bot) + '" font-family="Roboto, Helvetica, Arial, sans-serif">' +
      '<rect width="100%" height="100%" fill="#ffffff"/><text x="8" y="18" font-size="15" font-weight="700" fill="' + ink + '">' + esc(meta.title) + '</text><text x="8" y="34" font-size="11" fill="' + mu + '">' + esc(meta.sub) + '</text>' +
      new XMLSerializer().serializeToString(f) + (meta.key ? '<g fill="' + ink + '">' + keySvg(meta.key, 8, v[3] + top + 20, meta.keyLabel) + '</g>' : '') + '</svg>';
    saveBlob(meta.file + '.svg', new Blob(['<?xml version="1.0" encoding="UTF-8"?>\n' + s], { type: 'image/svg+xml' }));
  }
  function pdfHead(doc, meta, page, pages) {
    var pw = doc.internal.pageSize.getWidth(), ph = doc.internal.pageSize.getHeight(), ink = rgbOf('var(--ink)'), mu = rgbOf('var(--muted)');
    doc.setTextColor(ink[0], ink[1], ink[2]); doc.setFont('Roboto', 'bold'); doc.setFontSize(12); doc.text(meta.title, 12, 17);
    doc.setFont('Roboto', 'normal'); doc.setFontSize(8); doc.setTextColor(mu[0], mu[1], mu[2]); doc.text(meta.sub, 12, 22);
    doc.setFontSize(7); doc.text('MemProtMD · ' + meta.url, 12, ph - 7);
    if (pages > 1) doc.text('Page ' + page + ' of ' + pages, pw - 12, ph - 7, { align: 'right' });
    doc.setTextColor(0, 0, 0);
  }
  function pdfKey(doc, key, x, y, label) {
    var ink = rgbOf('var(--ink)'), mu = rgbOf('var(--muted)'); doc.setFontSize(7); doc.setTextColor(ink[0], ink[1], ink[2]);
    if (key === 'ss') {
      [['Helix', 'var(--ss-helix)'], ['Strand', 'var(--ss-strand)'], ['Loop', 'var(--line)']].forEach(function (k, i) { var c = rgbOf(k[1]); doc.setFillColor(c[0], c[1], c[2]); doc.rect(x + i * 22, y - 2.6, 4.5, 3, 'F'); doc.text(k[0], x + i * 22 + 6, y); });
      return;
    }
    var P = PROPS[key]; doc.text(P ? P.ends[0] : '0%', x, y); if (P) { x += 10; label = ''; }
    for (var k = 0; k <= 20; k++) { var c = rgbOf(P ? gradCol(key, k / 20) : heatCss(k)); doc.setFillColor(c[0], c[1], c[2]); doc.rect(x + 5 + k * 2, y - 2.6, 2.05, 3, 'F'); }
    doc.text(P ? P.ends[1] : '100%', x + 5 + 21 * 2 + 1.5, y);
    if (label) { doc.setTextColor(mu[0], mu[1], mu[2]); doc.text(label, x + 5 + 21 * 2 + 10, y); }
    doc.setTextColor(0, 0, 0);
  }
  /* PDF: the whole plot on one A4 page, or at a readable size over as many pages as it needs */
  function plotLayout(svg, tiled, read) {
    var v = vbOf(svg), land = v[2] > v[3], pw = land ? 297 : 210, ph = land ? 210 : 297, W = pw - 24, H = ph - 24 - 14 - 8;
    var fit = Math.min(W / v[2], H / v[3]), s = tiled ? Math.max(fit, read || 0.16) : fit;
    var nx = Math.max(1, Math.ceil(v[2] * s / W - 0.01)), ny = Math.max(1, Math.ceil(v[3] * s / H - 0.01));
    return { v: v, land: land, W: W, H: H, s: s, nx: nx, ny: ny, n: nx * ny };
  }
  function plotPdfFile(svg, meta, tiled) {
    return pdfLibs().then(function () {
      var L = plotLayout(svg, tiled, meta.read), f = flatSvg(svg), doc = newPdf(L.land), host = document.createElement('div'), n = 0, chain = Promise.resolve();
      host.style.cssText = 'position:absolute;left:-99999px;top:0;width:10px;height:10px;overflow:hidden'; document.body.appendChild(host);
      var tw = L.W / L.s, th2 = L.H / L.s;
      for (var j = 0; j < L.ny; j++) for (var i = 0; i < L.nx; i++) (function (i, j) {
        chain = chain.then(function () {
          n++; if (n > 1) doc.addPage('a4', L.land ? 'landscape' : 'portrait');
          pdfHead(doc, meta, n, L.n);
          var x0 = L.v[0] + i * tw, y0 = L.v[1] + j * th2, w = Math.min(tw, L.v[0] + L.v[2] - x0), h = Math.min(th2, L.v[1] + L.v[3] - y0);
          var pg = f.cloneNode(true); pg.setAttribute('viewBox', [x0, y0, w, h].join(' ')); pg.setAttribute('width', w); pg.setAttribute('height', h);
          pg.setAttribute('font-family', 'Roboto'); Array.prototype.forEach.call(pg.querySelectorAll('[font-family]'), function (e) { e.setAttribute('font-family', 'Roboto'); });
          Array.prototype.forEach.call(pg.querySelectorAll('[font-weight]'), function (e) { e.setAttribute('font-weight', +e.getAttribute('font-weight') >= 600 || e.getAttribute('font-weight') === 'bold' ? 'bold' : 'normal'); });
          host.innerHTML = ''; host.appendChild(pg);
          var ox = 12 + (L.n === 1 ? (L.W - w * L.s) / 2 : 0);
          return window.svg2pdf.svg2pdf(pg, doc, { x: ox, y: 27, width: w * L.s, height: h * L.s }).then(function () {
            if (meta.key) pdfKey(doc, meta.key, 12, doc.internal.pageSize.getHeight() - 13, meta.keyLabel);
          });
        });
      })(i, j);
      return chain.then(function () { host.remove(); saveBlob(meta.file + (tiled && L.n > 1 ? '_pages' : '') + '.pdf', doc.output('blob')); });
    });
  }
  /* the download menu */
  function dlMenu(items) {
    return '<details class="dl"><summary>Download</summary><div class="dl-pop">' + items.map(function (it, i) { return it ? '<button type="button" data-dl="' + i + '">' + it[0] + '</button>' : '<hr>'; }).join('') + '</div></details>';
  }
  function dlWire(root, items) {
    var d = root.querySelector('details.dl'); if (!d) return;
    Array.prototype.forEach.call(d.querySelectorAll('[data-dl]'), function (b) {
      b.addEventListener('click', function () {
        var it = items[+b.getAttribute('data-dl')], lab = b.textContent; b.disabled = true; b.textContent = 'Preparing…';
        Promise.resolve().then(it[1]).catch(function (e) { console.error(e); alert('Sorry, that download could not be made.'); })
          .then(function () { b.disabled = false; b.textContent = lab; d.open = false; });
      });
    });
    document.addEventListener('click', function (e) { if (d.open && !d.contains(e.target)) d.open = false; });
  }
  function csvCell(v) { v = v == null ? '' : String(v); return /[",\n]/.test(v) ? '"' + v.replace(/"/g, '""') + '"' : v; }
  /* the residue table of one chain: CSV with every column of the simulation's file, or a PDF of the main ones */
  function residueCsv(rows, head, file) {
    var cols = head.filter(function (h) { return h; });
    saveBlob(file + '.csv', new Blob([[cols.join(',')].concat(rows.map(function (r) { return cols.map(function (h) { return csvCell(r[h]); }).join(','); })).join('\n') + '\n'], { type: 'text/csv' }));
  }
  function residuePdf(rows, meta) {
    return pdfLibs().then(function () {
      var doc = newPdf(false), cols = [['Residue', 16], ['No.', 14], ['Structure', 18], ['Depth (Å)', 18]].concat(CONTACT_OV.map(function (o) { return [o[0], 18]; }));
      var per = 58, pages = Math.ceil(rows.length / per) || 1, line = rgbOf('var(--line)'), mu = rgbOf('var(--muted)');
      for (var p = 0; p < pages; p++) {
        if (p) doc.addPage();
        pdfHead(doc, meta, p + 1, pages);
        var x = 12, y = 32; doc.setFontSize(7); doc.setFont('Roboto', 'bold');
        cols.forEach(function (c) { doc.text(c[0], x + (c === cols[0] ? 0 : c[1] - 2), y, { align: c === cols[0] ? 'left' : 'right' }); x += c[1]; });
        doc.setDrawColor(line[0], line[1], line[2]); doc.setLineWidth(0.2); doc.line(12, y + 1.5, x, y + 1.5); doc.setFont('Roboto', 'normal');
        rows.slice(p * per, p * per + per).forEach(function (r, k) {
          var yy = y + 6 + k * 4.2, z = snZ(r), vals = [r.resName, r.resSeq, isHelix(r.DSSP) ? 'Helix' : isStrand(r.DSSP) ? 'Strand' : 'Loop', isFinite(z) ? z.toFixed(1) : ''].concat(CONTACT_OV.map(function (o) { var v = parseFloat(r[o[1]]); return isFinite(v) ? Math.round(v * 100) + '%' : ''; }));
          var xx = 12; cols.forEach(function (c, i) { doc.text(String(vals[i]), xx + (i ? c[1] - 2 : 0), yy, { align: i ? 'right' : 'left' }); xx += c[1]; });
          if (k % 5 === 4) { doc.setDrawColor(line[0], line[1], line[2]); doc.line(12, yy + 1.4, xx, yy + 1.4); }
        });
        doc.setTextColor(mu[0], mu[1], mu[2]); doc.setFontSize(6.5);
        doc.text('Depth: Å from the bilayer centre. Contacts: share of the simulation within 6 Å of each group.', 12, 287);
        doc.setTextColor(0, 0, 0);
      }
      saveBlob(meta.file + '.pdf', doc.output('blob'));
    });
  }
  /* ---------- the alignment, 100 residues to a line: SVG (one long A4-wide sheet), PDF (A4 pages) and FASTA ---------- */
  var ALN_PER = 100;
  function alnCellCss(r, c, key) {
    if (r.q) return ['var(--line)', false];
    if (key === 'ss') { var s = r.ss[c]; return [s === 'H' ? 'var(--ss-helix)' : s === 'E' ? 'var(--ss-strand)' : 'var(--line)', s === 'H' || s === 'E']; }
    var lv = r.m[key].charCodeAt(c) - 65; return [heatCss(lv), lv > 9];
  }
  /* walks the layout once to count pages and again to draw; draw(kind, args) is called for each mark */
  function alnLayout(d, key, paged, draw, track) {
    var L = d.seq.length, LW = 24, X0 = 12 + LW, cw = (210 - 24 - LW) / ALN_PER, rh = 2.8, top = 31, bottom = 297 - 17, y = top, page = 1;
    function newPage() { page++; y = top; draw('page', page); }
    function head(c0, c1, cont) {
      draw('ruler', { y: y, c0: c0, c1: c1, cw: cw, X0: X0, cont: cont }); y += 3.4;
      draw('ref', { y: y, c0: c0, c1: c1, cw: cw, X0: X0, rh: rh }); y += rh + 0.6;
    }
    for (var c0 = 0; c0 < L; c0 += ALN_PER) {
      var c1 = Math.min(L, c0 + ALN_PER) - 1;
      if (paged && y + 3.4 + rh * 3 > bottom) newPage();
      head(c0, c1, false);
      d.rows.forEach(function (r) {
        var any = false; for (var c = c0; c <= c1; c++) if (r.aa[c] !== '-') { any = true; break; }
        if (!any) return;
        var need = (track ? 2 : 1) * rh;
        if (paged && y + need > bottom) { newPage(); head(c0, c1, true); }
        if (track) { draw('track', { y: y, r: r, c0: c0, c1: c1, cw: cw, X0: X0, rh: rh }); y += rh; }
        draw('row', { y: y, r: r, c0: c0, c1: c1, cw: cw, X0: X0, rh: rh });
        y += rh + (track ? 0.6 : 0);
      });
      y += 4;
    }
    return { pages: page, height: y + 8 };
  }
  function alnMeta(d, key) {
    var o = ALN_OV.filter(function (x) { return x[1] === key; })[0];
    var pf = alnPf(d), end = d.start + d.seq.length - 1;
    if (alnQuery(d)) return { title: 'Your sequence and its closest simulated chains', sub: (d.rows.length - 1) + ' chains placed on your sequence; top row: mean contact of the residues aligned to each of yours; coloured by ' + o[0].toLowerCase() + (key === 'ss' ? '' : ' contact') + '.',
      url: 'stansfeldlab.github.io/memprotmd/#/search/sequence', file: 'memprotmd_sequence_contacts_' + slug(o[0]), key: key, keyLabel: key === 'ss' ? '' : o[0] + ' contact' };
    if (alnPair(d)) return { title: d.title, sub: 'Aligned by sequence: ' + Math.round(100 * d.same / Math.max(1, d.both)) + '% identical over ' + d.both + ' aligned residues; coloured by ' + o[0].toLowerCase() + (key === 'ss' ? '' : ' contact') + '. Outlined: the two differ.',
      url: 'stansfeldlab.github.io/memprotmd/#/compare/' + d.P[0] + '/' + d.P[1], file: 'memprotmd_' + d.P[0] + '_' + d.rows[0].ch + '_vs_' + d.P[1] + '_' + d.rows[1].ch + '_' + slug(o[0]), key: key, keyLabel: key === 'ss' ? '' : o[0] + ' contact' };
    return { title: (d.title || d.acc) + (pf ? ' (Pfam ' : ' (UniProt ') + d.acc + ')', sub: d.rows.filter(function (r) { return !r.cons; }).length + (pf ? ' structures aligned on the Pfam profile, positions ' + d.start + '–' + end + ', coloured by ' + o[0].toLowerCase() + (key === 'ss' ? '' : ' contact') + '. Consensus above each block.' : ' structures aligned on the UniProt sequence, residues ' + d.start + '–' + end + ', coloured by ' + o[0].toLowerCase() + (key === 'ss' ? '' : ' contact') + '. Outlined: differs from UniProt.'),
      url: 'stansfeldlab.github.io/memprotmd/#/ref/' + (pf ? 'Pfam/' : 'UniProt/') + d.acc, file: 'memprotmd_' + d.acc + '_alignment_' + slug(o[0]), key: key, keyLabel: key === 'ss' ? '' : o[0] + ' contact' };
  }
  function alnPdfFile(d, key, track) {
    return pdfLibs().then(function () {
      var meta = alnMeta(d, key), doc = newPdf(false), total = alnLayout(d, key, true, function () {}, track).pages;
      var PD = {
        line: function (x0, x1, y) { var c = rgbOf('var(--muted)'); doc.setDrawColor(c[0], c[1], c[2]); doc.setLineWidth(0.12); doc.line(x0, y, x1, y); },
        box: function (x, y, w, h, f, round) { var c = rgbOf(f); doc.setFillColor(c[0], c[1], c[2]); if (round) doc.roundedRect(x, y, w, h, Math.min(h / 2.2, w / 2), h / 2.2, 'F'); else doc.rect(x, y, w, h, 'F'); },
        tri: function (a, b, c2, d2, e2, f2, f) { var c = rgbOf(f); doc.setFillColor(c[0], c[1], c[2]); doc.triangle(a, b, c2, d2, e2, f2, 'F'); },
        text: function (t, x, y, sz, f) { var c = rgbOf(f); doc.setTextColor(c[0], c[1], c[2]); doc.setFont('Roboto', 'bold'); doc.setFontSize(sz * 2.2); doc.text(t, x, y + sz * 0.35, { align: 'center' }); doc.setFont('Roboto', 'normal'); }
      };
      var ink = rgbOf('var(--ink)'), mu = rgbOf('var(--muted)');
      function frame(p) { pdfHead(doc, meta, p, total); pdfKey(doc, key, 12, 27, meta.keyLabel); }
      frame(1);
      alnLayout(d, key, true, function (k, a) {
        if (k === 'page') { doc.addPage(); frame(a); return; }
        if (k === 'ruler') {
          doc.setFontSize(4.6); doc.setTextColor(mu[0], mu[1], mu[2]);
          doc.text((d.start + a.c0) + '–' + (d.start + a.c1) + (a.cont ? ' (cont.)' : ''), 12, a.y + 2.2);
          for (var c = a.c0; c <= a.c1; c++) { var u = d.start + c; if (u % 10 === 0) doc.text(String(u), a.X0 + (c - a.c0 + 0.5) * a.cw, a.y + 2.2, { align: 'center' }); }
          return;
        }
        if (k === 'track') { trackPaint(alnTrack(a.r, a.c0, a.c1), function (c) { return a.X0 + (c - a.c0) * a.cw; }, a.cw, a.y, a.rh, PD); return; }
        if (k === 'ref') {
          doc.setFont('Roboto', 'bold'); doc.setFontSize(5); doc.setTextColor(ink[0], ink[1], ink[2]); doc.text(alnRefName(d) === 'Profile' ? 'Consensus' : alnRefName(d), 12, a.y + a.rh * 0.75);
          doc.setFontSize(4.6); for (var c2 = a.c0; c2 <= a.c1; c2++) doc.text(d.seq[c2], a.X0 + (c2 - a.c0 + 0.5) * a.cw, a.y + a.rh * 0.75, { align: 'center' });
          doc.setFont('Roboto', 'normal'); return;
        }
        var r = a.r; doc.setFontSize(5); doc.setTextColor(ink[0], ink[1], ink[2]); doc.text(r.cons ? 'Consensus' : r.q || r.avg ? 'Your sequence' : PID(r.id) + ' ' + r.ch, 12, a.y + a.rh * 0.75);
        doc.setFontSize(4.4);
        for (var c3 = a.c0; c3 <= a.c1; c3++) {
          var aa = r.aa[c3]; if (aa === '-') continue;
          var x = a.X0 + (c3 - a.c0) * a.cw, f = alnCellCss(r, c3, key), col = rgbOf(f[0]);
          doc.setFillColor(col[0], col[1], col[2]); doc.rect(x + 0.05, a.y + 0.05, a.cw - 0.1, a.rh - 0.1, 'F');
          if (alnDiffers(d, aa, c3)) { doc.setDrawColor(ink[0], ink[1], ink[2]); doc.setLineWidth(0.18); doc.rect(x + 0.18, a.y + 0.18, a.cw - 0.36, a.rh - 0.36, 'S'); }
          if (f[1]) doc.setTextColor(255, 255, 255); else doc.setTextColor(ink[0], ink[1], ink[2]);
          doc.text(aa, x + a.cw / 2, a.y + a.rh * 0.74, { align: 'center' });
        }
      }, track);
      saveBlob(meta.file + '.pdf', doc.output('blob'));
    });
  }
  function alnSvgFile(d, key, track) {
    var meta = alnMeta(d, key), ink = hexOf('var(--ink)'), mu = hexOf('var(--muted)'), parts = [];
    function f1(n) { return n.toFixed(2).replace(/\.?0+$/, ''); }
    var SD = {
      line: function (x0, x1, y) { parts.push('<line x1="' + f1(x0) + '" x2="' + f1(x1) + '" y1="' + f1(y) + '" y2="' + f1(y) + '" stroke="' + mu + '" stroke-width="0.12"/>'); },
      box: function (x, y, w, h, f, round) { parts.push('<rect x="' + f1(x) + '" y="' + f1(y) + '" width="' + f1(Math.max(0, w)) + '" height="' + f1(h) + '"' + (round ? ' rx="' + f1(Math.min(h / 2.2, w / 2)) + '"' : '') + ' fill="' + hexOf(f) + '"/>'); },
      tri: function (a, b, c2, d2, e2, f2, f) { parts.push('<path d="M' + f1(a) + ' ' + f1(b) + 'L' + f1(c2) + ' ' + f1(d2) + 'L' + f1(e2) + ' ' + f1(f2) + 'Z" fill="' + hexOf(f) + '"/>'); },
      text: function (t, x, y, sz, f) { parts.push('<text x="' + f1(x) + '" y="' + f1(y + sz * 0.35) + '" font-size="' + f1(sz * 0.78) + '" font-weight="700" text-anchor="middle" fill="' + hexOf(f) + '">' + esc(t) + '</text>'); }
    };
    var H = alnLayout(d, key, false, function (k, a) {
      if (k === 'track') { trackPaint(alnTrack(a.r, a.c0, a.c1), function (c) { return a.X0 + (c - a.c0) * a.cw; }, a.cw, a.y, a.rh, SD); return; }
      if (k === 'ruler') {
        var t = '<text x="12" y="' + f1(a.y + 2.2) + '" font-size="1.6" fill="' + mu + '">' + (d.start + a.c0) + '–' + (d.start + a.c1) + '</text>';
        for (var c = a.c0; c <= a.c1; c++) { var u = d.start + c; if (u % 10 === 0) t += '<text x="' + f1(a.X0 + (c - a.c0 + 0.5) * a.cw) + '" y="' + f1(a.y + 2.2) + '" font-size="1.6" text-anchor="middle" fill="' + mu + '">' + u + '</text>'; }
        parts.push(t); return;
      }
      if (k === 'ref') {
        var xs = [], s = ''; for (var c2 = a.c0; c2 <= a.c1; c2++) { xs.push(f1(a.X0 + (c2 - a.c0 + 0.5) * a.cw)); s += d.seq[c2]; }
        parts.push('<text x="12" y="' + f1(a.y + a.rh * 0.75) + '" font-size="1.75" font-weight="700" fill="' + ink + '">' + (alnRefName(d) === 'Profile' ? 'Consensus' : alnRefName(d)) + '</text><text x="' + xs.join(' ') + '" y="' + f1(a.y + a.rh * 0.75) + '" font-size="1.6" font-weight="700" text-anchor="middle" fill="' + ink + '">' + s + '</text>');
        return;
      }
      var r = a.r, g = '<text x="12" y="' + f1(a.y + a.rh * 0.75) + '" font-size="1.75" fill="' + ink + '">' + esc(r.cons ? 'Consensus' : r.q || r.avg ? 'Your sequence' : PID(r.id) + ' ' + r.ch) + '</text>', run = null, dk = [[], ''], lt = [[], ''], ol = '';
      function flush() { if (run) g += '<rect x="' + f1(run.x) + '" y="' + f1(a.y + 0.05) + '" width="' + f1(run.w) + '" height="' + f1(a.rh - 0.1) + '" fill="' + run.f + '"/>'; run = null; }
      for (var c3 = a.c0; c3 <= a.c1; c3++) {
        var aa = r.aa[c3], x = a.X0 + (c3 - a.c0) * a.cw;
        if (aa === '-') { flush(); continue; }
        var f = alnCellCss(r, c3, key), hx = hexOf(f[0]);
        if (run && run.f === hx && Math.abs(run.x + run.w - x) < 1e-6) run.w += a.cw; else { flush(); run = { x: x, w: a.cw, f: hx }; }
        var tgt = f[1] ? dk : lt; tgt[0].push(f1(x + a.cw / 2)); tgt[1] += aa;
        if (alnDiffers(d, aa, c3)) ol += '<rect x="' + f1(x + 0.18) + '" y="' + f1(a.y + 0.18) + '" width="' + f1(a.cw - 0.36) + '" height="' + f1(a.rh - 0.36) + '" fill="none" stroke="' + ink + '" stroke-width="0.18"/>';
      }
      flush();
      [[lt, ink], [dk, '#ffffff']].forEach(function (q) { if (q[0][1]) g += '<text x="' + q[0][0].join(' ') + '" y="' + f1(a.y + a.rh * 0.74) + '" font-size="1.55" text-anchor="middle" fill="' + q[1] + '">' + esc(q[0][1]) + '</text>'; });
      parts.push(g + ol);
    }, track).height;
    var keyG = '<g transform="translate(12 24.1) scale(0.3)" fill="' + ink + '">' + keySvg(key, 0, 9, meta.keyLabel) + '</g>';
    var s = '<svg xmlns="http://www.w3.org/2000/svg" width="210mm" height="' + f1(H) + 'mm" viewBox="0 0 210 ' + f1(H) + '" font-family="Roboto, Helvetica, Arial, sans-serif"><rect width="210" height="' + f1(H) + '" fill="#ffffff"/>' +
      '<text x="12" y="15" font-size="4.2" font-weight="700" fill="' + ink + '">' + esc(meta.title) + '</text><text x="12" y="20" font-size="2.6" fill="' + mu + '">' + esc(meta.sub) + '</text>' + keyG + parts.join('') + '</svg>';
    saveBlob(meta.file + '.svg', new Blob(['<?xml version="1.0" encoding="UTF-8"?>\n' + s], { type: 'image/svg+xml' }));
  }
  function alnFastaFile(d) {
    var out = d.rows.map(function (r) { var s = r.aa, w = []; for (var i = 0; i < s.length; i += ALN_PER) w.push(s.slice(i, i + ALN_PER)); if (r.cons) return '>consensus Consensus of the ' + r.n + ' structures (positions where fewer than half have a residue: -)\n' + w.join('\n'); return '>' + r.id + '_' + r.ch + ' ' + PID(r.id) + ' chain ' + r.ch + (alnPf(d) ? ', aligned on the Pfam ' + d.acc + ' profile ' : ', aligned on UniProt ' + d.acc + ' ') + d.start + '-' + (d.start + d.seq.length - 1) + '\n' + w.join('\n'); });
    var ref = []; for (var i = 0; i < d.seq.length; i += ALN_PER) ref.push(d.seq.slice(i, i + ALN_PER));
    if (alnQuery(d)) { out = d.rows.map(function (r) { var w = []; for (var i = 0; i < r.aa.length; i += ALN_PER) w.push(r.aa.slice(i, i + ALN_PER)); return (r.avg ? '>query Your sequence' : '>' + r.id + '_' + r.ch + ' ' + PID(r.id) + ' chain ' + r.ch + ', placed on your sequence') + '\n' + w.join('\n'); }); saveBlob('memprotmd_sequence_search.fasta', new Blob([out.join('\n') + '\n'], { type: 'text/plain' })); return; }
    if (alnPair(d)) { out = d.rows.map(function (r) { var w = []; for (var i = 0; i < r.aa.length; i += ALN_PER) w.push(r.aa.slice(i, i + ALN_PER)); return r.q ? '>query Your sequence\n' + w.join('\n') : '>' + r.id + '_' + r.ch + ' ' + PID(r.id) + ' chain ' + r.ch + '\n' + w.join('\n'); }); saveBlob('memprotmd_' + d.acc + '_alignment.fasta', new Blob([out.join('\n') + '\n'], { type: 'text/plain' })); return; }
    saveBlob('memprotmd_' + d.acc + '_alignment.fasta', new Blob(['>' + d.acc + (alnPf(d) ? ' Pfam profile consensus ' : ' UniProt ') + d.start + '-' + (d.start + d.seq.length - 1) + '\n' + ref.join('\n') + '\n' + out.join('\n') + '\n'], { type: 'text/plain' }));
  }


  /* ---------- downloads for a whole group ---------- */
  var PARQUET = 'https://github.com/stansfeldlab/stansfeldlab.github.io/releases/download/memprotmd-residues/memprotmd-residues.parquet', GROUP_CSV_MAX = 60;
  function groupDlPanel(db, acc, mem) {
    var ids = mem.map(function (m) { return "'" + m + "'"; }).join(', ');
    return '<section class="panel stack"><h2>Download this group</h2><p class="small muted">For the ' + num(mem.length) + ' structures listed above.</p><div class="btns">' +
      '<button type="button" class="btn ghost" data-gdl="tsv">Entry list (TSV)</button><button type="button" class="btn ghost" data-gdl="fasta">Chain sequences (FASTA)</button>' +
      (mem.length <= GROUP_CSV_MAX ? '<button type="button" class="btn ghost" data-gdl="csv">Every residue (CSV)</button>' : '') + '</div>' +
      '<details class="small"><summary>' + (mem.length > GROUP_CSV_MAX ? 'Every residue of all ' + num(mem.length) + ' structures, from the Parquet file' : 'The same from the Parquet file, with Python or R') + '</summary>' +
      '<p class="muted">Every residue of every simulation is in one Parquet file (about 420 MB): <a href="' + PARQUET + '">memprotmd-residues.parquet</a>. To take this group\'s rows from it:</p>' +
      '<pre><code>import duckdb\ndf = duckdb.sql("""\n  SELECT * FROM \'' + PARQUET + '\'\n  WHERE pdb IN (' + esc(ids) + ')\n""").df()</code></pre>' +
      '<pre><code>library(arrow); library(dplyr)\ndf &lt;- read_parquet("memprotmd-residues.parquet") |&gt;\n  filter(pdb %in% c(' + esc(mem.map(function (m) { return '"' + m + '"'; }).join(', ')) + '))</code></pre></details>' +
      '<p class="small muted" id="gdl-msg"></p></section>';
  }
  function groupDlWire(db, acc, mem) {
    var msg = document.getElementById('gdl-msg'), name = 'memprotmd_' + slug(db) + '_' + slug(acc);
    each('[data-gdl]', function (b) {
      b.addEventListener('click', function () {
        var k = b.getAttribute('data-gdl');
        if (k === 'tsv') {
          var lines = ['pdb\ttitle\tmethod\tresolution\treleased'].concat(mem.map(function (m) { var e = byId[m]; return [m, pdbTitle(e[1], m), e[3] || '', e[4] || '', e[5] || ''].join('\t'); }));
          saveBlob(name + '_entries.tsv', new Blob([lines.join('\n') + '\n'], { type: 'text/tab-separated-values' })); return;
        }
        if (k === 'fasta') {
          msg.textContent = 'Loading the sequences…';
          seqData().then(function (data) {
            var want = {}, out = []; mem.forEach(function (m) { want[m] = 1; });
            data.w.forEach(function (w, i) { w.split(';').forEach(function (x) { var y = x.split(' '); if (want[y[0]]) y[1].split(',').forEach(function (ch) { out.push([y[0], ch, data.s[i]]); }); }); });
            out.sort(function (a, b2) { return a[0] === b2[0] ? a[1].localeCompare(b2[1]) : a[0].localeCompare(b2[0]); });
            saveBlob(name + '_chains.fasta', new Blob([out.map(function (o) { var w2 = []; for (var i = 0; i < o[2].length; i += 60) w2.push(o[2].slice(i, i + 60)); return '>' + o[0] + '_' + o[1] + ' ' + PID(o[0]) + ' chain ' + o[1] + ' (as simulated)\n' + w2.join('\n'); }).join('\n') + '\n'], { type: 'text/plain' }));
            msg.textContent = out.length + ' chains.';
          }).catch(function () { msg.textContent = 'The sequence file could not be loaded.'; });
          return;
        }
        /* every residue: each entry's file from file storage, a few at a time */
        var head = null, rows = [], done = 0, failed = 0, queue = mem.slice(); b.disabled = true;
        function next() {
          var p = queue.shift(); if (!p) return Promise.resolve();
          return chainData(simBase(p)).then(function (d) {
            if (d && d.csv && !d.snapshot) { if (!head) head = d.csv.head.filter(function (h) { return h && h !== 'lipids'; }); d.csv.rows.forEach(function (r) { rows.push([p].concat(head.map(function (h) { return csvCell(r[h]); })).join(',')); }); } else failed++;
          }).catch(function () { failed++; }).then(function () { done++; msg.textContent = 'Fetched ' + done + ' of ' + mem.length + ' entries…'; return next(); });
        }
        Promise.all([next(), next(), next(), next()]).then(function () {
          b.disabled = false;
          if (!head) { msg.textContent = 'The per-residue files could not be loaded from file storage.'; return; }
          saveBlob(name + '_residues.csv', new Blob([['pdb'].concat(head).join(',') + '\n' + rows.join('\n') + '\n'], { type: 'text/csv' }));
          msg.textContent = num(rows.length) + ' residues from ' + (mem.length - failed) + ' entries' + (failed ? '; ' + failed + ' could not be loaded' : '') + '.';
        });
      });
    });
  }

  /* ---------- entry ---------- */
  var VIEWS = [
    ['Membrane distortion', [['Top', 'top-distortions'], ['Front', 'front-distortions'], ['Bottom', 'bottom-distortions']], 1, 'Average surface of the lipid phosphates over the final 800 ns. Red is thinner than the bulk bilayer, blue is thicker.'],
    ['Lipids', [['Coarse-grained', 'front-cg_lipids'], ['Atomistic', 'front-at_lipids'], ['Protein only', 'front-cartoon']], 0, 'Coarse-grained lipids show glycerol in yellow, phosphate in red and choline in blue. Atomistic lipids use CPK colours.']
  ];
  var CONTACTS = [['Head groups', 'head'], ['Acyl tails', 'tail'], ['Solvent', 'solvent']], REPS = [['Cartoon', 'cartoon'], ['Surface', 'surface']];
  var FILES = [
    ['Snapshots', [['ready.pdb', 'ready:', 'Starting structure used for the simulation'], ['atomistic.pdb', 'structures/at.pdb', 'Atomistic snapshot made with CG2AT'], ['coarsegrained.pdb', 'structures/cg.pdb', 'Coarse-grained snapshot (MARTINI)'], ['distortions.pdb', 'structures/distortions.pdb', 'Membrane surface as PDB']]],
    ['Structures with contacts', [['head-contacts.pdb', 'structures/group_head.contacts.pdb', 'Head-group contacts as temperature factors'], ['tail-contacts.pdb', 'structures/group_tail.contacts.pdb', 'Acyl-tail contacts as temperature factors'], ['solvent-contacts.pdb', 'structures/group_solvent.contacts.pdb', 'Solvent contacts as temperature factors']]],
    ['Run files and data', [['atomistic-simulation.zip', 'zip:at', 'Ready-to-run atomistic simulation'], ['coarsegrained-simulation.zip', 'zip:cg', 'Ready-to-run coarse-grained simulation'], ['by-resid.csv', 'contacts/by_resid_postprocess.csv', 'Per-residue analysis'], ['thinning.latest.yml', 'analysis/thinning.latest.yml', 'Membrane thinning data']]]
  ];
  function gauge(t) {
    var sc = 2.2, bulk = t.bulk_thickness, ann = t.annular_thickness, H = Math.max(bulk, ann) * sc + 30;
    function slab(x, v, label) { var h = v * sc, y = (H - 18 - h) / 2 + 2; return '<rect class="lip" x="' + x + '" y="' + y + '" width="84" height="' + h + '" rx="3"/><rect class="hd" x="' + x + '" y="' + y + '" width="84" height="4" rx="2"/><rect class="hd" x="' + x + '" y="' + (y + h - 4) + '" width="84" height="4" rx="2"/><text x="' + (x + 42) + '" y="' + (H - 2) + '" text-anchor="middle">' + label + '</text>'; }
    return '<div class="gauge"><svg width="196" height="' + H + '" viewBox="0 0 196 ' + H + '" role="img" aria-label="Bilayer thickness in bulk and next to the protein, drawn to scale">' + slab(0, bulk, 'Bulk') + slab(112, ann, 'At protein') + '</svg>' +
      '<dl class="facts"><dt>Bulk bilayer</dt><dd>' + bulk.toFixed(1) + ' Å</dd><dt>Next to the protein</dt><dd>' + ann.toFixed(1) + ' Å</dd><dt>Change</dt><dd>' + (t.thickness_diff > 0 ? '+' : '−') + Math.abs(t.thickness_diff).toFixed(1) + ' Å</dd></dl></div>';
  }
  /* Residue density along the bilayer normal for one chain: all residues, helices and strands. */
  /* ---------- flipping an entry the other way up ---------- */
  /* Kept per entry in this browser. A flipped entry is turned 180° about the vertical axis of the view: depths
     change sign, the leaflets swap, and pictures turn round. */
  /* Entries whose snapshot shows the cytoplasmic side at the top are turned over by default
     (data/orientation.json, from tools/memprotmd-orientation: UniProt topology, else MemPrO's sidedness rules).
     A reader's own choice, '1' or '0', wins over that default. */
  var AUTOFLIP = {};
  function autoFlip(pdb) { return AUTOFLIP[pdb] || null; }
  function isFlip(pdb) {
    var v = null; try { v = localStorage.getItem('mpm-flip-' + pdb); } catch (e) {}
    return v === '1' ? true : v === '0' ? false : !!autoFlip(pdb);
  }
  function setFlip(pdb, on) {
    try { if (on === !!autoFlip(pdb)) localStorage.removeItem('mpm-flip-' + pdb); else localStorage.setItem('mpm-flip-' + pdb, on ? '1' : '0'); } catch (e) {}
  }
  function flipWhy(pdb) {
    var a = autoFlip(pdb);
    return a === 'u' ? 'its UniProt topology puts the cytoplasmic side at the top of the simulation' :
      a === 'h' ? 'it was turned over by hand, after someone looked at it' :
      a === 'r' ? "MemPrO's sidedness rules (positive-inside, or a barrel's C-terminal strand) put the cytoplasmic side at the top of the simulation" : '';
  }
  var FLIP_ICO = '<svg class="flip-ico" viewBox="0 0 20 20" aria-hidden="true"><path d="M15.5 8A6 6 0 0 0 4.6 6.2M4.5 12a6 6 0 0 0 10.9 1.8" fill="none" stroke="currentColor" stroke-width="1.6" stroke-linecap="round"/><path d="M4 2.8v3.8h3.8M16 17.2v-3.8h-3.8" fill="none" stroke="currentColor" stroke-width="1.6" stroke-linecap="round" stroke-linejoin="round"/></svg>';
  /* turns what is on screen over, then calls done to draw the new orientation: pictures and 3D views turn
     round, plots tip over top to bottom */
  function flipAnim(root, done) {
    var still = window.matchMedia && matchMedia('(prefers-reduced-motion: reduce)').matches;
    if (still) { done(); return; }
    Array.prototype.forEach.call(root.querySelectorAll('.heroimg, .stage'), function (e) { e.classList.toggle('flipped'); });
    Array.prototype.forEach.call(root.querySelectorAll('.molview'), function (e) { e.classList.add('turning'); });
    Array.prototype.forEach.call(root.querySelectorAll('.chainsvg svg, .topo-box svg, .cmp-chart'), function (e) { e.classList.add('tipping'); });
    setTimeout(done, 650);
  }
  /* once a 3D view has redrawn the other way up, its turned canvas is put straight again without a jump */
  function unturn(el) {
    if (!el) return; var m = el.classList.contains('molview') ? el : el.querySelector('.molview'); if (!m) return;
    m.classList.add('still'); m.classList.remove('turning'); void m.offsetWidth; m.classList.remove('still');
  }
  function flipKey(k) { return k.replace(/^leaflet=a(?=;|$)/, 'leaflet=#').replace(/^leaflet=b(?=;|$)/, 'leaflet=a').replace(/^leaflet=#/, 'leaflet=b'); }
  function flipRows(rows) { return rows.map(function (r) { var o = {}; Object.keys(r).forEach(function (k) { o[flipKey(k)] = r[k]; }); if (r.z != null && r.z !== '') o.z = String(-(+r.z)); return o; }); }
  function flipTh(t) { if (!t || t.bulk_mid == null) return t; var o = {}; Object.keys(t).forEach(function (k) { o[k] = t[k]; }); if (t.annular_mid != null) o.annular_mid = 2 * t.bulk_mid - t.annular_mid; return o; }
  function flipProf(p) { if (!p) return p; var c = {}; Object.keys(p.c).forEach(function (k) { c[k] = p.c[k].map(function (a) { return a.slice().reverse(); }); }); var n = (p.c[Object.keys(p.c)[0]] || [[]])[0].length; return { lo: -(p.lo + n * p.w), w: p.w, c: c }; }
  function violin(prof, chain, t) {
    var d = prof && prof.c[chain]; if (!d) return '';
    var n = d[0].length, mx = Math.max.apply(null, d[0].concat([1e-9])), Z = Math.max(Math.abs(prof.lo), Math.abs(prof.lo + n * prof.w), 25) * 1.04;
    function y(z) { return (50 - z / Z * 50).toFixed(1); }
    function shape(v, cls) {
      var L = [], R = [];
      for (var i = 0; i < n; i++) { var z = prof.lo + (i + 0.5) * prof.w, h = v[i] / mx * 44; L.push((50 - h).toFixed(1) + ',' + y(z)); R.unshift((50 + h).toFixed(1) + ',' + y(z)); }
      return '<polygon class="' + cls + '" points="' + L.concat(R).join(' ') + '"/>';
    }
    var half = (t && t.bulk_thickness ? t.bulk_thickness : 40) / 2;
    return '<svg viewBox="0 0 100 100" aria-hidden="true"><rect x="-5" width="110" y="' + y(half) + '" height="' + (half / Z * 100).toFixed(1) + '"/>' + shape(d[0], 'all-density') + shape(d[1], 'alpha-density') + shape(d[2], 'beta-density') + '</svg>';
  }
  /* ---------- links out and citation ---------- */
  var SITE = CFG.siteUrl || 'https://stansfeldlab.github.io/memprotmd/';
  var MDDB = 'https://mdposit.mddbr.eu/';   /* the API, for counting an entry's simulations */
  var MDDB_BROWSE = 'https://oxford.mddbr.eu/#/browse?option=MemProtMD';   /* MemProtMD's simulations at the Oxford MDDB node */
  function uniAccs(r) {
    var seen = {}, out = [];
    (r.entities || []).forEach(function (en) { (en.refs || []).forEach(function (x) { if (x.db === 'UniProt' && x.accession && !seen[x.accession]) { seen[x.accession] = 1; out.push(x.accession); } }); });
    return out;
  }
  function xlinks(pdb, r) {
    function a(u, t) { return extA(u, t + '<span class="xa" aria-hidden="true">↗</span>'); }
    var acc = uniAccs(r), more = acc.length > 6 ? ' <span class="muted small">and ' + (acc.length - 6) + ' more</span>' : '';
    acc = acc.slice(0, 6);
    var c = pdbCode(pdb);
    var rows = [['Structure', [a('https://www.rcsb.org/structure/' + (rcsbId(pdb) || pdb), 'RCSB PDB'), a('https://www.ebi.ac.uk/pdbe/entry/pdb/' + c, 'PDBe'), a('https://pdbj.org/mine/summary/' + c, 'PDBj')]],
      ['Membrane', [a('https://opm.phar.umich.edu/proteins?search=' + c, 'OPM'), a('https://pdbtm.unitmp.org/entry/' + c, 'PDBTM')]],
      ['Simulations', ['<span id="xl-mddb">' + a(MDDB_BROWSE, 'MDDB') + '</span>']]];
    if (acc.length) {
      rows.push(['UniProt', acc.map(function (x) { return a('https://www.uniprot.org/uniprotkb/' + x + '/entry', x); })]);
      rows.push(['AlphaFold', acc.map(function (x) { return a('https://alphafold.ebi.ac.uk/entry/' + x, x); })]);
    }
    return '<dl class="xlinks">' + rows.map(function (rw, i) { return '<dt>' + rw[0] + '</dt><dd>' + rw[1].join('') + (i >= 3 && more ? more : '') + '</dd>'; }).join('') + '</dl>';
  }
  /* MDDB lists simulations by PDB code (its PDBIDS field, or failing that a name ending in the code). Links go to each
     simulation at MDDB's Oxford node, MemProtMD's own first and newest first. */
  var MDDB_OX = 'https://oxford.mddbr.eu/';
  function mddbHits(base, pdb) {
    return fetch(base + 'api/rest/v1/projects?search=' + (/^pdb_/.test(pdb) && altId(pdb) ? altId(pdb) : pdb)).then(function (r) { if (!r.ok) throw 0; return r.json(); })
      .then(function (j) {
        return (j.projects || []).filter(function (x) {
          var m = x.metadata || {}, ids = (m.PDBIDS || []).map(function (id) { return String(id).toLowerCase(); });
          var alt = altId(pdb); return ids.length ? ids.indexOf(pdb) >= 0 || (alt && ids.indexOf(alt) >= 0) : new RegExp('\\b(' + pdb + (alt ? '|' + alt : '') + ')$', 'i').test(m.NAME || '');
        });
      }).catch(function () { return null; });
  }
  function mddbCount(pdb) {
    var c = mddbCount.c || (mddbCount.c = {});
    if (!(pdb in c)) c[pdb] = Promise.all([mddbHits(MDDB_OX, pdb)]);
    c[pdb].then(function (r) {
      var el = document.getElementById('xl-mddb'); if (!el || r[0] === null) return;
      var ox = (r[0] || []).slice().sort(function (x, y) {
        var mx = ((x.metadata || {}).COLLECTIONS || []).indexOf('MemProtMD') >= 0, my = ((y.metadata || {}).COLLECTIONS || []).indexOf('MemProtMD') >= 0;
        return (my - mx) || String(y.creationDate || '').localeCompare(String(x.creationDate || ''));
      }), xa = '<span class="xa" aria-hidden="true">↗</span>';
      var links = ox.slice(0, 4).map(function (x) {
        return extA(MDDB_OX + '#/id/' + encodeURIComponent(x.accession) + '/overview', 'MDDB ' + esc(x.accession) + xa);
      });
      if (ox.length > 4) links.push(extA(MDDB_BROWSE, (ox.length - 4) + ' more' + xa));
      el.innerHTML = links.length ? links.join(' · ') : '<span class="muted">None in MDDB yet</span>';
      var own = ox.filter(function (x) { return ((x.metadata || {}).COLLECTIONS || []).indexOf('MemProtMD') >= 0; })[0];
      if (own) dynOffer(pdb, own);
    });
  }
  var CITE = 'Newport TD, Sansom MSP, Stansfeld PJ (2019). The MemProtMD database: a resource for membrane-embedded protein structures and their lipid interactions. Nucleic Acids Research 47(D1):D390–D397. doi:10.1093/nar/gky1047';
  var CITE_BIB = '@article{newport2019memprotmd,\n  author = {Newport, Thomas D. and Sansom, Mark S. P. and Stansfeld, Phillip J.},\n  title = {The {MemProtMD} database: a resource for membrane-embedded protein structures and their lipid interactions},\n  journal = {Nucleic Acids Research},\n  volume = {47},\n  number = {D1},\n  pages = {D390--D397},\n  year = {2019},\n  doi = {10.1093/nar/gky1047}\n}';
  function today() { return new Date().toLocaleDateString('en-GB', { day: 'numeric', month: 'long', year: 'numeric' }); }
  function citeBox(pdb, cit) {
    var u = SITE + 'pdb/' + pdb + '/', P = PID(pdb);
    return '<section class="panel stack"><h2>Cite this entry</h2><p class="cite">' + esc(CITE).replace('doi:10.1093/nar/gky1047', extA('https://doi.org/10.1093/nar/gky1047', 'doi:10.1093/nar/gky1047')) + '</p>' +
      '<p class="small muted">Entry: MemProtMD PDB ' + P + (P !== extId(pdb) ? ' (' + esc(extId(pdb)) + ')' : '') + ', <a href="' + esc(u) + '">' + esc(u) + '</a> (accessed ' + today() + '). Please also cite the original structure' + (cit && cit.DOI ? ', ' + extA('https://doi.org/' + cit.DOI, 'doi:' + esc(cit.DOI)) : '') + '.</p>' +
      '<div class="btns"><button class="btn ghost" type="button" data-copy="txt">Copy citation</button><button class="btn ghost" type="button" data-copy="bib">Copy BibTeX</button><span class="small muted" id="cite-msg" role="status"></span></div></section>';
  }
  function wireCite(pdb, cit) {
    var u = SITE + 'pdb/' + pdb + '/', P = PID(pdb);
    var txt = CITE + '\nMemProtMD entry PDB ' + P + (P !== extId(pdb) ? ' (' + extId(pdb) + ')' : '') + ', ' + u + ' (accessed ' + today() + ').' + (cit && cit.DOI ? '\nOriginal structure: doi:' + cit.DOI : '');
    var bib = CITE_BIB + '\n@misc{memprotmd_' + pdb + ',\n  title = {{MemProtMD} entry {PDB} ' + P + '},\n  howpublished = {\\url{' + u + '}},\n  note = {Accessed ' + today() + '}\n}';
    each('[data-copy]', function (b) {
      b.addEventListener('click', function () {
        var t = b.getAttribute('data-copy') === 'bib' ? bib : txt, msg = document.getElementById('cite-msg');
        function done(ok) { if (msg) msg.textContent = ok ? 'Copied.' : 'Copy failed. Select the text above instead.'; }
        function legacy() { var ta = document.createElement('textarea'); ta.value = t; ta.setAttribute('readonly', ''); ta.style.position = 'fixed'; ta.style.opacity = '0'; document.body.appendChild(ta); ta.select(); var ok = false; try { ok = document.execCommand('copy'); } catch (e) {} ta.remove(); done(ok); }
        if (navigator.clipboard && navigator.clipboard.writeText) navigator.clipboard.writeText(t).then(function () { done(true); }, legacy); else legacy();
      });
    });
  }

  /* ---------- 3D viewer (Mol*, loaded on demand) ---------- */
  var MOLSTAR = CFG.molstar || 'https://cdn.jsdelivr.net/npm/molstar@5.13.1/build/viewer/';
  var CHAIN_COLS = ['#1f499e', '#c8003f', '#0f8b7a', '#d48a00', '#6b4fbb', '#2f86c9', '#b5476b', '#5a7d1a'];
  var MOL_COLOR = [['Structure', null], ['Subunit', 'subunit'], ['Lipids', 'lipids'], ['Head groups', 'head'], ['Tails', 'tail'], ['Solvent', 'solvent'], ['Upper leaflet', 'upper'], ['Lower leaflet', 'lower'], ['Hydrophobicity', 'hydropathy'], ['Charge', 'charge']];
  var MOL_STYLE = ['Cartoon', 'Surface'];
  var MOL_MEM = ['Phosphates', 'Lipids', 'Class', 'Hidden'];
  /* bulk bilayer, annular (against the protein's outside) and non-annular (wrapped in protein): from how much
     protein, rather than lipid, lies around each lipid's most buried atom. Okabe-Ito, colour-blind safe. */
  var LIP_CLASS = [['Bulk bilayer', '#a7afbf'], ['Annular', '#0072b2'], ['Non-annular', '#d55e00']];
  /* systems in the PDB-first layout (tools/memprotmd-layout), each with a slim Mol* file named in its
     metadata.json ("viewer"). Only validated datasets are offered, or staged ones when CFG.previewDatasets is set. */
  var MOL_SYS = [['MemPrO', 'mempro'], ['MemPrOD', 'memprod'], ['DPPC', 'ccd2md/dppc'], ['Physiological', 'ccd2md/physiological']];
  /* the System row: MemProtMD, MemPrO, MemPrOD and one CCD2MD button whose membrane (DPPC or Physiological) is
     chosen on a second row. Each button: { label, sys } or, for CCD2MD, { label, variants: [sys, ...] }, where sys
     is 1 + the index in MOL.systems (0 is the MemProtMD snapshot). */
  function sysButtons(m) {
    var b = PEND[m.pdb] ? [] : [{ label: 'MemProtMD', sys: 0 }], ccd = [];
    (m.systems || []).forEach(function (d, i) {
      if (d.key.indexOf('ccd2md/') === 0) ccd.push(i + 1); else b.push({ label: d.label, sys: i + 1 });
    });
    if (ccd.length) b.push({ label: 'CCD2MD', variants: ccd });
    return b;
  }
  function sysButtonOf(m, sys) {
    var b = sysButtons(m);
    for (var i = 0; i < b.length; i++) if (b[i].sys === sys || (b[i].variants && b[i].variants.indexOf(sys) >= 0)) return i;
    return 0;
  }
  var SYS_NOTE = {
    mempro: 'MemPrO: the protein oriented in the membrane, with the predicted phosphate planes as gold beads.',
    memprod: 'MemPrOD: the predicted phosphate surfaces, coloured by the change in leaflet height from the far field, blue thinner to red thicker',
    'ccd2md/dppc': 'CCD2MD: the protein built into a DPPC bilayer with Insane, as an atomistic system (water and ions not shown).',
    'ccd2md/physiological': 'CCD2MD: the protein in a physiological bilayer (water and ions not shown).'
  };
  var PRESET_NAME = { gram_negative_outer: 'Gram-negative outer membrane', gram_negative_inner: 'Gram-negative inner membrane',
    gram_positive_plasma: 'Gram-positive plasma membrane', mammalian_plasma: 'mammalian plasma membrane',
    er_golgi: 'ER / Golgi membrane', mitochondrial_inner: 'mitochondrial inner membrane' };
  /* "POPE:75 POPG:20 CARD:5" -> "POPE:POPG:CARD 75:20:5"; one lipid -> its name */
  function leafletText(c) {
    var p = String(c || '').split(/\s+/).filter(Boolean).map(function (x) { return x.split(':'); });
    return p.length === 1 ? p[0][0] : p.map(function (x) { return x[0]; }).join(':') + ' ' + p.map(function (x) { return x[1]; }).join(':');
  }
  function physioNote(m) {
    if (!m || !m.preset || !m.leaflets) return SYS_NOTE['ccd2md/physiological'];
    /* the outer membrane's leaflets are named by side (KLA is built into the outer one), so the note stays true when
       the entry is shown turned over */
    var om = m.preset === 'gram_negative_outer', up = om ? 'outer' : 'upper', lo = om ? 'inner' : 'lower';
    return 'CCD2MD: the protein in a physiological bilayer, ' + (PRESET_NAME[m.preset] || m.preset) + ': ' +
      leafletText(m.leaflets.upper) + ' in the ' + up + ' leaflet, ' + leafletText(m.leaflets.lower) + ' in the ' + lo +
      (m.assignment_reason ? ' (' + m.assignment_reason + ')' : '') + '. Composition: ' + (m.composition_source || 'source not recorded') +
      ' Water and ions not shown.';
  }
  /* each lipid type its own colour (Okabe-Ito, colour-blind safe); DPPC keeps the gold it has always had */
  var LIPID_COL = { DPPC: '#e0a526', DPP: '#e0a526', KLA: '#cc79a7', POPE: '#009e73', POPG: '#d55e00', CARD: '#0072b2', POPC: '#56b4e9', CHOL: '#7f7f7f' };
  var LIPID_SPARE = ['#e69f00', '#882255', '#44aa99', '#f0e442', '#332288', '#999933'];
  var LIPID_NAME = { KLA: 'Kdo2-lipid A', CARD: 'cardiolipin', CHOL: 'cholesterol' };
  function lipidColour(name, list) {
    name = String(name).toUpperCase();
    if (LIPID_COL[name]) return LIPID_COL[name];
    var others = (list || []).map(function (n) { return String(n).toUpperCase(); }).filter(function (n) { return !LIPID_COL[n]; });
    return LIPID_SPARE[Math.max(0, others.indexOf(name)) % LIPID_SPARE.length];
  }
  /* residue names that draw a lipid: its own, and its first three letters when no other lipid shares them (DPPC is
     DPP in some snapshots; POPE and POPG would both be POP) */
  function lipidNames(name, list) {
    var n = String(name).toUpperCase(), s3 = n.slice(0, 3), out = [n];
    var clash = (list || []).some(function (o) { o = String(o).toUpperCase(); return o !== n && o.slice(0, 3) === s3; });
    if (!clash && s3 !== n) out.push(s3);
    return out;
  }
  /* which compartment lies on either side, where the system itself shows it: in the Gram-negative outer membrane
     Kdo2-lipid A is built only into the outer leaflet. Other membranes need the protein's orientation, and get no
     labels until that is known. */
  var COMPARTMENTS = { gram_negative_outer: { marker: 'KLA', marked: 'Extracellular', other: 'Periplasm' } };
  /* the bilayer's phosphate planes and each lipid's mean phosphate height, and the protein's extent, from the
     system file */
  function sysGeom(t, lipids) {
    var want = {}, P = {}, all = [], ly = [], px = [], py = [], pz = [];
    (lipids || []).forEach(function (n) { lipidNames(n, lipids).forEach(function (x) { want[x] = String(n).toUpperCase(); }); });
    t.split('\n').forEach(function (l) {
      if (l.slice(0, 4) !== 'ATOM' && l.slice(0, 6) !== 'HETATM') return;
      var res = l.substr(17, 4).trim(), atom = l.substr(12, 4).trim(), el = (l.substr(76, 2).trim() || atom.charAt(0)).toUpperCase();
      var x = +l.substr(30, 8), y = +l.substr(38, 8), z = +l.substr(46, 8);
      if (want[res] && el === 'P') { (P[want[res]] = P[want[res]] || []).push(z); all.push(z); ly.push(y); }
      else if (atom === 'CA' && !want[res]) { px.push(x); py.push(y); pz.push(z); }
    });
    if (all.length < 4 || !px.length) return null;
    function mean(a) { return a.reduce(function (s, v) { return s + v; }, 0) / a.length; }
    /* the two leaflets as two clusters of phosphate heights (a median would not do: leaflets can differ in
       phosphates, e.g. two per Kdo2-lipid A) */
    var lo = Math.min.apply(null, all), up = Math.max.apply(null, all);
    for (var it = 0; it < 20; it++) {
      var m0 = (lo + up) / 2, a = all.filter(function (z) { return z <= m0; }), b = all.filter(function (z) { return z > m0; });
      if (!a.length || !b.length) return null;
      lo = mean(a); up = mean(b);
    }
    var by = {}; Object.keys(P).forEach(function (k) { by[k] = mean(P[k]); });
    /* for two membranes: the phosphate heights at the two ends and the height half-way between (the two clusters above
       would not do where the membranes touch, as their inner leaflets fall in either) */
    var sorted = all.slice().sort(function (p, q) { return p - q; }), end = [0.02, 0.98].map(function (f) { return sorted[Math.floor(f * (sorted.length - 1))]; });
    return { ends: end, between: (end[0] + end[1]) / 2, right: Math.max.apply(null, px), front: Math.min.apply(null, ly) - 5, up: up, lo: lo, mid: (lo + up) / 2, cx: mean(px), cy: mean(py), by: by,
      top: Math.max(up, Math.max.apply(null, pz)), bottom: Math.min(lo, Math.min.apply(null, pz)) };
  }
  /* Each lipid as bulk bilayer, annular or non-annular, from contacts alone. A lipid touches the protein if any
     heavy atom of it lies within 4 Å of one. Those that do are annular when they also neighbour a lipid that is
     free of the protein — the first shell around it — and non-annular when they can only reach the bilayer through
     other protein-bound lipids, which is what a lipid in a protein site looks like. At 5 Å the shell reaches past
     the buried lipids and the third class empties, so both cutoffs stay at 4 Å.
     Returns { sel: [selector, ...] per class, n: [count, ...] } or null. */
  var LIP_NEAR = 4.0;
  function lipidClasses(t, lipids) {
    var want = {}, CELL = LIP_NEAR, at = [], key = [], pg = {}, lg = {}, seq = {}, order = [];
    (lipids || []).forEach(function (n) { lipidNames(n, lipids).forEach(function (x) { want[x] = String(n).toUpperCase(); }); });
    function cellOf(x, y, z) { return Math.floor(x / CELL) + ',' + Math.floor(y / CELL) + ',' + Math.floor(z / CELL); }
    var lines = t.split('\n');
    for (var i = 0; i < lines.length; i++) {
      var l = lines[i];
      if (l.slice(0, 4) !== 'ATOM' && l.slice(0, 6) !== 'HETATM') continue;
      var res = l.substr(17, 4).trim(), atom = l.substr(12, 4).trim();
      if ((l.substr(76, 2).trim() || atom.charAt(0)).toUpperCase() === 'H') continue;
      var x = +l.substr(30, 8), y = +l.substr(38, 8), z = +l.substr(46, 8);
      if (!isFinite(x) || !isFinite(y) || !isFinite(z)) continue;
      var c = cellOf(x, y, z);
      if (want[res]) {
        var k = want[res] + '|' + l.substr(22, 4).trim();
        if (seq[k] === undefined) { seq[k] = order.length; order.push(k); }
        var j = at.length; at.push([x, y, z, seq[k]]);
        (lg[c] = lg[c] || []).push(j);
      } else if (AA.indexOf(' ' + res + ' ') >= 0) (pg[c] = pg[c] || []).push([x, y, z]);
    }
    if (!order.length) return null;
    function around(g, x, y, z) {
      var cx = Math.floor(x / CELL), cy = Math.floor(y / CELL), cz = Math.floor(z / CELL), out = [];
      for (var a = -1; a < 2; a++) for (var b = -1; b < 2; b++) for (var c = -1; c < 2; c++) {
        var q = g[(cx + a) + ',' + (cy + b) + ',' + (cz + c)];
        if (q) for (var k = 0; k < q.length; k++) out.push(q[k]);
      }
      return out;
    }
    function close(o, p) { var dx = o[0] - p[0], dy = o[1] - p[1], dz = o[2] - p[2]; return dx * dx + dy * dy + dz * dz <= LIP_NEAR * LIP_NEAR; }
    /* which lipids touch the protein */
    var touch = new Uint8Array(order.length), q, e, n;
    for (q = 0; q < at.length; q++) {
      if (touch[at[q][3]]) continue;
      n = around(pg, at[q][0], at[q][1], at[q][2]);
      for (e = 0; e < n.length; e++) if (close(n[e], at[q])) { touch[at[q][3]] = 1; break; }
    }
    /* of those, the ones that also neighbour a lipid free of the protein: the first shell */
    var shell = new Uint8Array(order.length);
    for (q = 0; q < at.length; q++) {
      var me = at[q][3];
      if (!touch[me] || shell[me]) continue;
      n = around(lg, at[q][0], at[q][1], at[q][2]);
      for (e = 0; e < n.length; e++) {
        var o = at[n[e]];
        if (o[3] !== me && !touch[o[3]] && close(o, at[q])) { shell[me] = 1; break; }
      }
    }
    var sel = [[], [], []], cnt = [0, 0, 0];
    for (var i2 = 0; i2 < order.length; i2++) {
      var g2 = !touch[i2] ? 0 : shell[i2] ? 1 : 2, pr = order[i2].split('|');
      sel[g2].push({ label_comp_id: pr[0], auth_seq_id: +pr[1] }); cnt[g2]++;
    }
    return { sel: sel, n: cnt };
  }
  function classesOf(s) { return s && s.sys ? s.sys.classes || null : null; }
  /* { upper, lower }: the compartments on the file's +z and -z sides, or null */
  function compartments(sd) {
    var c = sd && COMPARTMENTS[sd.preset], g = sd && sd.geom;
    if (!c || !g || g.by[c.marker] == null) return null;
    var markUp = g.by[c.marker] > g.mid;
    return { upper: markUp ? c.marked : c.other, lower: markUp ? c.other : c.marked };
  }
  /* Compartments either side of an entry's membrane from its UniProt topology (data/compartments.json, from
     tools/memprotmd-orientation/compartments.py), in the snapshot's frame; systems are superposed on the snapshot,
     so they share it. A system's own marker lipid (Kdo2-lipid A) takes precedence. */
  var CMPS = null;
  function loadCompartments() {
    if (!CMPS) CMPS = getJSON('data/compartments.json').then(function (d) { return d.entries || {}; }).catch(function () { return {}; });
    return CMPS;
  }
  var CMP_DATA = {};
  function sceneCompartments(s, pdb) {
    if (s && s.sys && s.sys.two) {
      var n = CPIC[pdb] || [];
      return n.length === 3 && s.sys.geom ? { upper: n[0], middle: n[1], lower: n[2], from: 'two', geom: s.sys.geom } : null;
    }
    var own = s && s.sys && compartments(s.sys);
    if (own) return { upper: own.upper, lower: own.lower, name: PRESET_NAME[s.sys.preset] || '', from: 'lipids', geom: s.sys.geom };
    var e = CMP_DATA[pdb], g = s && ((s.sys && s.sys.geom) || (!s.sys && s.geom));
    if (!e || !g) return null;
    return { lower: e[0], upper: e[1], name: e[2], from: 'uniprot', geom: g };
  }
  var SYS_CACHE = {};
  function entrySystems(pdb) {
    if (SYS_CACHE[pdb]) return SYS_CACHE[pdb];
    var base = BUCKET + pdb + '/', ok = CFG.previewDatasets ? { validated: 1, staged: 1 } : { validated: 1 };
    SYS_CACHE[pdb] = getJSON(base + 'metadata.json').then(function (root) {
      return Promise.all(MOL_SYS.map(function (d) {
        var ref = root.datasets && root.datasets[d[1]];
        if (!ref || !ok[ref.status]) return null;
        return getJSON(base + ref.metadata).then(function (meta) {
          if (!ok[meta.status] || !meta.viewer || !meta.viewer.path) return null;
          var dir = base + d[1] + '/';
          return { label: d[0], key: d[1], url: dir + meta.viewer.path, colour: meta.viewer.colour ? dir + meta.viewer.colour : null,
            range: meta.viewer.colour_range_angstrom, membrane: meta.viewer.membrane || null, lipids: meta.viewer.lipids || null, status: meta.status,
            preset: meta.viewer.preset || (meta.membrane && meta.membrane.preset) || null, built: (meta.membrane && meta.membrane.built_lipids) || null,
            two: !!meta.membrane && meta.membrane.membranes === 2, note: d[1] === 'ccd2md/physiological' ? physioNote(meta.membrane) : null };
        }).catch(function () { return null; });
      }));
    }).then(function (l) {
      l = l.filter(Boolean);
      /* built in two membranes: all of the entry's systems are of the deposited assembly, as built, not on a simulation */
      if (l.some(function (d) { return d.two; })) l.forEach(function (d) { d.two = true; });
      return l;
    }).catch(function () { return []; });
    return SYS_CACHE[pdb];
  }
  /* the chosen system's file as the viewer's source; system 0 is the MemProtMD snapshot */
  function sysSource(m) {
    if (!m.sys) return Promise.resolve(m.srcMain);
    var d = m.systems[m.sys - 1];
    return fetchText(d.url).then(function (t) {
      if (!/\n(ATOM|HETATM)/.test('\n' + t)) throw new Error('empty');
      if (d.lipids && d.lipids.length && d.geom === undefined) { try { d.geom = sysGeom(t, d.lipids); } catch (e) { d.geom = null; } }
      if (d.lipids && d.lipids.length && d.classes === undefined) { try { d.classes = lipidClasses(t, d.lipids); } catch (e) { d.classes = null; } }
      /* every system is superposed on the snapshot and numbered as it is (tools/memprotmd-views), so the snapshot's
         helices and strands, contacts, experimental overlay and binding sites apply unchanged. A baseline entry has no
         snapshot: its helices and strands come from the first system opened, and apply to the others the same way. */
      var ss = m.srcMain && m.srcMain.ss;
      if (!hasSS(ss) || CPIC[m.pdb]) ss = m.sysSS || (m.sysSS = molSecondary(t, true));
      return Promise.all([ss, molFile(t)]).then(function (r) {
        return { url: r[1].url, format: r[1].format, blob: true, ss: r[0], sys: d, chains: protChains(t) };
      });
    });
  }
  var CON_PAL = { head: ['#eef1f6', '#f2b552', '#c8003f'], tail: ['#eef1f6', '#7fcfc0', '#0b6e60'], solvent: ['#eef1f6', '#8fb0f2', '#17397b'], lipids: ['#eef1f6', '#e58a8f', '#b2182b'], upper: ['#eef1f6', '#e0a3d8', '#7b2a8c'], lower: ['#eef1f6', '#a3c9e0', '#1c5a7d'] };
  var AA = ' ALA ARG ASN ASP CYS GLN GLU GLY HIS HSD HSE HSP ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL ';
  function molFresh() { return { pdb: null, open: false, viewer: null, el: null, src: null, con: {}, color: 0, style: 0, mem: 0, cam: +(sessGet('mol-cam') || 0), busy: false, again: false, first: true, note: '', sel: null, exp: 0, expData: null, expHide: null, expOK: false, sys: 0, systems: [], srcMain: null, pore: 0, poreData: null, plug: 0, plugData: null }; }
  /* orthographic by default, as molecular graphics usually are; perspective on request */
  function molCam() { try { MOL.viewer.plugin.canvas3d.setProps({ camera: { mode: MOL.cam ? 'perspective' : 'orthographic' } }); } catch (e) {} }
  var MOL = molFresh();
  function molReset() {
    var m = MOL; MOL = molFresh(); closeSitePair(m); if(m.overviewAbort)m.overviewAbort.abort(); if(m.mapAbort)m.mapAbort.abort(); if(m.modelBlob)URL.revokeObjectURL(m.modelBlob); for(const site of m.sites||[]){Object.values(site.hitUrls||{}).forEach(u=>URL.revokeObjectURL(u));if(site.blob)URL.revokeObjectURL(site.blob);}
    if (m.viewer) { try { m.viewer.dispose(); } catch (e) {} }
    Object.keys(m.con).forEach(function (k) { if (m.con[k]) URL.revokeObjectURL(m.con[k]); });
    if (m.src && m.src.blob) URL.revokeObjectURL(m.src.url);
    if (m.srcMain && m.srcMain !== m.src && m.srcMain.blob) URL.revokeObjectURL(m.srcMain.url);
  }
  var molLib = null;
  function loadMolstar() {
    if (window.molstar && window.molstar.Viewer) return Promise.resolve(window.molstar);
    if (molLib) return molLib;
    molLib = new Promise(function (ok, no) {
      var l = document.createElement('link'); l.rel = 'stylesheet'; l.href = MOLSTAR + 'theme/light.css'; document.head.appendChild(l);
      var s = document.createElement('script'); s.src = MOLSTAR + 'molstar.js'; s.async = true;
      s.onload = function () { window.molstar && window.molstar.Viewer ? ok(window.molstar) : no(new Error('Mol* did not start')); };
      s.onerror = function () { molLib = null; s.remove(); no(new Error('Mol* could not be downloaded')); };
      document.head.appendChild(s);
    });
    return molLib;
  }
  function molHideGaps(viewer) {
    return import('./molstar-gaps.mjs?v=20261211').then(function (m) { return m.hidePolymerGaps(viewer); });
  }
  /* helices and strands worked out from the coordinates (DSSP), for a system with no MemProtMD snapshot to take them from */
  function molSecondary(t, full) {
    return import('./dssp.mjs?v=20261228').then(function (m) { return m.secondary(t, full); }).catch(function () { return { h: [], s: [] }; });
  }
  /* the 3D file for the viewer: as it is, or as mmCIF where it passes the PDB format's 9999 residues (bigpdb.mjs) */
  function molFile(t) {
    var as = function (text, format) { return { url: URL.createObjectURL(new Blob([text], { type: 'text/plain' })), format: format }; };
    if (t.length < 700000) return Promise.resolve(as(t, 'pdb'));     /* too short to hold 10,000 residues or beads */
    return import('./bigpdb.mjs?v=20261228').then(function (m) { var c = m.toCif(t); return c ? as(c, 'mmcif') : as(t, 'pdb'); })
      .catch(function () { return as(t, 'pdb'); });
  }
  function hasSS(ss) { return !!ss && (ss.h.length > 0 || ss.s.length > 0); }
  function fetchText(u) { return fetch(u).then(function (r) { if (!r.ok) throw new Error(r.status); return r.text(); }); }
  function pdbLines(t, f) { t.split('\n').forEach(function (l) { var k = l.slice(0, 6); if (k === 'ATOM  ' || k === 'HETATM') f(l); }); }
  /* lipids left outside the bilayer (stuck to a large soluble domain, or adrift in the water): drop any whose
     phosphate lies more than 10 Å beyond its leaflet's phosphate plane. The planes come from the lipids in the
     outer half of the box, away from the protein. */
  function strayLipids(t) {
    var L = t.split('\n'), res = [], cur = null, key = null, prot = [0, 0, 0];
    L.forEach(function (l, i) {
      var k = l.slice(0, 6); if (k !== 'ATOM  ' && k !== 'HETATM') { key = null; return; }
      var rn = l.substr(17, 3), x = +l.substr(30, 8), y = +l.substr(38, 8), z = +l.substr(46, 8);
      if (AA1[rn]) { prot[0] += x; prot[1] += y; prot[2]++; key = null; return; }
      var kk = l.substr(17, 10);
      if (kk !== key) { cur = { a: i, b: i, p: null, n: l.substr(22, 4).trim() }; res.push(cur); key = kk; }
      cur.b = i; if (/^P(O4|\d*)$/.test(l.substr(12, 4).trim())) cur.p = [x, y, z];
    });
    var lp = res.filter(function (r) { return r.p; });
    if (lp.length < 40 || !prot[2]) return { L: L, out: [], all: lp };
    var cx = prot[0] / prot[2], cy = prot[1] / prot[2];
    lp.forEach(function (r) { r.d = Math.hypot(r.p[0] - cx, r.p[1] - cy); });
    var med = function (v) { v = v.slice().sort(function (p, q) { return p - q; }); return v[v.length >> 1]; };
    var dm = med(lp.map(function (r) { return r.d; })), zs = lp.filter(function (r) { return r.d > dm; }).map(function (r) { return r.p[2]; });
    var zm = med(zs), up = med(zs.filter(function (z) { return z > zm; })), lo = med(zs.filter(function (z) { return z <= zm; }));
    if (!(up - lo > 25)) return { L: L, out: [], all: lp };
    return { L: L, all: lp, out: lp.filter(function (r) { return r.p[2] > up + 10 || r.p[2] < lo - 10; }) };
  }
  function dropStray(t) {
    var s = strayLipids(t); if (!s.out.length) return t;
    var drop = {}; s.out.forEach(function (r) { for (var i = r.a; i <= r.b; i++) drop[i] = 1; });
    return s.L.filter(function (l, i) { return !drop[i]; }).join('\n');
  }
  /* the same lipids in the simulation movie, found in its first frame: their residue numbers, left out of the
     drawing (the atoms stay, as the trajectory needs them); numbers used by more than one lipid are kept */
  function strayResi(t) {
    var s = strayLipids(t), seen = {}; s.all.forEach(function (r) { seen[r.n] = (seen[r.n] || 0) + 1; });
    return s.out.map(function (r) { return r.n; }).filter(function (n) { return seen[n] === 1 && /^\d+$/.test(n); });
  }
  /* the colourings count the protein's residues in one run from 1. In some snapshots the numbers start again part-way:
     number those in one run too */
  function oneRun(t) {
    var n = 0, at = null, bad = false, L = t.split('\n');
    var out = L.map(function (l) {
      if (l.slice(0, 4) !== 'ATOM' || !(AA1[l.substr(17, 3)] || /^(HI[DEP]|HS[DEP]|CY[MX]|ASH|GLH|LYN|LSN|MSE)$/.test(l.substr(17, 3)))) return l;
      var k = l.substr(17, 10); if (k !== at) { at = k; n++; }
      if (parseInt(l.substr(22, 4), 10) !== n) bad = true;
      return l.slice(0, 22) + ('   ' + n).slice(-4) + ' ' + l.slice(27);
    });
    return bad && n <= 9999 ? out.join('\n') : t;
  }
  function molSource(pdb, base) {
    return fetchText(base + 'structures/web_vis.pdb').then(function (t) {
      if (!/\n(ATOM|HETATM)/.test('\n' + t)) throw new Error('empty');
      var raw = dropStray(t); t = oneRun(raw); var again = t !== raw;
      /* some snapshots leave the chain ID blank; Mol* then cannot match their HELIX and SHEET records to the
         protein and draws helices as thin coils, so give the protein and those records chain A */
      if (/\nATOM  .{15} /.test('\n' + t)) t = t.split('\n').map(function (l) {
        var k = l.slice(0, 6);
        if ((k === 'ATOM  ' || k === 'HETATM') && l.charAt(21) === ' ' && AA1[l.substr(17, 3)]) return l.slice(0, 21) + 'A' + l.slice(22);
        if (k === 'HELIX ') return (l.charAt(19) === ' ' ? l.slice(0, 19) + 'A' + l.slice(20) : l).replace(/^(.{31}) /, '$1A');
        if (k === 'SHEET ') return (l.charAt(21) === ' ' ? l.slice(0, 21) + 'A' + l.slice(22) : l).replace(/^(.{32}) /, '$1A');
        return l;
      }).join('\n');
      var ss = { h: [], s: [] };
      t.split('\n').forEach(function (l) {
        var k = l.slice(0, 5), b, e;
        if (k === 'HELIX') { b = parseInt(l.substr(21, 4), 10); e = parseInt(l.substr(33, 4), 10); if (b <= e) ss.h.push({ beg_auth_seq_id: b, end_auth_seq_id: e }); }
        else if (k === 'SHEET') { b = parseInt(l.substr(22, 4), 10); e = parseInt(l.substr(33, 4), 10); if (b <= e) ss.s.push({ beg_auth_seq_id: b, end_auth_seq_id: e }); }
      });
      /* the file's HELIX/SHEET records (from DSSP on the snapshot) often do not line up with the atoms, and Mol*
         then draws helices as thin coils; without them Mol* works out the secondary structure from the
         coordinates itself. The records are still used above to colour helices and strands. */
      t = t.split('\n').filter(function (l) { return l.slice(0, 5) !== 'HELIX' && l.slice(0, 5) !== 'SHEET'; }).join('\n');
      var geom = null; try { geom = sysGeom(t, ['DPPC']); } catch (e) {}
      /* where the numbers started again, the records count as the file did: past the restart they name the wrong
         residues, and the protein went grey. Work the helices and strands out from the coordinates instead. */
      return Promise.all([again ? molSecondary(t) : ss, molFile(t)]).then(function (r) {
        return { url: r[1].url, format: r[1].format, blob: true, ss: hasSS(r[0]) ? r[0] : ss, geom: geom, chains: protChains(t) };
      });
    }).catch(function () { return { url: 'https://models.rcsb.org/' + pdbCode(pdb) + '.bcif', format: 'bcif', rcsb: true, chains: null }; });
  }
  /* lipids and the two leaflets come from the per-residue file (by chain and residue); heads, tails and solvent from the contact PDB files */
  /* an entry with no simulation yet takes every colouring from its snapshot table */
  var SNAP_CSV = { lipids: 'lipids', head: 'group=Head', tail: 'group=Tail', solvent: 'group=Solvent', upper: 'leaflet=a', lower: 'leaflet=b' };
  var MOL_CSV = { lipids: 'lipids', upper: 'leaflet=a', lower: 'leaflet=b' };
  /* the protein's chain IDs in the order the file lists them, for colouring by subunit */
  function protChains(t) {
    var seen = {}, out = [];
    t.split('\n').forEach(function (l) {
      if (l.slice(0, 4) !== 'ATOM' || !AA1[l.substr(17, 3)]) return;
      var c = l.charAt(21);
      if (c !== ' ' && !seen[c]) { seen[c] = 1; out.push(c); }
    });
    return out;
  }
  /* subunits as runs of the 3D file's residues (numbered 1.. in the per-residue table's order), one per chain
     of the table: the old snapshots often give every chain the same ID, the table keeps them apart */
  function noTable(d) { return !d || !d.csv || !d.csv.rows.length; }
  /* these files can lack chain names, or give every chain the same one: copies of one chain then show as a sequence
     that repeats exactly */
  function named(f) {
    if (f.some(function (r) { return r.chainID !== f[0].chainID; })) return f;
    var n = f.length;
    for (var k = Math.min(24, Math.floor(n / 15)); k > 1; k--) {
      if (n % k) continue;
      var L = n / k, same = true;
      for (var i = L; i < n && same; i++) same = f[i].resName === f[i - L].resName;
      if (same) return f.map(function (r, i) { return Object.assign({}, r, { chainID: String(Math.floor(i / L) + 1) }); });
    }
    return f;
  }
  function molSubunits(base) {
    if ('subunit' in MOL.con) return Promise.resolve(MOL.con.subunit);
    var m = MOL;
    return molRows(base).then(function (d) {
      if (!noTable(d)) return d.csv.rows;
      /* data/subunits.json: their chains, matched to the deposited sequences (tools/memprotmd-subunits) */
      return getJSON('data/subunits.json').catch(function () { return {}; }).then(function (S) {
        if (S[m.pdb]) return { runs: S[m.pdb].map(function (u) { return { id: u[0], beg: u[1], end: u[2] }; }) };
        return groupFile(base, 'head').then(function (f) { return f.every(function (r, i) { return r.auth_seq_id === i + 1; }) ? named(f) : []; });
      });
    }).then(function (rows) {
      if (rows.runs) { m.oneChain = rows.runs.length < 2; return m.oneChain ? null : rows.runs; }
      var runs = [];
      rows.forEach(function (r, i) {
        var k = (r.chainID || '') + (r.chainInstance && r.chainInstance !== '1' ? ' (' + r.chainInstance + ')' : ''), last = runs[runs.length - 1];
        if (last && last.id === k) last.end = i + 1; else runs.push({ id: k, beg: i + 1, end: i + 1 });
      });
      return runs.length > 1 ? runs : null;
    }).catch(function () { return null; }).then(function (r) { m.con.subunit = r; return r; });
  }
  /* an entry simulated in one membrane and shown in its CCD2MD system in two: the system has its own numbering and frame, so its own
     contacts (snapshot.py) and its own fit of the deposited structure (components.py) */
  function inTwo(m) { return !!(m.src && m.src.sys && m.src.sys.two && !PEND[m.pdb]); }
  function molRows(base) { return inTwo(MOL) ? snapData(MOL.pdb) : chainData(base); }
  function molForget(m) {
    Object.keys(m.con).forEach(function (k) { if (typeof m.con[k] === 'string') URL.revokeObjectURL(m.con[k]); });
    m.con = {}; m.expData = null; m.sites = null; m.site = false;
    if (m.mapAbort) m.mapAbort.abort();
    if (m.overviewAbort) m.overviewAbort.abort();
    m.mapAbort = m.overviewAbort = null; m.overview = null; m.overviewOn = false;
  }
  function molContacts(base, g) {
    if (g === 'subunit') return molSubunits(base);
    if (g in MOL.con) return Promise.resolve(MOL.con[g]);
    var m = MOL;
    var prop = PROPS['prop:' + g];
    if (prop) return molRows(base).then(function (d) {
      if (noTable(d)) return fromGroups(base, g);
      return d.csv.rows.map(function (r, i) { return { auth_seq_id: i + 1, value: prop.of(r) }; });
    }).then(function (rows) {
      return URL.createObjectURL(new Blob([JSON.stringify(rows)], { type: 'application/json' }));
    }).catch(function () { return null; }).then(function (u) { if (m === MOL) m.con[g] = u; else if (u) URL.revokeObjectURL(u); return u; });
    var csvs = PEND[m.pdb] || inTwo(m) ? SNAP_CSV : MOL_CSV;
    if (csvs[g]) {
      var col = csvs[g];
      if (m.pdb && isFlip(m.pdb) && (g === 'upper' || g === 'lower')) col = g === 'upper' ? 'leaflet=b' : 'leaflet=a';   /* the entry is shown turned over */
      return molRows(base).then(function (d) {
        if (noTable(d)) return fromGroups(base, g);
        /* the 3D files number every residue of every chain in one run from 1, in the per-residue file's order */
        var rows = d.csv.rows.map(function (r, i) { return { auth_seq_id: i + 1, value: Math.max(0, Math.min(1, parseFloat(r[col]) || 0)) }; });
        if (!rows.length) throw new Error('empty');
        return rows;
      }).then(function (rows) {
        return URL.createObjectURL(new Blob([JSON.stringify(rows)], { type: 'application/json' }));
      }).catch(function () { return null; }).then(function (u) { if (m === MOL) m.con[g] = u; else if (u) URL.revokeObjectURL(u); return u; });
    }
    return groupFile(base, g).then(function (rows) {
      return URL.createObjectURL(new Blob([JSON.stringify(rows)], { type: 'application/json' }));
    }).catch(function () { return null; }).then(function (u) { if (m === MOL) m.con[g] = u; else if (u) URL.revokeObjectURL(u); return u; });
  }
  /* the simulation's contacts with one group, one value a residue, with its name and chain */
  function groupFile(base, g) {
    return fetchText(base + 'structures/group_' + g + '.contacts.pdb').then(function (t) {
      var rows = [], at = null;
      pdbLines(t, function (l) {
        var n = parseInt(l.substr(22, 4), 10), b = parseFloat(l.substr(60, 6)), k = l.substr(17, 10), last = rows[rows.length - 1];
        if (isNaN(n) || isNaN(b)) return;
        if (k === at) { if (b > last.value) last.value = b; return; }
        at = k; rows.push({ auth_seq_id: n, value: b, resName: l.substr(17, 3), chainID: l.charAt(21).trim() });
      });
      if (!rows.length) throw new Error('empty');
      if (rows.some(function (r, i) { return r.auth_seq_id !== i + 1; })) rows.forEach(function (r, i) { r.auth_seq_id = i + 1; });   /* as oneRun does for the 3D file */
      return rows;
    });
  }
  /* for an entry whose per-residue table was never made: the same colourings from those files. Lipid is the larger of
     its head-group and tail contacts; which leaflet it was cannot be told */
  function fromGroups(base, g) {
    if (inTwo(MOL)) return Promise.reject(new Error('none'));      /* the simulation's, and not of this system */
    return Promise.all([groupFile(base, 'head'), groupFile(base, 'tail')]).then(function (f) {
      if (f[0].length !== f[1].length) throw new Error('the files differ');
      var prop = PROPS['prop:' + g]; if (!prop && g !== 'lipids') throw new Error('none');
      return f[0].map(function (r, i) { return { auth_seq_id: r.auth_seq_id, value: prop ? prop.of(r) : Math.max(r.value, f[1][i].value) }; });
    });
  }
  /* ---------- the deposited structure laid over the snapshot ----------
     data/components/<entry>.json, built weekly by .github/memprotmd/components.py: biological assembly 1 (or the
     asymmetric unit), the transform that superposes it on the snapshot, and every component with its class and an MVS
     selector. Class names, colours and default visibility: data/components/classes.json, shared with the script. */
  var EXP_ORDER = ['experimental_protein', 'antibody_binder', 'fusion_partner', 'stabilising_g_protein', 'lipid', 'ligand', 'ion', 'modification', 'detergent', 'additive', 'unclassified'];
  var EXP_NAMED = { neutral: '#9aa3b5', grey: '#e0e0e0' };
  /* used only if classes.json cannot be read; the same values */
  var EXP_FALL = { experimental_protein: '#9aa3b5', antibody_binder: '#b8a3e0', fusion_partner: '#e4572e', stabilising_g_protein: '#b08968', lipid: '#3d3d3d', ligand: '#d1008f', ion: '#00b8d4', modification: '#a6c936', detergent: '#bcaaa4', additive: '#c8c8c8', unclassified: '#e0e0e0' };
  var EXP_POLY = { experimental_protein: 1, antibody_binder: 1, fusion_partner: 1, stabilising_g_protein: 1 };
  var EXP_IDX = null, EXP_CLS = null;
  function expIndex() {
    if (!EXP_IDX) EXP_IDX = Promise.all([getJSON('data/components/index.json'), getJSON('data/components/classes.json')]).then(function (r) {
      var have = {}; (r[0].entries || []).forEach(function (p) { have[p] = 1; }); (r[0].two || []).forEach(function (p) { have[p + '.two'] = 1; }); EXP_CLS = r[1]; return have;
    }).catch(function () { return {}; });
    return EXP_IDX;
  }
  function expColour(c) {
    var k = EXP_CLS && EXP_CLS[c] && EXP_CLS[c].colour;
    return (k && k.charAt(0) === '#') ? k : (k && EXP_NAMED[k]) || EXP_FALL[c] || '#9aa3b5';
  }
  function expLabel(c) { return (EXP_CLS && EXP_CLS[c] && EXP_CLS[c].label) || c.replace(/_/g, ' '); }
  function expLoad(pdb) {
    var m = MOL; if (m.expData) return Promise.resolve(m.expData);
    var two = inTwo(m);
    return getJSON('data/components/' + pdb + (two ? '.two' : '') + '.json').then(function (d) {
      if (m !== MOL || two !== inTwo(m)) return null;
      m.expData = d; m.expHide = {};
      EXP_ORDER.forEach(function (c) { if (EXP_CLS && EXP_CLS[c] && EXP_CLS[c].visible === false) m.expHide[c] = 1; });
      return d;
    });
  }
  /* the transform from the file, then the entry's turn-over when it is shown flipped (as the snapshot is) */
  function expXf(t) {
    var r = t.rotation.slice(), v = t.translation.slice();
    if (isFlip(MOL.pdb)) [0, 2].forEach(function (i) { for (var j = 0; j < 3; j++) r[j * 3 + i] = -r[j * 3 + i]; v[i] = -v[i]; });
    return { kind: 'transform', params: { rotation: r, translation: v } };
  }
  function expTree() {
    var d = MOL.expData, hide = MOL.expHide || {}, by = {}, kids = [expXf(d.transform)];
    d.components.forEach(function (c) { (by[c['class']] = by[c['class']] || []).push(c); });
    /* a helper region inside a target chain (a fused BRIL or T4 lysozyme) is cut out of that chain's protein, so
       each can be shown or hidden on its own */
    var cut = {}; (by.fusion_partner || []).concat(by.antibody_binder || [], by.stabilising_g_protein || []).forEach(function (c) {
      var x = c.selector; if (c.whole_chain) return;
      /* newer files give the region by position in the sequence (label_seq_id), which always increases; author
         numbers jump at a fusion (2RH1: receptor ...231, T4L 1002-1161, receptor 263...) */
      if (x.beg_label_seq_id != null) (cut[c.chain] = cut[c.chain] || []).push({ lab: x.label_asym_id, b: x.beg_label_seq_id, e: x.end_label_seq_id });
      else if (x.beg_auth_seq_id != null) (cut[c.chain] = cut[c.chain] || []).push({ b: x.beg_auth_seq_id, e: x.end_auth_seq_id });
    });
    function polySel(list) {
      var out = [];
      list.forEach(function (c) {
        var holes = c.whole_chain && cut[c.chain];
        if (!holes) { out.push(c.selector); return; }
        holes.sort(function (a, b) { return a.b - b.b; });
        var from = null, lab = holes[0].lab;
        function piece(b, e) {
          var x = lab ? { label_asym_id: lab } : { auth_asym_id: c.chain };
          if (b != null) x[lab ? 'beg_label_seq_id' : 'beg_auth_seq_id'] = b;
          if (e != null) x[lab ? 'end_label_seq_id' : 'end_auth_seq_id'] = e;
          out.push(x);
        }
        holes.forEach(function (h) { if (h.b > 1 || !lab) piece(from, h.b - 1); from = h.e + 1; });
        piece(from, null);
      });
      return out;
    }
    EXP_ORDER.forEach(function (k) {
      var list = by[k]; if (!list || !list.length || hide[k]) return;
      var col = { kind: 'color', params: { color: expColour(k) } }, rep;
      if (EXP_POLY[k]) rep = { kind: 'representation', params: { type: 'cartoon' }, children: k === 'experimental_protein' ? [col, { kind: 'opacity', params: { opacity: 0.6 } }] : [col] };
      else if (k === 'ion') rep = { kind: 'representation', params: { type: 'spacefill', size_factor: 0.9 }, children: [col] };
      else rep = { kind: 'representation', params: { type: 'ball_and_stick' }, children: [col] };
      kids.push({ kind: 'component', params: { selector: EXP_POLY[k] ? polySel(list) : list.map(function (c) { return c.selector; }) }, children: [rep] });
    });
    return { kind: 'download', params: { url: 'https://models.rcsb.org/' + pdbCode(MOL.pdb) + '.bcif' }, children: [{ kind: 'parse', params: { format: 'bcif' }, children: [
      { kind: 'structure', params: d.assembly_id ? { type: 'assembly', assembly_id: String(d.assembly_id) } : { type: 'model' }, children: kids }] }] };
  }
  function densityScene(top,d,flip,level,diff,local,hide,wide=false,membrane=true,hit='both') {
   const t=d.t, r=t.rotation.slice(),v=t.translation.slice();
   if(flip) for(const i of [0,2]) { v[i]*=-1; for(let j=0;j<3;j++)r[3*j+i]*=-1; }
   const kids=top[1].children[0].children[0].children;
   if(local){
     for(const k of kids) if(k.kind==='component') k.children=k.children.filter(n=>n.kind!=='focus');
     const c=d.centre.map((x,i)=>flip&&i!==1?-x:x);
     if(membrane)kids.push({kind:'component',params:{selector:['DPP','DPPC'].map(label_comp_id=>({label_comp_id,type_symbol:'P'}))},children:[
      {kind:'representation',params:{type:'spacefill',size_factor:.85},children:[{kind:'color',params:{color:'#e0a526'}},{kind:'opacity',params:{opacity:.42}}]}]});
     if(wide&&Number.isFinite(d.t.membrane_centre_z))c[2]=d.t.membrane_centre_z*(flip?-1:1);
     top.push({kind:'camera',params:{target:c,position:[c[0]+(flip?-1:1)*(wide?30:12),c[1]+(wide?68:29),c[2]],up:[0,0,flip?-1:1]}});
   }
   const node=(kind,params,children)=>({kind,params,children});
   if(d.hits && hit!=='none'){
    d.hitUrls=d.hitUrls||{};
    for(const key of Object.keys(d.hits)){
     if(hit!=='both'&&hit!==key)continue;
     if(d.selector){
       kids.push(node('component',{selector:['DPP','DPPC'].map(label_comp_id=>({...d.hits[key],label_comp_id}))},[node('representation',{type:'ball_and_stick',size_factor:.65},[node('color',{color:hitColour(d,key)})])]));
       continue;
     }
     if(!d.hitUrls[key])d.hitUrls[key]=URL.createObjectURL(new Blob([d.hits[key]],{type:'text/plain'}));
     const draw=[node('component',{selector:'all'},[node('representation',{type:'ball_and_stick',size_factor:.65},[
      node('color',{color:hitColour(d,key)})])])];
     if(flip)draw.unshift(node('transform',{rotation:[-1,0,0,0,1,0,0,0,-1]}));
     top.push(node('download',{url:d.hitUrls[key]},[node('parse',{format:'pdb'},[node('structure',{type:'model'},draw)])]));
    }
   }
   if(!hide && d.selector){
     top.push(node('download',{url:d.url},[node('parse',{format:'bcif'},[node('structure',{type:'model'},[
       node('transform',{rotation:r,translation:v}),
       node('component',{selector:d.selector},[node('representation',{type:d.atoms.length===1?'spacefill':'ball_and_stick',size_factor:.8},[
         node('color',{color:'#e68a16'}),node('color',{selector:{type_symbol:'O'},color:'#ca3249'})])])])])]));
   } else if(!hide){
    if(!d.blob)d.blob=URL.createObjectURL(new Blob([d.pdb],{type:'text/plain'}));
    top.push(node('download',{url:d.blob},[node('parse',{format:'pdb'},[node('structure',{type:'model'},[
      node('transform',{rotation:r,translation:v}),
      node('component',{selector:'all'},[node('representation',{type:'ball_and_stick',size_factor:.8},[
       node('color',{color:'#e68a16'}),node('color',{selector:{type_symbol:'O'},color:'#ca3249'})])])])])]));
   }
   for(const k of [level,...(diff?['3','-3']:[])]){
    const mesh=d.meshes[k];if(!mesh||!mesh.indices.length)continue;
    const vertices=mesh.vertices.map((_,i)=>{let j=i%3,a=i-j;return v[j]+r[j]*mesh.vertices[a]+r[j+3]*mesh.vertices[a+1]+r[j+6]*mesh.vertices[a+2]});
    const color=d.em?'#2557c5':k==='3'?'#039355':k==='-3'?'#d71c52':'#2557c5';
    top.push(node('primitives',{color,opacity:local ? MOL.density.opacity : (MOL.overviewOpacity || 1)},[node('primitive',{kind:'lines',vertices,indices:mesh.indices,color,width:0.48,tooltip:pdbCode(MOL.pdb).toUpperCase()+' · '+k+' σ'})]));
   }
  }
  function hitKeys(d){return Object.keys(d.hits).sort((a,b)=>d.scores[b]-d.scores[a])}
  function hitColour(d,key){return ['#008b76','#a337be','#c45118','#75623d','#265e90','#7c9254'][hitKeys(d).indexOf(key)%6]||'#39516b'}
  /* 2J8S density pilot. Keep the normal viewer state intact while inspecting sites. */
  function densityControls(c, base) {
    var m = MOL;
    if (!m.src) return;
    var id = pdbCode(m.pdb), pilot = id === '2j8s' && !m.src.rcsb;
    var method = (byId[m.pdb] || [])[3] || '';
    var em = /ELECTRON MICROSCOPY/i.test(method);
    var bar = c.querySelector('.molbar'), note = c.querySelector('#mol-note');
    var panel = document.createElement('div');
    panel.className = 'molbar';
    bar.insertBefore(panel, note);
    function overviewControls() {
      if (!m.exp || !m.expData?.transform || m.src.rcsb || !/X-RAY|ELECTRON MICROSCOPY/i.test(method)) return;
      var group = row('Density', 'Experimental density');
      function toggle(on,level) {
        if (m !== MOL || !m.exp || m.overviewOn === on && !level) return;
        m.overviewOn = on;
        m.overviewError = '';
        if (m.overviewAbort) m.overviewAbort.abort();
        m.overviewAbort = null;
        if (!on || (m.overview && !level)) { refresh(false); return; }
        var abort = m.overviewAbort = new AbortController();
        var timer = setTimeout(function () { abort.abort(); }, 40000);
        render();
        async function load() {
          var tools = await import('./ccd-sites.mjs?v=compare2');
          // Wait for the RCSB model to be present in the Mol* hierarchy.
          while (m.busy || !m.viewer) {
            abort.signal.throwIfAborted();
            await new Promise(function (resolve) { setTimeout(resolve, 100); });
          }
          return tools.overview(m,id,String(method),abort.signal,level);
        }
        load().then(function (result) {
          if (m.overviewAbort === abort) m.overview = result;
        }).catch(function (err) {
          if (m.overviewAbort !== abort) return;
          console.warn('Experimental density',err);
          m.overviewOn = false;
          m.overviewError = /too large/.test(err.message) ? 'Overview too large. Try Binding sites.' : 'Density unavailable';
        }).finally(function () {
          clearTimeout(timer);
          if (m !== MOL || m.overviewAbort !== abort) return;
          m.overviewAbort = null;
          if (!m.site) molControls(base);
          if (!m.site && m.overview) molPaint(base);
        });
      }
      button(group,'Off',!m.overviewOn,function () { toggle(false); });
      button(group,'On',!!m.overviewOn,function () { toggle(true); });
      var status = document.createElement('span');
      status.className = 'small muted'; status.setAttribute('aria-live','polite');
      status.textContent = m.overviewError || (m.overviewAbort ? 'Loading map…' :
        m.overviewOn && m.overview ? m.overview.name + ' overview · ' + m.overview.level + ' σ (sampled)' : '');
      group.parentNode.appendChild(status);
      if (m.overviewOn && m.overview && !m.overviewAbort) {
        var contours = row('Contour','Overview contour');
        (em?[1,2,3,4,5]:[1,1.5,2,2.5]).forEach(function (level) {
          button(contours,level+' σ',level===Number(m.overview.level),function () { toggle(true,level); });
        });
        opacityControls(true);
      }
    }
    m.redrawPanel = render;
    var state = m.density || (m.density = { radius:3.2, opacity:1, clip:'ligand', compare:false, index: 0, level: em ? '3' : '1', hit: 'both', wide: true, membrane: true, ligand: true, protein: true, diff: false });

    function row(title, name) {
      var line = document.createElement('div');
      line.className = 'molrow';
      line.innerHTML = '<span class="eyebrow">' + title + '</span><div class="seg" role="group" aria-label="' + name + '"></div>';
      panel.appendChild(line);
      return line.lastChild;
    }
    function button(group, label, pressed, fn, color) {
      var b = document.createElement('button');
      b.type = 'button';
      if (pressed !== null) b.setAttribute('aria-pressed', String(pressed));
      if (color) {
        if (group.getAttribute('aria-label') === 'Site layers') group.classList.add('expseg');
        b.style.display = 'inline-flex'; b.style.alignItems = 'center'; b.style.gap = '0.35rem';
        var dot = document.createElement('span');
        dot.className = 'expdot'; dot.style.background = color; b.appendChild(dot);
      }
      b.appendChild(document.createTextNode(label));
      b.onclick = fn; group.appendChild(b);
      return b;
    }
    function refresh(reset) {
      if (m !== MOL) return;
      if (reset) m.resetSite = true;
      var controls = Array.from(panel.querySelectorAll('button,select'));
      var focus = controls.indexOf(document.activeElement);
      render();
      var target = panel.querySelectorAll('button,select')[focus];
      if (target) target.focus({ preventScroll: true });
      if (m.viewer) molPaint(base);
    }
    function opacityControls(overview) {
      var alpha = row('Opacity',overview?'Overview opacity':'Map opacity');
      [0.25,0.5,0.75,1].forEach(function (a) {
        button(alpha,Math.round(a*100)+'%',a===(overview?(m.overviewOpacity||1):state.opacity),function () {
          if (overview) m.overviewOpacity=a; else state.opacity=a;
          refresh(false);
        });
      });
    }
    function chooseHit(value) {
      state.hit = value;
      if (value==='none') { state.clip='ligand'; state.compare=false; }
      requestMap(); refresh(false);
    }
    function requestMap() {
      if (!m.site || !m.sites.length) return;
      if (m.mapAbort) m.mapAbort.abort();
      var d = m.sites[state.index];
      m.mapAbort = null;
      if (!hitKeys(d).length) { state.clip='ligand'; state.compare=false; }
      var hit = state.clip==='lipid' ? state.hit : null;
      var key = state.radius+'|'+(hit||'ligand');
      if (pilot && !d.original) d.original=d.meshes;
      if (pilot && !hit && state.radius===3.2) {
        d.loading=false; d.loaded=false; d.meshes=d.original; d.mapError=''; return;
      }
      if (d.loaded && d.crop===key) { d.loading=false; return; }
      d.em = em; d.mapError = ''; d.loaded=false; d.meshes={};
      var abort = m.mapAbort = new AbortController();
      d.loading = true;
      var timer = setTimeout(function () { abort.abort(); }, 25000);
      var radius = state.radius;
      import('./ccd-sites.mjs?v=compare2').then(function (tools) {
        if (pilot) m.mapSource=Promise.resolve('x-ray/'+id);
        return tools.loadMap(m,d,abort.signal,radius,hit);
      }).then(function (msg) {
        if (m.mapAbort!==abort) return;
        d.crop = key;
        d.mapError = msg;
        d.loaded = true;
      }).catch(function () {
        if (m.mapAbort===abort) d.mapError = 'PDBe density unavailable';
      }).finally(function () {
        clearTimeout(timer);
        if (m !== MOL || !m.site || m.mapAbort !== abort) return;
        d.loading = false;
        // Limit cached contours when cycling through large structures.
        m.mapCache = (m.mapCache || []).filter(x => x !== d).concat(d);
        if (m.mapCache.length > 5) {
          var old = m.mapCache.shift(); old.meshes = {}; old.loaded = false; old.box=null;
        }
        refresh(false);
      });
    }
    function changeSite(index) {
      state.index = (index + m.sites.length) % m.sites.length;
      if (state.hit !== 'none') state.hit = 'both';
      requestMap();
      refresh(true);
    }
    function render() {
      panel.replaceChildren();
      Array.from(bar.children).forEach(function (item) {
        if (item.classList.contains('molrow')) item.style.display = m.site ? 'none' : '';
      });
      if (!m.site) overviewControls();
      var view = row('CCD sites', 'Experimental site view');
      if (!m.site) {
        var open = button(view, pilot ? 'Binding sites (11)' : 'Binding sites', null, async function () {
          open.disabled = true; open.textContent = 'Loading sites…';
          try {
            if (!m.sites && pilot) m.sites = await getJSON('data/density/2j8s-sites.json');
            if (!m.sites) {
              if (!m.viewer || m.busy) await new Promise(function (resolve,reject) {
                var ticks = 0, timer = setInterval(function () {
                  if (m !== MOL || ++ticks > 250) { clearInterval(timer); reject(Error('Viewer not ready')); }
                  else if (m.viewer && !m.busy) { clearInterval(timer); resolve(); }
                }, 100);
              });
              m.siteTools = await import('./ccd-sites.mjs?v=compare2');
              var meta = !m.src.rcsb && (await expIndex())[m.pdb + (inTwo(m) ? '.two' : '')] ? await expLoad(m.pdb).catch(function () {return null;}) : null;
              if (m !== MOL) return;
              m.sites = await m.siteTools.loadSites(m,id,meta,method);
            }
            if (!m.sites.length) {open.textContent = 'No non-water CCD sites';return;}
            if (m !== MOL) return;
            m.site = true; requestMap(); refresh(true);
          } catch (err) {
            console.warn('CCD site loading failed',err);m.site = false; open.disabled = false; open.textContent = 'Retry binding sites';
          }
        });
        return;
      }
      var d = m.sites[state.index];
      button(view, 'Full view', false, function () { m.site = false; state.compare=false; if(m.mapAbort)m.mapAbort.abort(); m.mapAbort=null; refresh(true); });
      if(d.aligned!==false) button(view, 'Site + bilayer', state.wide, function () { state.wide = state.membrane = true; refresh(true); });
      button(view, 'Close-up', !state.wide || d.aligned===false, function () { state.wide = false; refresh(true); });
      var matched = hitKeys(d).length>0;
      if (matched) {
        var layout = row('Compare','Comparison layout');
        button(layout,'Overlay',!state.compare,function () {state.compare=false; refresh(false);});
        button(layout,'Side by side',state.compare,function () {
          if (state.hit==='none') state.hit='both';
          m.compareError=false;state.compare=true; state.wide=false; refresh(true);
        });
      }
      var nav = row('CCD site', 'CCD site navigation');
      button(nav, '‹ Previous', null, function () { changeSite(state.index - 1); });
      var select = document.createElement('select');
      select.setAttribute('aria-label', 'CCD site');
      select.className = 'small';
      select.style.cssText = 'background:var(--surface);color:inherit;font-family:inherit;border:0;border-radius:7px;cursor:pointer';
      m.sites.forEach(function (s,i) { select.add(new Option(s.label, i)); });
      select.selectedIndex = state.index;
      select.onchange = function () { changeSite(select.selectedIndex); };
      nav.appendChild(select);
      button(nav, 'Next ›', null, function () { changeSite(state.index + 1); });
      var count = document.createElement('span');
      count.className = 'small muted'; count.setAttribute('aria-live', 'polite');
      count.textContent = (state.index + 1) + ' / ' + m.sites.length;
      nav.parentNode.firstChild.appendChild(document.createElement('br'));
      nav.parentNode.firstChild.appendChild(count);
      if (matched && !d.mapError) {
        var centre = row('Clip around','Density clipping centre');
        button(centre,'CCD',state.clip==='ligand',function () { state.clip='ligand';requestMap();refresh(false); });
        button(centre,'DPPC',state.clip==='lipid',function () {
          if (state.hit==='none') state.hit='both';
          state.clip='lipid';requestMap();refresh(false);
        });
      }
      if (!d.mapError || state.radius!==3.2 || state.clip!=='ligand') {
        var radius = row('Radius','Clipping radius');
        [2,3.2,5,8].forEach(function (r) {
          button(radius,r+' Å',state.radius===r,function () {state.radius=r;requestMap();refresh(false);});
        });
      }
      if (d.loading || d.mapError) {
        var mapStatus = row('Map', 'Density status');
        mapStatus.className = 'small muted';
        mapStatus.textContent = d.loading ? 'Loading local density…' : d.mapError;
        if(d.mapError && state.clip==='lipid')button(mapStatus,'Return to CCD',null,function(){state.clip='ligand';requestMap();refresh(false)});
      } else {
      var levels = row(em?'EM map':'X-ray map', 'Main map contour');
      (em?['off','1','2','3','4','5']:['off','0.8','1','1.5','2']).forEach(function (k) {
        button(levels, k === 'off' ? 'Off' : k + ' σ', state.level === k, function () { state.level = k; refresh(false); });
      });
      opacityControls(false);
      }
      var layers = row('Show', 'Site layers');
      [['membrane','Bilayer','#e0a526'],['ligand','Ligand','#e68a16'],['protein','Protein','#94acc0'],['diff','Difference ±3 σ','#039355']].forEach(function (item) {
        var k = item[0];
        if ((k==='ligand' && state.compare) || (k==='membrane' && d.aligned===false) || (k==='diff' && (em || !d.meshes['-3']))) return;
        button(layers, item[1], state[k], function () { state[k] = !state[k]; refresh(false); }, item[2]);
      });
      var lipids = row('DPPC', 'Overlapping lipids'), keys = hitKeys(d);
      if (!keys.length) {
        lipids.className = 'small muted'; lipids.textContent = d.hasLipids===false?'No aligned DPPC snapshot':'No DPPC within 2 Å';
      } else {
        if (keys.length > 1) button(lipids, 'All', state.hit === 'both', function () { chooseHit('both'); });
        keys.forEach(function (key) {
          button(lipids, key + ' (' + d.scores[key] + '/' + (d.atoms ? d.atoms.length : 35) + ')', state.hit === key || (keys.length === 1 && state.hit === 'both'), function () { chooseHit(key); }, hitColour(d,key));
        });
        button(lipids, 'Off', state.hit === 'none', function () { chooseHit('none'); });
      }
    }
    render();
  }
  // Both viewers are in the same membrane frame. Share target, zoom and orientation.
  function closeSitePair(m) {
    var pair = m.pair;
    if (!pair) return;
    m.pair = null;
    pair.listeners.forEach(function (s) { s.unsubscribe(); });
    if (pair.viewer) { try { pair.viewer.dispose(); } catch (e) {} }
    pair.right.remove();
    pair.leftTag.remove();
    pair.left.style.right = '';
    pair.host.style.aspectRatio = '';
    pair.host.style.maxHeight = '';
    pair.col.style.gridColumn = '';
    if (m.viewer) m.viewer.handleResize();
  }
  function copySiteCamera(pair, from, to) {
    if (pair.syncing || !from || !to) return;
    var src = from.plugin.canvas3d.camera, dest = to.plugin.canvas3d.camera;
    var a = src.getSnapshot(), b = dest.getSnapshot();
    if (['position','up','target'].every(k => a[k].every((x,i) => Math.abs(x-b[k][i]) < 1e-5)) &&
        Math.abs(a.radius-b.radius) < 1e-5 && a.mode===b.mode && Math.abs(a.fov-b.fov)<1e-5) return;
    pair.syncing = true;
    try {
      dest.setState({position:a.position.slice(),target:a.target.slice(),up:a.up.slice(),radius:a.radius,mode:a.mode,fov:a.fov},0);
      to.plugin.canvas3d.requestDraw();
    } finally { pair.syncing = false; }
  }
  async function openSitePair(m) {
    var host = m.el.parentNode, col = host.closest('.herocol');
    var left = m.el.querySelector('.mol-canvas'), right = document.createElement('div');
    right.style.cssText = 'position:absolute;inset:0 0 0 50%;border-left:1px solid var(--line)';
    var canvas = document.createElement('div'); canvas.className = 'mol-canvas';
    canvas.setAttribute('aria-label','Simulated lipid view'); right.appendChild(canvas);
    function tag(el,label) {
      var t = document.createElement('span'); t.className = 'eyebrow';
      t.style.cssText = 'position:absolute;left:8px;top:8px;background:var(--surface);border-radius:6px;padding:4px 7px;pointer-events:none;z-index:2';
      t.textContent = label; el.appendChild(t); return t;
    }
    left.style.right = '50%'; col.style.gridColumn = '1 / -1';
    host.style.aspectRatio = '2 / 1'; host.style.maxHeight = '65vh';
    m.el.appendChild(right);
    var pair = m.pair = {host,col,left,right,leftTag:tag(m.el,'Experimental'),listeners:[]};
    tag(right,'Simulated DPPC');
    m.viewer.handleResize();
    // Keep both panel headings below the site's sticky navigation on entry.
    var bar = document.querySelector('.bar'), rect = host.getBoundingClientRect();
    var inset = (bar ? bar.getBoundingClientRect().bottom : 0) + 8;
    if (rect.top < inset || rect.bottom > window.innerHeight) window.scrollBy(0,rect.top-inset);
    var other = await window.molstar.Viewer.create(canvas,{
      layoutIsExpanded:false,layoutShowControls:false,layoutShowRemoteState:false,layoutShowSequence:false,
      layoutShowLog:false,layoutShowLeftPanel:false,viewportShowExpand:false,viewportShowSelectionMode:false,
      viewportShowAnimation:false,viewportShowTrajectoryControls:false,viewportShowSettings:false,
      viewportShowControls:false,viewportBackgroundColor:'#ffffff',collapseLeftPanel:true
    });
    if (m !== MOL || m.pair !== pair) { other.dispose(); return; }
    pair.viewer = other;
    molShortLabels(other);
    for (const [from,to] of [[m.viewer,other],[other,m.viewer]]) {
      pair.listeners.push(from.plugin.canvas3d.camera.changed.subscribe(function () {
        if (!pair.painting && m.pair===pair) copySiteCamera(pair,from,to);
      }));
    }
  }
  async function paintSiteScene(m,keepCamera) {
    var compare = m.site && m.density.compare && m.density.hit!=='none' && hitKeys(m.sites[m.density.index]).length;
    if (!compare && m.pair) closeSitePair(m);
    if (compare && !m.pair) {
      try { await openSitePair(m); }
      catch (error) {
        closeSitePair(m); m.density.compare = false;
        if (m === MOL) { m.compareError = true; m.redrawPanel(); }
      }
    }
    if (m !== MOL) return;
    var pair = m.pair;
    function show(viewer,side) {
      return viewer.loadMvsData(JSON.stringify(molTree(side)), 'mvsj', { keepCamera, doNotReportErrors:true });
    }
    if (!pair) return show(m.viewer);
    pair.painting = true;
    try {
      await Promise.all([show(m.viewer,'experiment'),show(pair.viewer,'simulation')]);
      if (m !== MOL || m.pair!==pair) return;
      await molHideGaps(pair.viewer);
      pair.viewer.plugin.canvas3d.setProps({camera:{mode:m.cam?'perspective':'orthographic'}});
      copySiteCamera(pair,m.viewer,pair.viewer);
    } finally { pair.painting=false; }
  }
  /* the permeation path as a smooth tube as wide as the path, after CHAP (Klesse et al., 2019), coloured without steps by its
     radius, dark where narrow, or by its wall: MemProtMD's own scale of lipid against water contact, water-loving to greasy */
  var PORE_COL = { radius: [[0, [110, 37, 6]], [1.15, [163, 63, 12]], [2.3, [204, 94, 18]], [4, [232, 146, 47]], [6, [246, 200, 110]], [9, [255, 247, 215]]],
    wall: [[-1.5, [0, 105, 92]], [-0.75, [102, 176, 166]], [0, [226, 226, 226]], [0.6, [228, 200, 140]], [1.25, [166, 105, 24]]] };
  function poreCol(kind, v) {
    var C = PORE_COL[kind], i = 1; while (i < C.length - 1 && v > C[i][0]) i++;
    var a = C[i - 1], b = C[i], f = Math.max(0, Math.min(1, (v - a[0]) / (b[0] - a[0])));
    return '#' + a[1].map(function (x, k) { return ('0' + Math.round(x + f * (b[1][k] - x)).toString(16)).slice(-2); }).join('');
  }
  function poreKey(kind, plug) {
    var C = PORE_COL[kind], lo = C[0][0], top = C[C.length - 1][0], pc = function (v) { return (100 * (v - lo) / (top - lo)).toFixed(1) + '%'; };
    return ' <span class="pore-key">' + (kind === 'radius' ? 'Radius of the path (Å)' : plug ? 'Lining of each space' : 'Wall of the path') + '<span class="pk-bar" style="background:linear-gradient(90deg,' + C.map(function (c) { return poreCol(kind, c[0]) + ' ' + pc(c[0]); }).join(',') + ')"></span><span class="pk-ticks">' +
      (kind === 'radius' ? [0, 1.15, 2.3, 4, 6, 9].map(function (v) { return '<span style="left:' + pc(v) + '">' + (v === top ? v + '+' : v) + '</span>'; }) : ['<span style="left:0">Suits water</span>', '<span style="left:100%">Greasy</span>']).join('') +
      '</span><span class="pk-note">' + (kind === 'radius' ? 'Under 1.15 is too narrow for water; 1.15 to 2.3 takes about one.' : 'From how often each amino acid touches lipid tails or water in MemProtMD’s simulations. ' + (plug ? 'Each tube is as wide as the space. ' + ((MOL.plugData.inside || []).length ? 'Lipids inside are in dark red.' : 'A greasy one is likely to hold lipid.') : 'A narrow, greasy stretch can keep water out.')) + '</span></span>';
  }
  /* rings round the path, 0.4 Å apart, joined into one surface */
  function poreTube(way, kind, name) {
    var STEP = 0.4, N = 28, at = [], len = [0], i, k, out = { v: [], t: [], g: [], c: {}, tip: {} };
    for (i = 1; i < way.length; i++) len.push(len[i - 1] + Math.hypot(way[i][0] - way[i - 1][0], way[i][1] - way[i - 1][1], way[i][2] - way[i - 1][2]));
    var L = len[len.length - 1]; if (way.length < 3 || L < 3) return out;
    for (var d = 0, n = 1; d <= L; d += STEP) { while (n < way.length - 1 && len[n] < d) n++; var f = (d - len[n - 1]) / (len[n] - len[n - 1] || 1); at.push((way[0].length > 4 ? [0, 1, 2, 3, 4] : [0, 1, 2, 3]).map(function (q) { return way[n - 1][q] + f * (way[n][q] - way[n - 1][q]); })); }
    function smooth(q, wide) {
      return at.map(function (_, m) { var w = 0, x = 0; for (var o = Math.max(0, m - 12); o <= Math.min(at.length - 1, m + 12); o++) { var g = Math.exp(-0.5 * Math.pow((o - m) * STEP / wide, 2)); w += g; x += g * at[o][q]; } return x / w; });
    }
    var X = smooth(0, 1.6), Y = smooth(1, 1.6), Z = smooth(2, 1.6), R = smooth(3, 0.9).map(function (r, m) { return Math.max(0.25, Math.min(r, at[m][3] + 0.35)); });
    function unit(a) { var l = Math.hypot(a[0], a[1], a[2]) || 1; return [a[0] / l, a[1] / l, a[2] / l]; }
    function cross(a, b) { return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]; }
    var side = [1, 0, 0];
    for (i = 0; i < at.length; i++) {
      /* the wider the pore, the further along the path its direction is taken from, so that rings do not cross */
      var w = Math.max(3, Math.round(R[i] / STEP)), a = Math.max(0, i - w), b = Math.min(at.length - 1, i + w), t = unit([X[b] - X[a], Y[b] - Y[a], Z[b] - Z[a]]), up = unit(cross(t, side));
      side = cross(up, t);
      for (k = 0; k < N; k++) { var h = 2 * Math.PI * k / N, c = R[i] * Math.cos(h), e = R[i] * Math.sin(h); out.v.push(X[i] + c * side[0] + e * up[0], Y[i] + c * side[1] + e * up[1], Z[i] + c * side[2] + e * up[2]); }
      if (!i) continue;
      out.c[i] = poreCol(kind, at[i][kind === 'wall' ? 4 : 3]); out.tip[i] = (name || 'Permeation path') + ': radius ' + at[i][3].toFixed(1) + ' Å' + (at[i].length > 4 ? ', ' + (at[i][4] > 0.6 ? 'greasy wall' : at[i][4] < -0.3 ? 'wall suits water' : 'mixed wall') : '');
      for (k = 0; k < N; k++) { var p = (i - 1) * N + k, q = (i - 1) * N + (k + 1) % N; out.t.push(p, q, q + N, p, q + N, p + N); out.g.push(i, i); }
    }
    [0, at.length - 1].forEach(function (m) {            /* its two ends */
      var o = out.v.length / 3; out.v.push(X[m], Y[m], Z[m]);
      for (k = 0; k < N; k++) { var p = m * N + k, q = m * N + (k + 1) % N; if (m) out.t.push(o, p, q); else out.t.push(o, q, p); out.g.push(m || 1); }
    });
    return out;
  }
  function poreKind() { return MOL.pore === 2 && MOL.poreData.way[0].length > 4 ? 'wall' : 'radius'; }
  function poreScene() {
    if ((MOL.src && MOL.src.rcsb) || MOL.site) return [];
    if (MOL.plug && MOL.plugData) return plugWays(MOL.plugData).reduce(function (a, w) { return a.concat(poreShape({ way: w }, isFlip(MOL.pdb), 'wall', 'Space')); }, []);
    if (!MOL.poreData || !MOL.pore) return [];
    return poreTurns(MOL.poreData).reduce(function (a, P) { return a.concat(poreShape(P, isFlip(MOL.pdb), poreKind())); }, []);
  }
  /* MemPlug's spaces as tubes, each [x, y, z, radius, lining] */
  function plugWays(d) { var w = []; (d.lumens || []).forEach(function (part) { part.forEach(function (x) { if (lumKind(x, d)) w = w.concat(x.ways || []); }); }); return w.filter(function (q) { return q.length > 3; }); }
  function pathWord() { return MOL.plug && MOL.plugData ? plugWays(MOL.plugData).length > 1 ? 'its plugs and pores stand' : 'its ' + (plugTop(MOL.plugData) ? 'plug' : lumsOf(MOL.plugData, 'unsure').length ? 'middle' : 'pore') + ' stands' : 'its permeation path stands'; }
  function plugTop(d) { return (d.lumens || []).some(function (part) { return part.some(function (x) { return lumKind(x, d) === 'plug'; }); }); }
  function pathKey() { return poreKey(MOL.plug && MOL.plugData ? 'wall' : poreKind(), MOL.plug && MOL.plugData); }
  /* a pore in each subunit: the one that was measured, and where it comes to for the others */
  function poreTurns(P) {
    var t = P.turn, out = [P]; if (!t) return out;
    for (var k = 1; k < t[0]; k++) (function (a) {
      var c = Math.cos(a), s = Math.sin(a);
      out.push(Object.assign({}, P, { way: P.way.map(function (w) { var x = w[0] - t[1], y = w[1] - t[2]; return [t[1] + c * x - s * y, t[2] + s * x + c * y].concat(w.slice(2)); }) }));
    })(2 * Math.PI * k / t[0]);
    return out;
  }
  function poreShape(P, fl, kind, name) {
    if (!P || !P.way) return [];
    var parts = [[]];            /* one for each membrane */
    P.way.forEach(function (q, i) { if (i && Math.abs(q[2] - P.way[i - 1][2]) > 6) parts.push([]); parts[parts.length - 1].push(fl ? [-q[0], q[1], -q[2]].concat(q.slice(3)) : q); });
    var tubes = parts.map(function (w) { return poreTube(w, kind, name); }).filter(function (t) { return t.t.length; });
    return tubes.length ? [{ kind: 'primitives', params: { color: '#fd8d3c', opacity: name && (MOL.plugData.inside || []).length ? 0.45 : 1 }, children: tubes.map(function (t) {
      return { kind: 'primitive', params: { kind: 'mesh', vertices: t.v, indices: t.t, triangle_groups: t.g, group_colors: t.c, group_tooltips: t.tip } }; }) }] : [];
  }
  function conPal(g) { return PROPS['prop:' + g] ? PROPS['prop:' + g].cols : CON_PAL[g]; }
  function molTree(side) {
    var s = MOL.src, g = MOL_COLOR[MOL.color][1], cu = g && g !== 'subunit' && MOL.con[g], kids = [];
    var rep = { kind: 'representation', params: MOL.style ? { type: 'surface', surface_type: 'gaussian' } : { type: 'cartoon' }, children: [] };
    if (cu) rep.children.push({ kind: 'color', params: { color: '#eef1f6' } }, { kind: 'color_from_uri', params: { uri: cu, format: 'json', schema: 'auth_residue', field_name: 'value', palette: { kind: 'continuous', colors: conPal(g) } } });
    else if (!g && poreScene().length) rep.children.push({ kind: 'color', params: { color: '#aeb7c6' } });
    else if (g !== 'subunit' && s.ss && (s.ss.h.length || s.ss.s.length)) {
      rep.children.push({ kind: 'color', params: { color: '#dfe4ec' } });
      if (s.ss.h.length) rep.children.push({ kind: 'color', params: { selector: s.ss.h, color: '#2f6fd0' } });
      if (s.ss.s.length) rep.children.push({ kind: 'color', params: { selector: s.ss.s, color: '#17946b' } });
    } else if (g === 'subunit' && MOL.con.subunit) {
      rep.children.push({ kind: 'color', params: { color: CHAIN_COLS[0] } });
      MOL.con.subunit.forEach(function (u, i) { rep.children.push({ kind: 'color', params: { selector: { beg_auth_seq_id: u.beg, end_auth_seq_id: u.end }, color: CHAIN_COLS[i % CHAIN_COLS.length] } }); });
    } else {
      var ch = s.chains && s.chains.length ? s.chains : null;
      rep.children.push({ kind: 'color', params: { color: CHAIN_COLS[0] } });
      if (ch && ch.length > 1) ch.forEach(function (id, i) { rep.children.push({ kind: 'color', params: { selector: { auth_asym_id: id }, color: CHAIN_COLS[i % CHAIN_COLS.length] } }); });
    }
    if (poreScene().length) rep.children.push({ kind: 'opacity', params: { opacity: 0.32 } });   /* so the path shows inside */
    if (MOL.sel && MOL.sel.chain) rep.children.push({ kind: 'color', params: { selector: MOL.sel.runs || { auth_asym_id: MOL.sel.chain, beg_auth_seq_id: MOL.sel.a, end_auth_seq_id: MOL.sel.b }, color: '#f08c00' } });
    var prot = { kind: 'component', params: { selector: 'protein' }, children: [rep] };
    if (isFlip(MOL.pdb)) kids.push({ kind: 'transform', params: { rotation: [-1, 0, 0, 0, 1, 0, 0, 0, -1] } });
    if (!s.rcsb) prot.children.push({ kind: 'focus', params: { direction: [0, 1, 0], up: [0, 0, 1], radius_factor: 1.15 } });
    kids.push(prot);
    if (s.rcsb) kids.push({ kind: 'component', params: { selector: 'ligand' }, children: [{ kind: 'representation', params: { type: 'ball_and_stick' }, children: [{ kind: 'color', params: { color: '#8a94a8' } }] }] });
    else if (s.sys && s.sys.membrane) {
      /* MemPrO planes or MemPrOD surfaces: DUM beads */
      var drep = { kind: 'representation', params: { type: 'spacefill', size_factor: s.sys.membrane === 'planes' ? 0.6 : 0.8 }, children: [{ kind: 'color', params: { color: '#e0a526' } }] };
      if (s.sys.colour) drep.children.push({ kind: 'color_from_uri', params: { uri: s.sys.colour, format: 'json', schema: 'auth_residue', field_name: 'value', palette: { kind: 'continuous', colors: ['#2166ac', '#f2f2f2', '#b2182b'] } } });
      if (!MOL.mem) kids.push({ kind: 'component', params: { selector: { label_comp_id: 'DUM' } }, children: [drep] });   /* Shown, Hidden */
    }
    else if (MOL.mem === 2 && classesOf(s)) {
      var cl = classesOf(s);
      LIP_CLASS.forEach(function (c, i) {
        if (!cl.sel[i].length) return;
        kids.push({ kind: 'component', params: { selector: cl.sel[i] }, children: [{ kind: 'representation', params: { type: 'line' },
          children: [{ kind: 'color', params: { color: c[1] } }] }] });
      });
    }
    else if (MOL.mem < 3) {
      var L = (s.sys && s.sys.lipids && s.sys.lipids.length ? s.sys.lipids : molMount.lipids) || ['DPPC'];
      /* one component per lipid type in its own colour: lines for whole lipids (Lipids), spheres for phosphorus */
      L.forEach(function (n) {
        var names = lipidNames(n, L), col = lipidColour(n, L);
        if (MOL.mem === 1) kids.push({ kind: 'component', params: { selector: names.map(function (x) { return { label_comp_id: x }; }) }, children: [{ kind: 'representation', params: { type: 'line' }, children: [{ kind: 'color', params: { color: L.length > 1 ? col : '#a7afbf' } }] }] });
        kids.push({ kind: 'component', params: { selector: names.map(function (x) { return { label_comp_id: x, type_symbol: 'P' }; }) }, children: [{ kind: 'representation', params: { type: 'spacefill', size_factor: 0.85 }, children: [{ kind: 'color', params: { color: col } }] }] });
      });
    }
    if (MOL.plug && MOL.plugData && !s.rcsb && !MOL.site && (MOL.plugData.inside || []).length)
      kids.push({ kind: 'component', params: { selector: MOL.plugData.inside.reduce(function (a, q) { return a.concat([q[0]].concat(q[0].length > 3 ? q[0].slice(0, 3) : []).map(function (n) { return { label_comp_id: n, auth_seq_id: q[1] }; })); }, []) }, children: [{ kind: 'representation', params: { type: 'ball_and_stick' }, children: [{ kind: 'color', params: { color: '#8c2d3a' } }] }] });
    var top = [{ kind: 'canvas', params: { background_color: '#ffffff' } },
      { kind: 'download', params: { url: s.url }, children: [{ kind: 'parse', params: { format: s.format }, children: [{ kind: 'structure', params: { type: 'model' }, children: kids }] }] }];
    top = top.concat(poreScene());
    var cmp = sceneCompartments(s, MOL.pdb);
    if (cmp && !MOL.site) {
      /* centred over the protein, just beyond it or the head groups, whichever is further out; turned over with
         the entry as the structure is */
      var gm = cmp.geom, fl = isFlip(MOL.pdb), at = function (x, y, z) { return fl ? [-x, y, -z] : [x, y, z]; }, labels = [];
      var ls = Math.max(4, Math.min(12, (gm.top - gm.bottom) / (cmp.middle ? 18 : 14)));   /* readable on a large complex as on a small barrel */
      var zt = cmp.middle ? Math.max(gm.top, gm.ends[1]) : gm.top, zb = cmp.middle ? Math.min(gm.bottom, gm.ends[0]) : gm.bottom;
      if (cmp.upper) labels.push({ kind: 'primitive', params: { kind: 'label', text: cmp.upper, position: at(gm.cx, gm.cy, zt + ls * 1.5), label_size: ls } });
      if (cmp.lower) labels.push({ kind: 'primitive', params: { kind: 'label', text: cmp.lower, position: at(gm.cx, gm.cy, zb - ls * 1.5), label_size: ls } });
      if (labels.length) top.push({ kind: 'primitives', params: { label_color: '#3d4554', label_opacity: 0.95 }, children: labels });
      if (cmp.middle) {
        /* between two membranes: beside a protein much taller than it is wide (the efflux pumps), else in front of it on white */
        var tall = gm.top - gm.bottom > 5 * (gm.right - gm.cx), hw = cmp.middle.length * ls * 0.3, z = gm.between;
        top.push({ kind: 'primitives', params: tall ? { label_color: '#3d4554', label_opacity: 0.95 } : { label_color: '#3d4554', label_background_color: '#ffffff' }, children: [{ kind: 'primitive',
          params: { kind: 'label', text: cmp.middle, position: tall ? at(gm.cx + (fl ? -1 : 1) * (gm.right - gm.cx + ls + hw), gm.cy, z) : at(gm.cx, gm.front, z), label_size: ls } }] });
      }
    }
    if(MOL.site && MOL.sites){
      kids.splice(kids.indexOf(prot)+1);
      rep.params={type:'cartoon'};
      rep.children=[{kind:'color',params:{color:'#94acc0'}},{kind:'opacity',params:{opacity:.23}}];
      var ds = MOL.density;
      if (!ds.protein) prot.children = [];
      var site = MOL.sites[ds.index], aligned = site.aligned !== false;
      if (!aligned) {
        top[1].params.url = site.url;
        top[1].children[0].params.format = 'bcif';
        kids.splice(0,kids.length,prot);
      }
      densityScene(top, site, aligned && isFlip(MOL.pdb), ds.level, ds.diff && !site.em, true, side==='simulation' || (!side && !ds.ligand), aligned && ds.wide, aligned && ds.membrane, side==='experiment' ? 'none' : ds.hit);
    } else if (MOL.exp && MOL.expData && MOL.expData.transform && !s.rcsb) {
      top.push(expTree());
      if (MOL.overviewOn && MOL.overview) {
        MOL.overview.layers.forEach(function (layer) {
          densityScene(top,layer,isFlip(MOL.pdb),MOL.overview.level,false,false,true,false,false,'none');
        });
      }
    }
    return { metadata: { version: '1' }, root: { kind: 'root', children: top } };
  }
  /* Mol*'s hover label opens with the molecule's full chemical name (its entity description), which for a lipid such as
     KDL fills the viewer. When that first line is long, show only the rest, which names the residue by its CCD code
     (e.g. "KDL 501") with its chain. */
  function molShortLabels(vw) {
    try {
      var b = vw.plugin.behaviors.labels.highlight;
      b.subscribe(function (v) {
        if (!v || !v.labels) return;
        var changed = false, out = v.labels.map(function (s) {
          var i = typeof s === 'string' ? s.search(/<\/?br\s*\/?>/i) : -1;
          if (i > 48) { changed = true; return s.slice(s.indexOf('>', i) + 1); }
          return s;
        });
        if (changed) b.next({ labels: out });
      });
    } catch (e) { /* labels stay as Mol* makes them */ }
  }
  function molXr(ms) { try { return [[ms.lib.plugin.PluginConfig.Viewport.ShowXR, 'auto']]; } catch (e) { return []; } }
  function molStatus(t) { var e = MOL.el && MOL.el.querySelector('.mol-status'); if (e) { e.textContent = t || ''; e.hidden = !t; } }
  /* a mixed bilayer's lipid types, each in its colour, with the compartment its leaflet faces where that is known */
  /* the three lipid classes, with their counts */
  function classKey(cl) {
    return '<span class="hlegend lipid-key" aria-label="Lipid classes">' + LIP_CLASS.map(function (c, i) {
      return '<span class="key"><i style="--sc:' + c[1] + '"></i>' + esc(c[0]) + ' (' + cl.n[i] + ')</span>';
    }).join('') + '</span>';
  }
  var CLASS_NOTE = 'Lipids by contact: bulk bilayer; annular, within 4 Å of the protein and beside a lipid that is ' +
    'free of it; non-annular, within 4 Å but reaching the bilayer only through other protein-bound lipids, as a lipid ' +
    'in a protein site does. Worked out in your browser from this system alone.';
  function lipidKey(sd) {
    var cmp = compartments(sd), b = sd.built || {};
    var adj = { Extracellular: 'extracellular', Periplasm: 'periplasmic' };
    function side(n) {
      var c = b[n]; if (!cmp || !c) return '';
      if (c.upper && !c.lower) return ', ' + (adj[cmp.upper] || cmp.upper.toLowerCase()) + ' leaflet';
      if (c.lower && !c.upper) return ', ' + (adj[cmp.lower] || cmp.lower.toLowerCase()) + ' leaflet';
      return '';
    }
    return '<span class="hlegend lipid-key" aria-label="Lipid colours">' + (sd.preset ? '<b>' + esc(PRESET_NAME[sd.preset] || sd.preset) + '</b>' : '') + sd.lipids.map(function (n) {
      var u = String(n).toUpperCase();
      return '<span class="key"><i style="--sc:' + lipidColour(u, sd.lipids) + '"></i>' + esc(u) + (LIPID_NAME[u] ? ' (' + esc(LIPID_NAME[u]) + ')' : '') + esc(side(u)) + '</span>';
    }).join('') + '</span>';
  }
  function molNote() {
    var n = document.getElementById('mol-note'); if (!n) return;
    if (MOL.site) {
      var d = MOL.sites[MOL.density.index];
      var notes = [d.aligned===false?'Deposited coordinates only. No membrane alignment available.':'DPPC counts show ligand heavy atoms within 2 Å of each lipid in the ' + (MOL.src.sys ? 'CCD2MD starting' : 'final') + ' snapshot.'];
      if (!d.loading && !d.mapError && MOL.density.level !== 'off' && !d.meshes[MOL.density.level]?.indices.length) notes.push('No main contour at this level.');
      else if (!d.loading && !d.mapError && MOL.density.level !== 'off') notes.push('Blue shows local '+(d.em ? d.mapName : 'PDBe X-ray')+' density.'+(d.meshes['-3']?' Green and red show positive and negative differences.':''));
      if (d.aligned && MOL.expData && MOL.expData.transform.rmsd > 2) notes.push('Check alignment (RMSD '+MOL.expData.transform.rmsd.toFixed(1)+' Å).');
      if (!d.mapError && !d.loading) notes.push('Clipped within ' + MOL.density.radius + ' Å of ' + (MOL.density.clip === 'lipid' ? 'selected DPPC.' : d.label + '.'));
      if (MOL.density.compare) notes.push('Linked views use the same density. Drag or zoom in either pane.');
      if (MOL.compareError) notes.push('The second viewer could not open. Showing the overlay.');
      n.textContent=notes.join(' ');return;
    }
    var g = MOL_COLOR[MOL.color][1], t = [];
    var cn = MOL.src && sceneCompartments(MOL.src, MOL.pdb), cnote = '';
    if (cn && cn.from === 'uniprot') {
      var fl = isFlip(MOL.pdb), up = fl ? cn.lower : cn.upper, down = fl ? cn.upper : cn.lower;
      cnote = (cn.name ? cn.name + ': ' : 'Labels: ') + [up && up + ' above', down && down + ' below'].filter(Boolean).join(', ') + ', from the UniProt topology of its chains.';
    }
    if (cn && cn.middle) cnote = 'Labels: ' + (cn.upper === cn.lower ? cn.upper.toLowerCase() + ' at either end' : (isFlip(MOL.pdb) ? cn.lower : cn.upper).toLowerCase() + ' above, ' + (isFlip(MOL.pdb) ? cn.upper : cn.lower).toLowerCase() + ' below') + ', ' + cn.middle.toLowerCase() + ' between the two membranes.';
    if (MOL.src && MOL.src.sys) {
      var sd = MOL.src.sys;
      t.push((sd.note || SYS_NOTE[sd.key]) + (sd.key === 'memprod' && sd.range ? ' (±' + sd.range + ' Å).' : '') + (sd.two ? ' Built in two membranes, from the deposited assembly.' : PEND[MOL.pdb] ? ' Superposed on the protein as built.' : ' Superposed on the MemProtMD snapshot.'));
      if (sd.status !== 'validated') t.push('Preview: not yet validated.');
      if (g === 'subunit') t.push(subunitNote(MOL.src));
      else if (!g && hasSS(MOL.src.ss)) t.push(poreScene().length ? 'The protein is grey so that ' + pathWord() + ' out.' : 'Helices in blue, strands in green.');
      else if (g && MOL.con[g] === null) t.push('This colouring is not available for this entry.');
      else if (PROPS['prop:' + g]) t.push('Protein coloured by ' + PROPS['prop:' + g].text + '.');
      else if (g && (PEND[MOL.pdb] || inTwo(MOL))) t.push('Protein coloured by how close each residue is to ' + ({ solvent: 'water', head: 'lipid head groups', tail: 'lipid tails', upper: 'the upper leaflet', lower: 'the lower leaflet' }[g] || 'lipid') + ' in the CCD2MD starting snapshot, pale to strong. It is one frame, not an average over a simulation.');
      else if (g) t.push('Protein coloured by the MemProtMD simulation\'s average occupancy within 6 Å, pale to strong.');
      if (MOL.mem === 2 && classesOf(MOL.src)) t.push(CLASS_NOTE);
      if (cnote) t.push(cnote);
      n.textContent = t.join(' ');
      if (poreScene().length) n.insertAdjacentHTML('beforeend', pathKey());
      if (g === 'subunit') n.insertAdjacentHTML('beforeend', subunitKey(MOL.src));
      if (MOL.mem === 2 && classesOf(MOL.src)) n.insertAdjacentHTML('beforeend', classKey(classesOf(MOL.src)));
      else if (sd.lipids && sd.lipids.length > 1 && MOL.mem < 2) n.insertAdjacentHTML('beforeend', lipidKey(sd));
      return;
    }
    if (MOL.src && MOL.src.rcsb) t.push('The simulation snapshot could not be loaded, so this is the deposited PDB structure without the bilayer.');
    if (g === 'subunit') t.push(subunitNote(MOL.src));
    else if (g && MOL.src && MOL.con[g] === null) t.push('Contact data for this entry could not be loaded.');
    else if (PROPS['prop:' + g]) t.push('Coloured by ' + PROPS['prop:' + g].text + '.');
    else if (g) t.push('Coloured by average occupancy within 6 Å over the final 800 ns, pale to strong.');
    else if (MOL.src && !MOL.src.rcsb) t.push(poreScene().length ? 'Final atomistic snapshot: the protein in grey, so that ' + pathWord() + ' out, and lipid phosphorus atoms in gold.' : 'Final atomistic snapshot: helices in blue, strands in green, and lipid phosphorus atoms in gold.');
    var d = MOL.exp && MOL.expData;
    if (MOL.exp && MOL.expData === false) t.push('The experimental structure could not be loaded.');
    else if (d && d.transform) {
      t.push('Deposited structure (' + (d.assembly_id ? 'biological assembly ' + d.assembly_id : 'asymmetric unit') + ') superposed on the snapshot: RMSD ' + d.transform.rmsd.toFixed(1) + ' Å over ' + d.transform.pairs + ' Cα atoms.');
      if (d.flags && d.flags.length) t.push('Check: ' + d.flags.join('; ') + '.');
    }
    if (cnote && !(MOL.src && MOL.src.rcsb)) t.push(cnote);
    n.textContent = t.join(' ');
    if (poreScene().length) n.insertAdjacentHTML('beforeend', pathKey());
    if (g === 'subunit') n.insertAdjacentHTML('beforeend', subunitKey(MOL.src));
  }
  /* colour by subunit: each protein chain in its own colour, in the order the file lists them */
  function subunitList(src) { return MOL.con.subunit ? MOL.con.subunit.map(function (u) { return u.id; }) : (src && src.chains) || []; }
  function subunitNote(src) {
    var n = subunitList(src).length;
    return n > 1 ? 'Protein coloured by subunit: ' + n + ' chains' + (n > CHAIN_COLS.length ? ', colours repeating after ' + CHAIN_COLS.length : '') + '.'
      : MOL.noTable && !MOL.oneChain ? 'Protein coloured by subunit: no separate chains could be told apart in this entry’s files.' : 'Protein coloured by subunit: this structure has one chain.';
  }
  function subunitKey(src) {
    var ch = subunitList(src);
    if (ch.length < 2) return '';
    return '<span class="hlegend lipid-key" aria-label="Subunit colours">' + ch.map(function (c, i) {
      return '<span class="key"><i style="--sc:' + CHAIN_COLS[i % CHAIN_COLS.length] + '"></i>Chain ' + esc(c) + '</span>'; }).join('') + '</span>';
  }
  function molPaint(base, done) {
    var m = MOL;
    if (done) m.done = done;
    if (m.busy) { m.again = true; return; }
    m.busy = true; m.again = false;
    var g = MOL_COLOR[m.color][1];
    (g ? molContacts(base, g) : Promise.resolve()).then(function () {
      if (m !== MOL) return;
      const keepCamera=!m.first&&!m.resetSite; m.resetSite=false;
      return paintSiteScene(m,keepCamera);
    }).then(function () { if (m === MOL) return molHideGaps(m.viewer); })
      .then(function () { if (m !== MOL) return; m.first = false; molCam(); molStatus(''); })
      .catch(function () { if (m === MOL) molStatus('The structure could not be displayed.'); })
      .then(function () { if (m !== MOL) return; m.busy = false; molNote(); if (m.again) molPaint(base); else if (m.done) { var d = m.done; m.done = null; d(); } });
  }
  /* one toggle per class present in the entry, coloured as drawn */
  function expChips() {
    var d = MOL.exp && MOL.expData; if (!d || !d.components) return '';
    var n = {}; d.components.forEach(function (c) { n[c['class']] = (n[c['class']] || 0) + 1; });
    var b = EXP_ORDER.filter(function (k) { return n[k]; }).map(function (k) {
      return '<button type="button" data-expc="' + k + '" aria-pressed="' + !(MOL.expHide || {})[k] + '"><span class="expdot" style="background:' + expColour(k) + '"></span>' + esc(expLabel(k)) + (EXP_POLY[k] ? '' : ' (' + n[k] + ')') + '</button>';
    });
    return b.length ? '<div class="molrow"><span class="eyebrow">Show</span><div class="seg expseg" role="group" aria-label="Experimental components">' + b.join('') + '</div></div>' : '';
  }
  function molControls(base) {
    var c = document.getElementById('mol-ctrl'); if (!c) return;
    function seg3(k, labels, aria) { return '<div class="seg" role="group" aria-label="' + aria + '">' + labels.map(function (l, i) { return '<button type="button" data-mol="' + k + '" data-i="' + i + '" aria-pressed="' + (MOL[k] === i) + '">' + l + '</button>'; }).join('') + '</div>'; }
    var rc = MOL.src && MOL.src.rcsb, host = document.getElementById('mol-host');
    if (host && host.hasAttribute('data-compact')) {
      c.innerHTML = '<div class="molbar"><p class="small muted" id="mol-note"></p><div class="btns"><button type="button" class="btn ghost" id="mol-close">Back to image</button><a class="btn ghost" href="' + refHref('PDB', MOL.pdb) + '">Open entry</a></div></div>';
      molNote();
      document.getElementById('mol-close').addEventListener('click', function () { molClose(MOL.pdb, base); });
      return;
    }
    if (rc) MOL.color = 0;
    /* until its own tables are made, a system in two membranes of an entry simulated in one has neither contacts nor overlay */
    var noCon = inTwo(MOL) && !MOL.twoOK, expOK = inTwo(MOL) ? MOL.twoOK : MOL.expOK;
    var lumHere = !MOL.lumTwo || inTwo(MOL);      /* measured in the two-membrane system: not in the simulation's frame */
    if (!lumHere) MOL.plug = MOL.pore = 0;
    if (noCon) { MOL.exp = 0; if (MOL.color >= 2 && MOL.color <= 7) MOL.color = 0; }
    var sy = MOL.systems && MOL.systems.length && !rc, alt = !!MOL.sys, sb = sysButtons(MOL);
    MOL.sysBtn = sysButtonOf(MOL, MOL.sys);
    var vars = (sb[MOL.sysBtn] || {}).variants;
    if (vars) MOL.ccdv = vars.indexOf(MOL.sys);
    c.innerHTML = '<div class="molbar">' + (sy ? '<div class="molrow"><span class="eyebrow">System</span>' + seg3('sysBtn', sb.map(function (b) { return b.label; }), 'System') + '</div>' +
      (vars ? '<div class="molrow"><span class="eyebrow">CCD2MD</span>' + seg3('ccdv', vars.map(function (s) { return MOL.systems[s - 1].label; }), 'CCD2MD membrane') + '</div>' : '') : '') +
      (rc ? '' : '<div class="molrow"><span class="eyebrow">Colour by</span>' + seg3('color', MOL_COLOR.map(function (x) { return x[0]; }), 'Colour by').replace(noCon ? /<button[^>]*data-i="[2-7]"[^>]*>[^<]*<\/button>/g : MOL.noTable ? /<button[^>]*data-i="[67]"[^>]*>[^<]*<\/button>/g : /$^/, '') +   /* the leaflets need the per-residue table */
        '</div>') +
      '<div class="molrow"><span class="eyebrow">Protein</span>' + seg3('style', MOL_STYLE, 'Protein style') + '</div>' +
      (rc ? '' : '<div class="molrow"><span class="eyebrow">' + (alt && MOL.src && MOL.src.sys && MOL.src.sys.membrane ? 'Membrane' : 'Bilayer') + '</span>' + seg3('mem', alt && MOL.src && MOL.src.sys && MOL.src.sys.membrane ? ['Shown', 'Hidden'] : MOL_MEM, 'Bilayer') + '</div>') +
      (MOL.plugData && !rc && lumHere ? '<div class="molrow"><span class="eyebrow">Plugs and pores</span>' + seg3('plug', ['Hidden', 'Shown'], 'Plugs and pores') + '</div>' : '') +
      (MOL.poreData && MOL.poreData.way && !rc && lumHere ? '<div class="molrow"><span class="eyebrow">Permeation path</span>' + seg3('pore', MOL.poreData.way[0].length > 4 ? ['Hidden', 'By radius', 'By its wall'] : ['Hidden', 'By radius'], 'Permeation path') + '</div>' : '') +
      '<div class="molrow"><span class="eyebrow">Camera</span>' + seg3('cam', ['Orthographic', 'Perspective'], 'Camera') + '</div>' +
      (expOK && !rc ? '<div class="molrow"><span class="eyebrow">Experimental</span>' + seg3('exp', ['Off', 'On'], 'Experimental structure') + '</div>' + expChips() : '') +
      '<p class="small muted" id="mol-note"></p><div class="btns"><button type="button" class="btn ghost" id="mol-close">Back to image</button></div></div>';
    molNote();
    densityControls(c,base);
    Array.prototype.forEach.call(c.querySelectorAll('[data-mol]'), function (b) {
      b.addEventListener('click', function () {
        var k = b.getAttribute('data-mol'), i = +b.getAttribute('data-i'); if (MOL[k] === i) return;
        MOL[k] = i;
        var other = i && (k === 'pore' ? 'plug' : k === 'plug' && 'pore');       /* one or the other: they fill the same space */
        if (other && MOL[other]) { MOL[other] = 0; Array.prototype.forEach.call(c.querySelectorAll('[data-mol="' + other + '"]'), function (x) { x.setAttribute('aria-pressed', String(x.getAttribute('data-i') === '0')); }); }
        Array.prototype.forEach.call(c.querySelectorAll('[data-mol="' + k + '"]'), function (x) { x.setAttribute('aria-pressed', String(+x.getAttribute('data-i') === i)); });
        if (k === 'cam') { sessSet('mol-cam', i); molCam(); }
        else if (k === 'sysBtn' || k === 'ccdv') {
          var ms = MOL, bt = sysButtons(ms)[k === 'sysBtn' ? i : ms.sysBtn];
          /* CCD2MD: keep the membrane chosen before (DPPC first) */
          if (k === 'ccdv') i = bt.variants[i];
          else if (bt.variants) i = bt.variants.indexOf(ms.ccdSys) >= 0 ? ms.ccdSys : bt.variants[0];
          else i = bt.sys;
          if (ms.sys === i) return;
          ms.sys = i;
          if (i && ms.systems[i - 1].key.indexOf('ccd2md/') === 0) ms.ccdSys = i;
          molStatus('Loading ' + (i ? (ms.systems[i - 1].key.indexOf('ccd2md/') === 0 ? 'CCD2MD ' : '') + ms.systems[i - 1].label : 'the MemProtMD snapshot') + '…');
          sysSource(ms).then(function (src) {
            if (ms !== MOL || ms.sys !== i) { if (src.blob && src !== ms.srcMain) URL.revokeObjectURL(src.url); return; }
            if (ms.src && ms.src.blob && ms.src !== ms.srcMain) URL.revokeObjectURL(ms.src.url);
            var was = inTwo(ms); ms.src = src; ms.mem = 0; if (inTwo(ms) !== was) { molForget(ms); ms.exp = 0; } ms.sites = null;      /* each system has its own lipids near them */   /* same frame as the snapshot: keep the camera */
            molControls(base); molPaint(base);
          }).catch(function () { if (ms === MOL) molStatus('This system could not be loaded.'); });
        }
        else if (k === 'exp') {
          var m = MOL;
          if (!i) {
            if (m.overviewAbort) m.overviewAbort.abort();
            m.overviewAbort = null; m.overviewOn = false; m.overviewError = '';
          }
          (i ? expLoad(m.pdb) : Promise.resolve()).catch(function () { if (m === MOL) m.expData = false; })
            .then(function () { if (m !== MOL) return; molControls(base); if (m.viewer) molPaint(base); });
        } else if (MOL.viewer) molPaint(base);
      });
    });
    Array.prototype.forEach.call(c.querySelectorAll('[data-expc]'), function (b) {
      b.addEventListener('click', function () {
        var k = b.getAttribute('data-expc'), h = MOL.expHide || (MOL.expHide = {});
        if (h[k]) delete h[k]; else h[k] = 1;
        b.setAttribute('aria-pressed', String(!h[k]));
        if (MOL.viewer) molPaint(base);
      });
    });
    document.getElementById('mol-close').addEventListener('click', function () { molClose(MOL.pdb, base); });
  }
  /* Mounts the viewer into #mol-host; called after every render of the entry page. */
  function molMount(pdb, base, lipids, chains) {
    var host = document.getElementById('mol-host'); if (!host) return;
    if (lipids && lipids.length) molMount.lipids = lipids;
    if (chains && chains.length) molMount.chains = chains;
    if (!host.classList.contains('is-3d')) molMount.html = host.innerHTML;
    if (!(MOL.open && MOL.pdb === pdb)) {
      var b = document.getElementById('mol-open');
      if (b) b.addEventListener('click', function () { molOpen(pdb, base); });
      return;
    }
    host.classList.add('is-3d'); host.innerHTML = ''; host.appendChild(MOL.el);
    if (MOL.pair) {
      var pair = MOL.pair;
      pair.host = host; pair.col = host.closest('.herocol');
      pair.col.style.gridColumn = '1 / -1';
      host.style.aspectRatio = '2 / 1'; host.style.maxHeight = '65vh';
      if (pair.viewer) pair.viewer.handleResize();
    }
    molControls(base);
    if (MOL.viewer) MOL.viewer.handleResize();
  }

  /* ---------- the coarse-grained simulation itself, streamed from MDDB's Oxford node ---------- */
  /* As many frames of the whole run as a browser holds comfortably, from scattered lipids to the assembled bilayer:
     MDDB strides the coordinates on request (about 4 bytes a bead a frame, so frames x beads is capped at DYN_BUDGET,
     about 35 MB of XTC and 100 MB in memory; ~800 frames for a 10,000-bead system), then Mol* plays every frame. */
  var DYN = null, SIM_NS = 1000, DYN_BUDGET = 8e6, DYN_FPS = 30;
  function dynDispose() { if (!DYN) return; DYN.dead = true; if (DYN.viewer) { try { DYN.viewer.dispose(); } catch (e) {} } if (DYN.blob) URL.revokeObjectURL(DYN.blob); if (DYN.model) URL.revokeObjectURL(DYN.model); DYN = null; }
  function dynOffer(pdb, proj) {
    var box = document.getElementById('dyn'); if (!box) return;
    box.hidden = false;
    var md = proj.metadata || {}, n = +md.mdFrames || 4001, atoms = +md.mdAtoms || 10000;
    var step = Math.max(1, Math.ceil((n - 1) / Math.max(25, Math.floor(DYN_BUDGET / atoms) - 1))), frames = Math.floor((n - 1) / step) + 1;
    var gap = +(SIM_NS * step / (n - 1)).toPrecision(2), well = box.querySelector('.dyn-well'), stat = box.querySelector('.dyn-status');
    stat.innerHTML = num(frames) + ' frames, ' + gap + ' ns apart, from the coarse-grained simulation at MDDB (' + extA(MDDB_OX + '#/id/' + encodeURIComponent(proj.accession) + '/overview', esc(proj.accession)) + '): the protein in its bilayer, lipids moving around it. MDDB prepares the frames on request (about ' + Math.round(frames * atoms * 4.4 / 1e6) + ' MB), so loading can take a minute.';
    if (DYN && DYN.pdb === pdb && DYN.el) { well.classList.add('is-3d'); well.innerHTML = ''; well.appendChild(DYN.el); dynWire(box); if (DYN.viewer) DYN.viewer.handleResize(); return; }
    var b = document.getElementById('dyn-open');
    if (b) b.addEventListener('click', function () { dynOpen(box, pdb, proj.accession, n, step); });
  }
  function dynFetch(url, prog) {
    return fetch(url).then(function (r) {
      if (!r.ok) throw new Error('status ' + r.status);
      if (!r.body || !r.body.getReader) return r.blob();
      var rd = r.body.getReader(), parts = [], got = 0;
      function pump() { return rd.read().then(function (c) { if (c.done) return new Blob(parts); parts.push(c.value); got += c.value.length; prog(got); return pump(); }); }
      return pump();
    });
  }
  function dynAnim(on) {
    var pl = DYN && DYN.viewer && DYN.viewer.plugin; if (!pl) return;
    var am = pl.managers.animation, a = am.animations.filter(function (x) { return x.name === 'built-in.animate-model-index'; })[0];
    if (on && a) am.play(a, { mode: { name: 'palindrome', params: {} }, duration: { name: 'sequential', params: { maxFps: DYN_FPS } } });
    else am.stop();
    DYN.playing = !!(on && a);
    var b = document.getElementById('dyn-play'); if (b) b.textContent = DYN.playing ? 'Pause' : 'Play';
  }
  function dynWire(box) {
    var c = box.querySelector('.dyn-ctl'); if (c) c.hidden = false;
    var b = document.getElementById('dyn-play'); if (!b) return;
    b.textContent = DYN.playing ? 'Pause' : 'Play';
    b.addEventListener('click', function () { dynAnim(!DYN.playing); });
  }
  function dynOpen(box, pdb, acc, n, step) {
    dynDispose();
    var v = DYN = { pdb: pdb, dead: false, viewer: null, blob: null, playing: false };
    var well = box.querySelector('.dyn-well'), stat = box.querySelector('.dyn-status'), api = MDDB_OX + 'api/rest/v1/projects/' + encodeURIComponent(acc) + '.1/', keep = stat.innerHTML;
    v.el = document.createElement('div'); v.el.className = 'molview';
    v.el.innerHTML = '<div class="mol-canvas" role="img" aria-label="Coarse-grained simulation of ' + esc(PID(pdb)) + ', played as a movie"></div><div class="mol-status">Asking MDDB for the trajectory…</div>';
    well.classList.add('is-3d'); well.innerHTML = ''; well.appendChild(v.el);
    var ms = v.el.querySelector('.mol-status');
    Promise.all([loadMolstar(), dynFetch(api + 'trajectory?frames=1:' + n + ':' + step + '&format=xtc', function (b) { if (!v.dead) ms.textContent = 'Loading the trajectory from MDDB… ' + (b / 1e6).toFixed(1) + ' MB'; }), fetchText(api + 'structure')]).then(function (r) {
      if (v.dead) return;
      v.blob = URL.createObjectURL(r[1]); v.model = URL.createObjectURL(new Blob([r[2]], { type: 'text/plain' })); v.stray = strayResi(r[2]); ms.textContent = 'Building the movie…';
      return r[0].Viewer.create(v.el.querySelector('.mol-canvas'), {
        layoutIsExpanded: false, layoutShowControls: false, layoutShowRemoteState: false, layoutShowSequence: false, layoutShowLog: false, layoutShowLeftPanel: false,
        viewportShowExpand: true, viewportShowSelectionMode: false, viewportShowAnimation: false, viewportShowTrajectoryControls: true, viewportShowSettings: false,
        viewportShowControls: false, viewportBackgroundColor: '#ffffff', collapseLeftPanel: true
      }).then(function (vw) {
        if (v.dead) { vw.dispose(); return; }
        molShortLabels(vw); v.viewer = vw;
        return vw.loadTrajectory({ model: { kind: 'model-url', url: v.model, format: 'pdb' }, coordinates: { kind: 'coordinates-url', url: v.blob, format: 'xtc', isBinary: true }, preset: 'default' }).then(function () { return dynStyle(vw.plugin, isFlip(pdb), v.stray); });
      });
    }).then(function () {
      if (v.dead || !v.viewer) return;
      ms.hidden = true; stat.innerHTML = keep; dynWire(box); dynAnim(true);
    }).catch(function () { if (!v.dead) ms.textContent = 'The simulation could not be loaded from MDDB just now. Please try again later.'; });
  }
  /* protein beads by chain, lipid phosphates in gold, the rest of each lipid faint; seen side on, membrane level */
  function dynStyle(pl, flip, stray) {
    var s = pl.managers.structure.hierarchy.current.structures[0]; if (!s) return;
    var lip = 'resn DPPC+DPPE+DPPG+POPC+POPE+POPG+DLPC+DMPC+CHOL+CARD', off = stray && stray.length ? ' and not (' + lip + ' and resi ' + stray.join('+') + ')' : '';
    function comp(expr, key) { return pl.builders.structure.tryCreateComponent(s.cell, { type: { name: 'script', params: { language: 'pymol', expression: expr } }, nullIfEmpty: true, label: key }, key); }
    function show(c, p) { return c ? pl.builders.structure.representation.addRepresentation(c, p) : null; }
    return pl.managers.structure.component.clear([s]).then(function () {
      return Promise.all([comp('polymer.protein', 'protein'), comp('name PO4' + off, 'phosphates'), comp(lip + ' and not name PO4' + off, 'lipids')]);
    }).then(function (c) {
      return Promise.all([show(c[0], { type: 'spacefill', color: 'chain-id', typeParams: { sizeFactor: 1 } }),
        show(c[1], { type: 'spacefill', color: 'uniform', colorParams: { value: 0xe0a526 }, typeParams: { sizeFactor: 1 } }),
        show(c[2], { type: 'spacefill', color: 'uniform', colorParams: { value: 0xc9ced8 }, typeParams: { sizeFactor: 0.6 } })]);
    }).then(function () {
      pl.managers.camera.reset();
      var cam = pl.canvas3d.camera, sn = cam.getSnapshot(), t = sn.target, d = Math.hypot(sn.position[0] - t[0], sn.position[1] - t[1], sn.position[2] - t[2]);
      cam.setState({ position: [t[0], t[1] - d, t[2]], up: [0, 0, flip ? -1 : 1] }, 0);
      try { pl.canvas3d.setProps({ camera: { mode: 'orthographic' } }); } catch (e) {}
    });
  }
  function molClose(pdb, base) {
    molReset();
    var host = document.getElementById('mol-host'), c = document.getElementById('mol-ctrl');
    if (c) c.innerHTML = '';
    if (host) { host.classList.remove('is-3d'); host.innerHTML = molMount.html || ''; molMount(pdb, base); var b = document.getElementById('mol-open'); if (b) b.focus(); }
  }
  /* a baseline entry has no MemProtMD snapshot: open on its CCD2MD DPPC system (else the first system it has),
     with the PDB structure kept as the main source for anything that needs one */
  /* a snapshot that breaks off, or shows no bilayer (7ZM7, 9QP4), or a protein that crosses two membranes, simulated in one:
     open on the CCD2MD system instead, if there is one */
  function simSource(m, pdb, base) {
    return molSource(pdb, base).then(function (main) { return main.geom && !CPIC[pdb] ? main : pendingSource(m, pdb, main); });
  }
  function pendingSource(m, pdb, sim) {
    var main = sim || { url: 'https://models.rcsb.org/' + pdbCode(pdb) + '.bcif', format: 'bcif', rcsb: true, chains: null };
    return entrySystems(pdb).then(function (l) {
      if (!l.length) return main;
      var i = 0; l.forEach(function (d, k) { if (d.key === 'ccd2md/dppc') i = k; });
      m.systems = l; m.sys = i + 1; if (l[i].key.indexOf('ccd2md/') === 0) m.ccdSys = i + 1;
      return sysSource(m).then(function (src) { src.main = main; return src; }).catch(function () { m.sys = 0; return main; });
    });
  }
  function molOpen(pdb, base) {
    if (MOL.pdb !== pdb) molReset();
    var m = MOL, chains = molMount.chains; m.pdb = pdb; m.open = true;
    m.el = document.createElement('div'); m.el.className = 'molview';
    m.el.innerHTML = '<div class="mol-canvas" role="img" aria-label="Interactive 3D view of ' + esc(PID(pdb)) + ' in its simulated bilayer"></div><div class="mol-status">Loading the 3D viewer…</div>';
    molMount(pdb, base);
    if (molOpen.pore) { m.pore = 1; molOpen.pore = 0; }
    if (molOpen.plug) { m.plug = 1; molOpen.plug = 0; }
    lumData(pdb).then(function (d) { if (m !== MOL || !plugWays(d).length) return; m.plugData = d; m.lumTwo = d.from === 'ccd2md' && !PEND[pdb] && (d.lumens || []).length > 1; if (m.src) molControls(base); if (m.viewer && m.plug) molPaint(base); });
    chainData(base).then(function (d) { if (m === MOL && noTable(d)) { m.noTable = true; if (m.src) molControls(base); } });
    lumData(pdb).then(function (d) { return d.pore || !PEND[pdb] ? d : chainData(base); }).then(function (d) { if (m !== MOL || !d || !d.pore || !d.pore.way) return; m.poreData = d.pore; m.lumTwo = d.from === 'ccd2md' && !PEND[pdb] && (d.lumens || []).length > 1; if (m.src) molControls(base); if (m.viewer && m.pore) molPaint(base); });
    expIndex().then(function (have) { if (m === MOL) { m.expOK = !!have[pdb]; m.twoOK = !!have[pdb + '.two']; if (m.src && (m.expOK || m.twoOK)) molControls(base); } });
    Promise.all([loadMolstar(), PEND[pdb] ? pendingSource(m, pdb) : simSource(m, pdb, base), loadCompartments()]).then(function (r) {
      if (m !== MOL) { if (r[1].blob) URL.revokeObjectURL(r[1].url); return; }
      if (r[1].main) { m.srcMain = r[1].main; m.src = r[1]; } else m.src = m.srcMain = r[1];
      if (m.src.rcsb && chains && chains.length) m.src.chains = chains;
      if (r[2] && r[2][pdb]) CMP_DATA[pdb] = r[2][pdb];
      entrySystems(pdb).then(function (l) { if (m === MOL && l.length) { m.systems = l; molControls(base); } });
      molStatus(m.src.rcsb ? 'Loading the PDB structure…' : m.src.sys ? 'Loading the ' + (m.src.sys.key.indexOf('ccd2md/') === 0 ? 'CCD2MD ' : '') + m.src.sys.label + ' system…' : 'Loading the simulation snapshot…');
      molControls(base);
      return r[0].Viewer.create(m.el.querySelector('.mol-canvas'), {
        layoutIsExpanded: false, layoutShowControls: false, layoutShowRemoteState: false, layoutShowSequence: false, layoutShowLog: false, layoutShowLeftPanel: false,
        viewportShowExpand: true, viewportShowSelectionMode: false, viewportShowAnimation: false, viewportShowTrajectoryControls: false, viewportShowSettings: false,
        viewportShowControls: false, viewportBackgroundColor: '#ffffff', pdbProvider: 'rcsb', collapseLeftPanel: true, config: molXr(r[0])
      }).then(function (v) { if (m !== MOL) { v.dispose(); return; } molShortLabels(v); m.viewer = v; molCam(); molPaint(base); });
    }).catch(function (err) { if (m === MOL) molStatus('The 3D viewer could not be loaded. ' + (err && err.message ? err.message + '.' : '')); });
  }

  function pageEntry(pdb, chainSel) {
    var e = byId[pdb];
    if (!e) return notFound('PDB ' + PID(pdb));
    var sim = oxId(pdb) + '_default_dppc', base = simBase(pdb), oxBase = STORE + 'simulations/' + sim + '/';
    var st = { rec: null, tried: false, v: [1, 0], contact: 0, rep: 0, violins: null, cv: null };
    function seg(g, labels, sel, aria) { return '<div class="seg" role="group" aria-label="' + esc(aria) + '">' + labels.map(function (l, i) { return '<button type="button" data-g="' + g + '" data-i="' + i + '" aria-pressed="' + (i === sel) + '">' + l + '</button>'; }).join('') + '</div>'; }
    function view(title, opts, sel, stage, mode, controls, note) {
      var fl = isFlip(pdb);
      return '<div class="view"><h3>' + title + '</h3><div class="well stage stage-' + mode + (fl ? ' flipped' : '') + '" data-stage="' + stage + '">' + opts.map(function (o, i) {
        /* turned over, the view from the top is the old view from the bottom */
        var u = imgUrl('sim', pdb + '/' + (fl ? o[1].replace(/^top-/, '#-').replace(/^bottom-/, 'top-').replace(/^#-/, 'bottom-') : o[1])) || PH;
        var cls = mode === 'rotate' ? (i === sel ? 'is-front' : i < sel ? 'is-up' : 'is-down') : (i === sel ? 'is-on' : 'is-off');
        return '<img class="face ' + cls + '" data-i="' + i + '" ' + (i === sel ? 'src' : 'data-src') + '="' + u + '" alt="' + esc(title + ': ' + o[0]) + '"' + (i === sel ? '' : ' aria-hidden="true"') + ' onerror="mpmPh(this)">';
      }).join('') + '</div>' + controls + '<p>' + note + '</p></div>';
    }
    function faces(stage, sel, mode) {
      each('[data-stage="' + stage + '"] .face', function (f) {
        var i = +f.getAttribute('data-i'), on = i === sel;
        if (on && f.getAttribute('data-src')) { f.src = f.getAttribute('data-src'); f.removeAttribute('data-src'); }
        f.classList.remove('is-front', 'is-up', 'is-down', 'is-on', 'is-off');
        f.classList.add(mode === 'rotate' ? (on ? 'is-front' : i < sel ? 'is-up' : 'is-down') : (on ? 'is-on' : 'is-off'));
        if (on) f.removeAttribute('aria-hidden'); else f.setAttribute('aria-hidden', 'true');
      });
    }
    function applyViews() {
      faces('dist', st.v[0], 'rotate'); faces('lip', st.v[1], 'fade'); faces('con', st.contact * 2 + st.rep, 'fade');
      var cur = { v0: st.v[0], v1: st.v[1], contact: st.contact, rep: st.rep };
      each('[data-g]', function (b) { b.setAttribute('aria-pressed', String(cur[b.getAttribute('data-g')] === +b.getAttribute('data-i'))); });
    }
    var pend = !!PEND[pdb], pendBase = BUCKET + pdb + '/ccd2md/dppc/';
    /* a baseline entry: its systems from CCD2MD, MemPrO and MemPrOD, while the MemProtMD simulation is pending */
    function pendingPanel() {
      var l = st.systems || [];
      return '<section class="panel stack"><div class="head-row" style="margin:0"><h2>Membrane systems</h2><span class="tag">MemProtMD simulation pending</span></div>' +
        '<p>This structure was found among the week\'s new PDB releases and placed in a membrane automatically: oriented by MemPrO, the membrane\'s deformation by MemPrOD, and a DPPC bilayer built around it by CCD2MD. Its MemProtMD coarse-grained simulation, with the analyses and pictures that come from it, will replace these when it has run.</p>' +
        (st.systems ? '<p class="small muted">' + (l.length ? 'Available: ' + l.map(function (d) { return (d.key.indexOf('ccd2md/') === 0 ? 'CCD2MD ' : '') + d.label; }).join(', ') + '. Choose <b>3D view</b> to see them.' : 'Its membrane systems could not be loaded.') + '</p>' : '<p class="small muted">Loading the membrane systems…</p>') + '</section>';
    }
    function pendingFiles() {
      var b = BUCKET + pdb + '/', id = extId(pdb), files = [
        ['Input', [['input/' + pdb + '-ready.pdb', 'ready.pdb', 'Prepared structure (PDB)'], ['input/' + pdbCode(pdb) + '.cif', pdbCode(pdb) + '.cif', 'Deposited structure (mmCIF)']]],
        ['MemPrO and MemPrOD', [['mempro/oriented.pdb', 'mempro-oriented.pdb', 'MemPrO orientation (PDB)'], ['mempro/info_rank_1.txt', 'mempro-info.txt', 'MemPrO report'], ['memprod/deformed.pdb', 'memprod-deformed.pdb', 'MemPrOD deformation (PDB)']]],
        ['CCD2MD DPPC', [['ccd2md/dppc/structure.pdb', 'ccd2md-dppc.pdb', 'Coarse-grained system (PDB)'], ['ccd2md/dppc/metadata.json', 'ccd2md-dppc-metadata.json', 'Build record and file list (JSON)']]]];
      return '<section class="panel stack"><h2>Downloads</h2><p class="small muted">Files are served from file storage. Licensed under Creative Commons Attribution 4.0. Each dataset\'s metadata.json lists all its files, topologies and parameters included.</p><div class="files">' + files.map(function (g) {
        return '<div><h3>' + g[0] + '</h3><ul>' + g[1].map(function (f) { var name = id + '-' + f[1];
          return '<li><a href="' + esc(b + f[0]) + '" download="' + esc(name) + '" data-save="' + esc(name) + '" target="_blank" rel="noopener">' + f[2] + '</a><span>' + esc(name) + '</span></li>'; }).join('') + '</ul></div>';
      }).join('') + '</div></section>';
    }
    if (pend) entrySystems(pdb).then(function (l) { st.systems = l; if (route.current.indexOf('ref/PDB/' + pdb) === 0) keep(); });
    function render() {
      var r = (st.rec && st.rec.ref) || {}, s = (st.rec && st.rec.sim) || {}, cit = r.primary_citation || {}, sv = s.sim_validate || {};
      var hasImgs = CFG.remoteImages !== false;
      var byDb = {}; collectionsOf(pdb).forEach(function (g) { var c = colById[g]; (byDb[c.db] = byDb[c.db] || []).push(c); });
      var groups = ['mpm', 'TCDB', 'mpstruc', 'Pfam', 'UniProt', 'organism', 'topology', 'ligand'].map(function (d) {
        var l = (byDb[d] || []).filter(function (c) { return !(DERIVED[d] && c.acc === d); }).sort(function (a, b) { return b.n - a.n; }); if (!l.length) return '';
        if (d === 'TCDB' || d === 'mpstruc') l = l.slice(-2);
        l = l.filter(function (c, i) { return !(l[i + 1] && l[i + 1].title === c.title); });   /* a system named after its only family shows once */
        return '<span class="eyebrow">' + esc(DBNAMES[d]) + '</span><div class="chips">' + l.map(function (c) { return '<a class="chip" href="' + refHref(c.db, c.acc) + '"><span>' + ttl(c.title) + '</span><b>' + num(c.n) + '</b></a>'; }).join('') + '</div>';
      }).join('');
      var snap = pend && st.snap, ch = (snap ? snap.chains : s.chains) || [], selc = ch.filter(function (c) { return c.chainID === chainSel; })[0];
      var contactImgs = []; CONTACTS.forEach(function (cn) { REPS.forEach(function (rp) { contactImgs.push([cn[0] + ', ' + rp[0].toLowerCase(), 'front-contacts-' + cn[1] + '-' + rp[1]]); }); });
      var th0 = snap ? snap.th : s.thinning, prof0 = snap ? st.snapProf : st.rec && st.rec.prof;
      var fl = isFlip(pdb), th = fl ? flipTh(th0) : th0, prof = prof0 ? (fl ? flipProf(prof0) : prof0) : null;
      var h = '<div class="stack-lg"><div class="cols entry"><div class="herocol"><div class="well herowell" id="mol-host"><img class="heroimg' + (fl ? ' flipped' : '') + '" src="' + (imgUrl('pdbhero', pdb) || PH) + '"' + fbAttr('pdbhero', pdb) + ' alt="' + esc(PID(pdb)) + ' in its simulated bilayer" onerror="mpmFb(this)">' +
          '<button type="button" class="btn mol-open" id="mol-open"><svg viewBox="0 0 20 20" aria-hidden="true"><path d="M10 2 17 6v8l-7 4-7-4V6z M10 2v8m0 0 7-4m-7 4-7-4m7 4v8" fill="none" stroke="currentColor" stroke-width="1.5" stroke-linejoin="round"/></svg>3D view</button></div><div id="mol-ctrl"></div></div>' +
        '<div class="stack"><div class="pagehead">' + crumbs([['Home', href('home')], ['Structures', refHref('mpm', 'membrane_proteins')], [PID(pdb), null]]) +
        '<h1>' + ttl(pdbTitle(r.title || e[1], pdb)) + '</h1><div class="idline"><span class="tag">PDB ' + PID(pdb) + '</span>' + (PID(pdb) !== extId(pdb) ? '<span class="mono small muted">' + esc(extId(pdb)) + '</span>' : '') + '' + ((r.subtitle || e[2]) ? '<span>' + esc(sentence(r.subtitle || e[2])) + '</span>' : '') + '</div></div>' +
        '<dl class="facts">' + [['Released', fmtDate(e[5])], ['Method', esc(sentence(e[3] || ''))], ['Resolution', e[4] ? Number(e[4]).toFixed(2).replace(/0$/, '') + ' Å' : ''], ['Organism', orgNames(e).map(function (n) { return '<a href="' + href('search/text') + '?o=' + encodeURIComponent(n) + '"><i>' + esc(n) + '</i></a>'; }).join(', ')],
          ['Ligands', (r.ligands || []).map(function (l) {
            var code = l.ligand_id, name = sentence(l.description || ''), g = colById['ligand|' + code];
            if (!code) return esc(name);
            return '<a class="lig" href="' + (g ? refHref('ligand', code) : ligCcd(code)) + '"' + (g ? '' : ' target="_blank" rel="noopener"') + ' title="' + esc(name ? code + ': ' + name : code) + '"><b>' + esc(code) + '</b>' + (name && name.length <= LIG_MAX ? ' ' + esc(name) : '') + '</a>';
          }).join(' · ')], ['Keywords', esc((r.keywords || []).join(', '))]].filter(function (p) { return p[1]; }).map(function (p) { return '<dt>' + p[0] + '</dt><dd>' + p[1] + '</dd>'; }).join('') + '</dl>' +
        (cit.title ? '<p class="cite">' + esc(ionFix(cit.title)) + ' <span class="muted">' + (r.primary_authors || []).slice(0, 4).map(function (n) { return '<a href="' + authorHref(String(n).trim()) + '">' + esc(String(n).trim().replace(/\.$/, '')) + '</a>'; }).join(', ') + ((r.primary_authors || []).length > 4 ? ' et al' : '') + '. ' + esc(/to be published/i.test(cit.journal || '') ? 'Not yet published' : [cit.journal, cit.year].filter(function (x) { return x && x !== '?'; }).join(' ')) + '.</span> ' + (cit.DOI && /^10\./.test(cit.DOI) ? extA('https://doi.org/' + cit.DOI, 'doi:' + esc(cit.DOI)) : '') + '</p>' : '') +
        '<div class="btns">' + (pend ? extA(pendBase + 'structure.pdb', 'CCD2MD DPPC system ↓', 'btn') : extA(base + 'structures/at.pdb', 'Atomistic PDB ↓', 'btn') + extA('https://molstar.org/viewer/?structure-url=' + encodeURIComponent(base + 'structures/at.pdb') + '&structure-url-format=pdb', 'Open in Mol* ↗', 'btn ghost')) + '<a class="btn ghost" href="' + href('compare/' + pdb) + '">Compare…</a><button type="button" class="btn ghost" id="flip" aria-pressed="' + fl + '" title="Show this entry the other way up, if you think it sits upside down in its membrane">' + FLIP_ICO + (fl ? 'Flipped' : 'Flip') + '</button></div>' + (fl ? '<p class="small muted">Shown the other way up from the simulation' + (autoFlip(pdb) ? ', because ' + flipWhy(pdb) : '') + ': pictures, the 3D view, the chain icons, the topology and leaflets are all turned over. Select Flipped to undo.</p>' :
          autoFlip(pdb) ? '<p class="small muted">Shown as simulated, by your choice. By default it is turned over, because ' + flipWhy(pdb) + '.</p>' : '') + xlinks(pdb, r) + '</div></div>' +
        (groups ? '<section class="panel"><h2>Member of</h2><div class="groups">' + groups + '</div></section>' : '') +
        (pend ? pendingPanel() : '<section class="stack"><div class="head-row" style="margin:0"><h2>Simulation</h2><span class="mono muted">' + sim + '</span></div>' +
        (s.thinning ? '<div class="panel stack"><h3>Bilayer thickness</h3>' + gauge(s.thinning) + (sv.n_lipid_molecules ? '<p class="small muted">' + num(sv.n_lipid_molecules) + ' ' + esc(Object.keys(s.composition || { lipid: 1 }).join('/')) + ' lipids around ' + num(sv.n_protein_residues) + ' protein residues.</p>' : '') + '</div>' : '') +
        (hasImgs ? '<div class="panel"><div class="views">' +
          view(VIEWS[0][0], VIEWS[0][1], st.v[0], 'dist', 'rotate', seg('v0', VIEWS[0][1].map(function (o) { return o[0]; }), st.v[0], 'Membrane distortion view'), VIEWS[0][3]) +
          view(VIEWS[1][0], VIEWS[1][1], st.v[1], 'lip', 'fade', seg('v1', VIEWS[1][1].map(function (o) { return o[0]; }), st.v[1], 'Lipid view'), VIEWS[1][3]) +
          view('Lipid contacts', contactImgs, st.contact * 2 + st.rep, 'con', 'fade', '<div class="btns">' + seg('contact', CONTACTS.map(function (c) { return c[0]; }), st.contact, 'Contact group') + seg('rep', REPS.map(function (c) { return c[0]; }), st.rep, 'Representation') + '</div>', 'Average occupancy of the chosen group within 6 Å of the protein over the final 800 ns.') + '</div></div>'
          : '<p class="small muted">Rendered images load from file storage, which this preview cannot reach.</p>') +
          '</section>') +
        '<section class="panel stack"><h2>Polypeptide chains</h2>' + (snap ? '<p class="small muted"><span class="tag">From the starting snapshot</span> Worked out from the single frame of the CCD2MD system, as the simulation is pending. The full analysis will replace it.</p>' : '') + (!st.tried ? '<p class="muted">Loading…</p>' : !ch.length ? '<p class="muted">' + (pend ? 'The chain analysis is not ready for this entry yet.' : 'No chain analysis is recorded for this entry.') + '</p>' :
          '<div class="chainpick">' + ch.map(function (c) {
            var tm = c.tm_alpha ? c.tm_alpha + ' TM helices' : c.tm_beta ? c.tm_beta + ' TM strands' : c.type;
            return '<a href="' + href('ref/PDB/' + pdb + '/chain/' + c.chainID) + '"' + (c.chainID === chainSel ? ' aria-current="true"' : '') + '>' + (prof && prof.c[c.chainID] ? '<span class="chainsvg">' + violin(prof, c.chainID, th) + '</span>' : '') + '<span>Chain ' + esc(c.chainID) + '<small>' + esc(tm) + '</small></span></a>';
          }).join('') + '</div>' + (prof ? '<p class="small muted">Each icon shows where the chain\'s residues sit along the bilayer normal: all residues in white, helices in blue, strands in green. The shaded band is the bulk bilayer.</p>' : '') +
          (selc ? '<dl class="facts"><dt>Placement</dt><dd>' + esc(sentence(selc.type.toUpperCase())) + '</dd><dt>Membrane-spanning helices</dt><dd>' + selc.tm_alpha + '</dd><dt>Membrane-spanning strands</dt><dd>' + selc.tm_beta + '</dd>' + (snap ? '' : '<dt>Lipid-facing elements</dt><dd>' + (selc.tm_alpha_lipid + selc.tm_beta_lipid) + '</dd>') + '</dl>' +
            '<div id="chain-view" class="stack"><p class="muted">Loading the chain analysis…</p></div>' : '<p class="small muted">Choose a chain for its membrane placement, topology and contacts along its sequence.</p>')) + '</section>' +
          (snap ? snapPlacement(snap) : '') + snapPlug(st.lum || {}, pdb, fl) + ((st.lum || {}).rotor || !(st.lum || {}).channel && !((st.lum || {}).through || []).some(function (t) { return t && t.place === 'subunit'; }) && lumsOf(st.lum || {}, 'plug').length || (st.lum || {}).through && !st.lum.pore ? '' : snapPore(st.lum && st.lum.pore ? Object.assign({ th: th0 }, st.lum) : snap || {}, fl)) +
          '<section class="panel stack" id="dyn" hidden><h2>Coarse-grained Molecular Dynamics Simulation</h2><div class="well herowell dyn-well"><img class="heroimg' + (fl ? ' flipped' : '') + '" src="' + (imgUrl('pdbsim', pdb) || PH) + '"' + fbAttr('pdbsim', pdb) + ' alt="" onerror="mpmFb(this)">' +
          '<button type="button" class="btn mol-open" id="dyn-open"><svg viewBox="0 0 20 20" aria-hidden="true"><path d="M6 4v12l10-6z" fill="currentColor"/></svg>Play the simulation</button></div>' +
          '<div class="btns dyn-ctl" hidden><button type="button" class="btn ghost" id="dyn-play">Pause</button></div><p class="small muted dyn-status"></p></section>' +
        (pend ? pendingFiles() : '<section class="panel stack"><h2>Downloads</h2><p class="small muted">Files are served from file storage. Licensed under Creative Commons Attribution 4.0.</p><div class="files">' + FILES.map(function (g) {
          return '<div><h3>' + g[0] + '</h3><ul>' + g[1].map(function (f) { var name = extId(pdb) + '-' + f[0];
            var z = /^zip:/.test(f[1]) && f[1].slice(4);
            var u = f[1] === 'ready:' ? BUCKET + pdb + '/input/' + pdb + '-ready.pdb' : z ? oxBase + 'files/run/' + z + '.zip' : /^ox:/.test(f[1]) ? oxBase + f[1].slice(3) : base + f[1];
            return '<li><a href="' + esc(u) + '" download="' + esc(name) + '" data-save="' + esc(name) + '"' + (z ? ' data-zip="' + esc(base + 'run/' + z + '.json') + '" data-base="' + esc(base) + '"' : '') + ' target="_blank" rel="noopener">' + f[2] + '</a><span>' + esc(name) + '</span></li>'; }).join('') + '</ul></div>';
        }).join('') + '</div></section>') + citeBox(pdb, cit) + '</div>';
      show(null, h, plain(pdbTitle(r.title || e[1], pdb)) + ' (' + PID(pdb) + ')');
      if (molMount.pdb !== pdb) { molMount.pdb = pdb; molMount.lipids = molMount.chains = null; }
      molMount(pdb, base, Object.keys(s.composition || {}), ch.map(function (c) { return c.chainID; }));
      mddbCount(pdb); wireCite(pdb, cit);
      if (selc) chainView(pdb, base, chainSel, th, st);
      var p3 = document.getElementById('pore-3d'), pf = document.getElementById('pore-form');
      if (pf) loadPairs().then(function (D) { var o = otherForm(D, pdb); if (o) pf.innerHTML = '<a class="btn ghost" href="' + href('compare/' + pdb + '/' + o[0]) + '">Compare with ' + (o[1] === 'open' ? 'an open' : 'a closed') + ' form</a>'; });
      var q3 = document.getElementById('plug-3d');
      if (q3) q3.addEventListener('click', function () {
        if (MOL.open && MOL.pdb === pdb) { MOL.plug = 1; MOL.pore = 0; molControls(base); if (MOL.viewer) molPaint(base); }
        else { molOpen.plug = 1; molOpen(pdb, base); }
        var mh = document.getElementById('mol-host'); if (mh) mh.scrollIntoView({ block: 'center' });
      });
      if (p3) p3.addEventListener('click', function () {
        if (MOL.open && MOL.pdb === pdb) { MOL.pore = 1; MOL.plug = 0; molControls(base); if (MOL.viewer) molPaint(base); }
        else { molOpen.pore = 1; molOpen(pdb, base); }
        var mh = document.getElementById('mol-host'); if (mh) mh.scrollIntoView({ block: 'center' });
      });
      var fb = document.getElementById('flip');
      if (fb) fb.addEventListener('click', function () {
        if (st.flipping) return; st.flipping = true;
        flipAnim(document.getElementById('app') || document.body, function () {
          setFlip(pdb, !isFlip(pdb)); keep(); st.flipping = false;
          if (MOL.viewer && MOL.pdb === pdb) { MOL.first = true; molPaint(base, function () { unturn(document.getElementById('mol-host')); }); }
          var b2 = document.getElementById('flip'); if (b2) b2.focus();
        });
      });
      each('[data-g]', function (b) { b.addEventListener('click', function () {
        var g = b.getAttribute('data-g'), i = +b.getAttribute('data-i');
        if (g === 'v0') st.v[0] = i; else if (g === 'v1') st.v[1] = i; else st[g] = i;
        applyViews();
      }); });
      applyViews();
      clearTimeout(st.pre); st.pre = setTimeout(function () { each('.stage img[data-src]', function (f) { f.src = f.getAttribute('data-src'); f.removeAttribute('data-src'); }); }, 1500);
    }
    function keep() { var y = window.scrollY; render(); window.scrollTo(0, y); }
    render();
    var jobs = [];
    jobs.push(getJSON('data/entries/' + pdb + '.json').then(function (j) { st.rec = j; }).catch(function () {}));
    if (pend) jobs.push(chainData(base).then(function (d) { if (d && d.csv) { st.snap = d; st.snapProf = snapProf(d); } }));
    jobs.push(lumData(pdb).then(function (d) { st.lum = d; }));
    Promise.all(jobs).then(function () { st.tried = true; if (route.current.indexOf('ref/PDB/' + pdb) === 0) keep(); });
  }

  /* ---------- chain analysis: topology and sequence views, drawn from each simulation's own files ---------- */
  var YAML_LIB = CFG.yaml || 'https://cdn.jsdelivr.net/npm/js-yaml@4.1.0/dist/js-yaml.min.js', yamlLib = null, CHAIN_DATA = {};
  var AA1 = { ALA: 'A', ARG: 'R', ASN: 'N', ASP: 'D', CYS: 'C', GLN: 'Q', GLU: 'E', GLY: 'G', HIS: 'H', ILE: 'I', LEU: 'L', LYS: 'K', MET: 'M', PHE: 'F', PRO: 'P', SER: 'S', THR: 'T', TRP: 'W', TYR: 'Y', VAL: 'V', HSD: 'H', HSE: 'H', HSP: 'H', HIE: 'H', HID: 'H', CYX: 'C', MSE: 'M' };

  /* amino-acid colours, one scheme across the site (alignment logo, lipid-bead panel): positive blue, His pale blue,
     negative red, hydrophobic black, aromatic purple, Cys gold, polar green, Gly and Pro orange */
  var AA_GROUPS = [['KR', '#2f6fd0', 'Positive'], ['H', '#5b9ae0', 'His'], ['DE', '#c43c4b', 'Negative'], ['AILV', null, 'Hydrophobic'],
    ['FWY', '#7a4fc4', 'Aromatic'], ['CM', '#c09000', 'Sulphur'], ['STNQ', '#17946b', 'Polar'], ['GP', '#e07b1a', 'Gly, Pro']];
  function aaCol(a, ink) { for (var k = 0; k < AA_GROUPS.length; k++) if (AA_GROUPS[k][0].indexOf(a) >= 0) return AA_GROUPS[k][1] || ink || 'var(--ink)'; return ink || 'var(--ink)'; }  var OVERLAYS = [['Secondary structure', null], ['Lipids', 'lipids'], ['Tails', 'group=Tail'], ['Heads', 'group=Head'], ['Solvent', 'group=Solvent'], ['Upper leaflet', 'leaflet=a'], ['Lower leaflet', 'leaflet=b']];
  /* colourings that come from the sequence alone, for every entry: Kyte-Doolittle hydropathy, and formal charge with
     histidine apart. "of" gives 0 to 1 along the colours; 0.5 is neutral */
  var KD_HYD = { ILE: 4.5, VAL: 4.2, LEU: 3.8, PHE: 2.8, CYS: 2.5, MET: 1.9, ALA: 1.8, GLY: -0.4, THR: -0.7, SER: -0.8, TRP: -0.9, TYR: -1.3, PRO: -1.6, HIS: -3.2, GLU: -3.5, GLN: -3.5, ASP: -3.5, ASN: -3.5, LYS: -3.9, ARG: -4.5 };
  var RES3 = { HSD: 'HIS', HSE: 'HIS', HSP: 'HIS', CYX: 'CYS', MSE: 'MET' };
  function res3(r) { return RES3[r.resName] || r.resName; }
  var PROPS = {
    'prop:hydropathy': { cols: ['#2c7fb8', '#f7f7f5', '#c2660a'], ends: ['Hydrophilic', 'Hydrophobic'], text: 'hydrophobicity (Kyte–Doolittle scale)',
      of: function (r) { var v = KD_HYD[res3(r)]; return v == null ? 0.5 : (v + 4.5) / 9; } },
    'prop:charge': { cols: ['#c43c4b', '#f7f7f5', '#2f6fd0'], ends: ['Negative', 'Positive'], text: 'charge: Lys and Arg blue, Asp and Glu red, His pale blue',
      of: function (r) { var a = res3(r); return a === 'LYS' || a === 'ARG' ? 1 : a === 'ASP' || a === 'GLU' ? 0 : a === 'HIS' ? 0.7 : 0.5; } }
  };
  OVERLAYS.push(['Hydrophobicity', 'prop:hydropathy'], ['Charge', 'prop:charge']);
  var CONTACT_OV = OVERLAYS.filter(function (o) { return o[1] && !PROPS[o[1]]; });
  function propCol(ov, r) { return gradCol(ov, r ? PROPS[ov].of(r) : 0.5); }
  function gradCol(ov, v) {
    var c = PROPS[ov].cols;
    return 'color-mix(in oklab, ' + (v < 0.5 ? c[0] : c[2]) + ' ' + Math.round(Math.abs(v - 0.5) * 200) + '%, ' + c[1] + ')';
  }
  function ovKey(ov, ends) {
    var P = PROPS[ov];
    return '<div class="ct-key" aria-hidden="true"><span>' + (P ? P.ends[0] : ends[0]) + '</span><i class="seq-key"' + (P ? ' style="background:linear-gradient(to right,' + P.cols.join(',') + ')"' : '') + '></i><span>' + (P ? P.ends[1] : ends[1]) + '</span></div>';
  }
  /* named apart from the lipid-contacts panel's BEADS further down, which would otherwise replace this list (var hoisting) */
  var SEQ_BEADS = ['Choline', 'Phosphate', 'Glycerol', 'Tail_1', 'Tail_2', 'Tail_3', 'Tail_4'];
  function loadYaml() {
    if (window.jsyaml) return Promise.resolve(window.jsyaml);
    if (yamlLib) return yamlLib;
    yamlLib = new Promise(function (ok, no) {
      var sc = document.createElement('script'); sc.src = YAML_LIB; sc.async = true;
      sc.onload = function () { window.jsyaml ? ok(window.jsyaml) : no(new Error('yaml')); };
      sc.onerror = function () { yamlLib = null; sc.remove(); no(new Error('yaml')); };
      document.head.appendChild(sc);
    });
    return yamlLib;
  }
  function parseCsv(t) {
    var lines = t.split(/\r?\n/).filter(Boolean), head = lines[0].split(',');
    /* "lipids": contact with any lipid, whatever its name (the largest lipid resname column) */
    var lip = head.filter(function (h) { return /^resname=/.test(h) && !/^resname=(W|ION|NA|CL|WF)$/.test(h); });
    return { head: head, rows: lines.slice(1).map(function (l) { var f = l.split(','), o = {}; head.forEach(function (h, i) { o[h] = f[i]; });
      o.lipids = lip.length ? String(Math.max.apply(null, lip.map(function (h) { return parseFloat(o[h]) || 0; }))) : String(Math.max(parseFloat(o['group=Tail']) || 0, parseFloat(o['group=Head']) || 0)); return o; }) };
  }
  /* an entry with no simulation yet: the same table from the one frame of its CCD2MD system
     (data/snapshot/, from .github/memprotmd/snapshot.py). Contact columns hold closeness to lipid there, not time */
  var SNAP_COLS = [['lipids', 'near_lipid', 'lipids'], ['group=Tail', 'near_tails', 'tail'], ['group=Head', 'near_heads', 'head'], ['group=Solvent', 'near_water', 'solvent'],
    ['leaflet=a', 'near_upper_leaflet', 'upper'], ['leaflet=b', 'near_lower_leaflet', 'lower']];
  var SNAP_TRACKS = [['Upper leaflet', ['leaflet=a']], ['Lipid heads', ['group=Head']], ['Lipid tails', ['group=Tail']], ['Lower leaflet', ['leaflet=b']], ['Water', ['group=Solvent']]];
  var AA3 = { A: 'ALA', R: 'ARG', N: 'ASN', D: 'ASP', C: 'CYS', Q: 'GLN', E: 'GLU', G: 'GLY', H: 'HIS', I: 'ILE', L: 'LEU', K: 'LYS', M: 'MET', F: 'PHE', P: 'PRO', S: 'SER', T: 'THR', W: 'TRP', Y: 'TYR', V: 'VAL' };
  function snapUnpack(c) {
    var num = [];
    c.num.split(',').forEach(function (t) { var p = t.split(':'); if (p.length < 2) num.push(t); else for (var n = +p[0]; n <= +p[1]; n++) num.push(String(n)); });
    function digit(i) { var k = c.xyz.charCodeAt(i); return k - 35 - (k > 92 ? 1 : 0); }
    return num.map(function (n, i) {
      var o = { chainID: c.id, chainInstance: '1', resName: AA3[c.res[i]] || 'UNK', resSeq: String(parseInt(n, 10)), iCode: n.replace(/^-?\d+/, ''), DSSP: c.ss[i].trim() };
      ['x', 'y', 'z'].forEach(function (k, j) { var v = 91 * digit(6 * i + 2 * j) + digit(6 * i + 2 * j + 1); o[k] = v === 8280 ? '' : ((v - 4140) / 10).toFixed(1); });
      SNAP_COLS.forEach(function (k) { o[k[0]] = o[k[1]] = String((c[k[2]].charCodeAt(i) - 65) / 20); });
      return o;
    });
  }
  /* MemPlug's lumens and MemPore's path of an entry (memplug.py), {} where there are none yet */
  var LUM = {};
  function lumData(pdb) {
    return LUM[pdb] || (LUM[pdb] = getJSON('data/lumens/' + pdb + '.json').then(function (d) {
      /* read from its CCD2MD system, but the 3D view opens on the simulation: the path would be drawn in the wrong place */
      if (d.from === 'ccd2md' && !PEND[pdb] && !CPIC[pdb]) {
        if (d.pore) delete d.pore.way;
        (d.lumens || []).forEach(function (part) { part.forEach(function (x) { if (x.ways) { x.shape = x.ways[0]; delete x.ways; } }); });
      }
      return d;
    }).catch(function () { return {}; }));
  }
  function snapData(pdb) {
    return getJSON('data/snapshot/' + pdb + '.json').then(function (s) {
      /* every residue of every copy, in the order the 3D files number them; only a chain's first copy has positions */
      var rows = [], first = s.chains.map(snapUnpack);
      s.order.forEach(function (r) {
        for (var i = r[1]; i < r[1] + r[2]; i++) { var o = first[r[0]][i]; if (r[3] > 1) { o = Object.assign({}, o); o.chainInstance = String(r[3]); o.x = o.y = o.z = ''; } rows.push(o); }
      });
      return { topo: null, snapshot: true, th: s.th, place: s.place, pore: s.pore, csv: { head: ['chainID', 'resName', 'resSeq', 'iCode', 'DSSP', 'x', 'y', 'z'].concat(SNAP_COLS.map(function (k) { return k[1]; })), rows: rows },
        chains: s.chains.map(function (c) { return { chainID: c.id, count: c.copies, type: c.type, tm_alpha: c.tm_alpha, tm_beta: c.tm_beta }; }) };
    }).catch(function () { return { topo: null, csv: null }; });
  }
  /* how an entry with no simulation sits in its membrane, and its permeation path if there is one (snapshot.py) */
  function snapPlacement(d) {
    var p = d.place || {}, f = [], n = d.chains.reduce(function (a, c) { return a + (c.tm_alpha + c.tm_beta) * c.count; }, 0);
    if (n) f.push(['Membrane crossings', n + ', in ' + d.chains.reduce(function (a, c) { return a + (c.tm_alpha + c.tm_beta ? c.count : 0); }, 0) + (d.chains.filter(function (c) { return c.tm_alpha + c.tm_beta; }).length === 1 && d.chains.filter(function (c) { return c.tm_alpha + c.tm_beta; })[0].count === 1 ? ' chain' : ' chains')]);
    if (p.tilt != null) f.push(['Helix tilt', p.tilt.toFixed(1) + '° for the bundle as a whole']);
    if (p.energy != null) f.push(['MemPrO energy', p.energy.toFixed(1).replace('-', '−') + (p.residues ? ' (' + (p.energy / p.residues).toFixed(2).replace('-', '−') + ' a residue in the membrane)' : '')]);
    if (p.beside) f.push(['Predicted thickness', p.beside.toFixed(1) + ' Å beside the protein (MemPrOD)']);
    if (!f.length) return '';
    return '<section class="panel stack"><h2>Placement in the membrane</h2><dl class="facts">' + f.map(function (x) { return '<dt>' + x[0] + '</dt><dd>' + x[1] + '</dd>'; }).join('') + '</dl>' +
      (p.energy > 0 ? '<p class="small"><b>Needs checking.</b> MemPrO’s energy is above zero, so it found no pose where this structure clearly prefers the membrane.</p>' : '') +
      (p.beside ? more('<p>MemPrOD’s thickness is a prediction. Across 1,303 entries it ranks proteins much as the simulations do (rank correlation 0.66), but it understates how far they thin the membrane.</p>', 'About the thickness') : '') + '</section>';
  }
  /* text that few readers need, behind one word */
  function more(h, label) { return '<details class="more"><summary>' + (label || 'How this works') + '</summary>' + h + '</details>'; }
  /* MemPlug's answer for one space: a part of the protein's own way through (connected.py), which is a pore or a plug from end
     to end, or a space beside it. '' is a gap or a cavity, and not worth a reader's time */
  function lumKind(x, d) {
    if (d.through) return x.what || '';
    /* a record from before version 6 of memplug.py, until every entry has been measured again */
    if (d.rotor) return x.middle ? 'plug' : '';
    if (x.is === 'narrow') return '';
    if (x.p == null) {           /* a record from before the chance was kept: CHANCE in lumen.py */
      var a = Math.log(x.r / 5), c = x.core - 0.8; x.p = 1 / (1 + Math.exp(-(0.6621 + 1.013 * a + 1.3067 * c + 0.6016 * a * c + 0.28 * a * a - 1.084 * c * c)));
    }
    return d.channel && x.is === 'pore' ? 'pore' : x.r >= 3.5 && x.p >= 0.4 ? 'plug' : '';
  }
  function lumsOf(d, kind) { var o = []; (d.lumens || []).forEach(function (part, i) { part.forEach(function (x) { if (lumKind(x, d) === kind) o.push([x, i]); }); }); return o; }
  /* one space from the side, as wide as it is and coloured by its lining, in the membrane */
  function lumShape(way, fl, id) {
    var S = 3.4, pts = way.map(function (q) { return [q[3], q[2], q[4]]; }), mid = (pts[0][1] + pts[pts.length - 1][1]) / 2, mx = Math.max(7, Math.max.apply(null, pts.map(function (q) { return q[0]; }))) + 2;
    pts = pts.map(function (q) { return [q[0], (q[1] - mid) * (fl ? -1 : 1), q[2]]; }).sort(function (a, b) { return b[1] - a[1]; });
    /* even out the 1 Å grid the widths were read on */
    pts = pts.map(function (q, i) { var n = pts.slice(Math.max(0, i - 1), i + 2); return [n.reduce(function (s, v) { return s + v[0]; }, 0) / n.length, q[1], q[2]]; });
    var t = 20, W = 2 * mx * S, H = 2 * t * S, X = function (r) { return (W / 2 + r * S).toFixed(1); }, Y = function (z) { return ((t - z) * S).toFixed(1); };
    return '<svg class="lum" viewBox="0 0 ' + W.toFixed(0) + ' ' + H + '" width="' + W.toFixed(0) + '" height="' + H + '" aria-hidden="true"><defs><linearGradient id="' + id + '" gradientUnits="userSpaceOnUse" x1="0" x2="0" y1="0" y2="' + H + '">' +
      pts.map(function (q) { return '<stop offset="' + ((t - q[1]) / (2 * t)).toFixed(3) + '" stop-color="' + poreCol('wall', q[2]) + '"/>'; }).join('') + '</linearGradient></defs><rect width="100%" height="100%" fill="var(--tint)"/>' +
      '<path d="M' + pts.map(function (q) { return X(-q[0]) + ',' + Y(q[1]); }).join(' L') + ' L' + pts.slice().reverse().map(function (q) { return X(q[0]) + ',' + Y(q[1]); }).join(' L') + ' Z" fill="url(#' + id + ')" stroke="var(--muted)" stroke-width="1.2" stroke-linejoin="round"/></svg>';
  }
  /* plug and pore are predictions: what the deposited structure shows in the space backs them or challenges them */
  function lumEvidence(xs, kind) {
    function sum(f) { var o = {}; xs.forEach(function (x) { Object.keys(x[f] || {}).forEach(function (k) { o[k] = (o[k] || 0) + x[f][k]; }); }); return o; }
    var S = Object.keys(sum('seen')), k = S.filter(function (c) { return c !== 'UNL'; }), W = sum('wet'), ions = Object.keys(W).filter(function (c) { return c !== 'water'; }), out = [];
    function says(backs) { return backs ? ' This supports the prediction.' : ' <b>This challenges the prediction.</b>'; }
    if (S.length) out.push('Lipid or detergent is seen here in the deposited structure' + (k.length ? ' (' + esc(k.join(', ')) + ')' : '') + '.' + says(kind === 'plug'));
    if (ions.length || W.water > 2) out.push([W.water ? W.water + (W.water === 1 ? ' water' : ' waters') : '', ions.length ? 'ions (' + esc(ions.join(', ')) + ')' : ''].filter(Boolean).join(' and ').replace(/^i/, 'I') + ' ' + (W.water === 1 && !ions.length ? 'is' : 'are') + ' seen here in the deposited structure.' + says(kind === 'pore'));
    return out.join('<br>');
  }
  function snapPlug(d, pdb, fl) {
    var L = lumsOf(d, 'plug'), U = lumsOf(d, 'unsure');
    if (U.length) return '<section class="panel stack" id="plug-or-pore"><h2>Plug or pore?</h2><p>This model cannot say. Its middle is greasy, but the subunits start at residue ' + esc(String(d.begins)) + ', and the missing part may line it.</p>' +
      (plugWays(d).length ? '<div class="btns"><button type="button" class="btn ghost" id="plug-3d">Show in 3D</button></div>' : '') + '</section>';
    if (!L.length) return '';
    var two = d.lumens.length > 1, sim = d.from === 'sim', all = [], own = L.some(function (q) { return q[0].on; }) && (d.through || []).filter(function (t) { return t && t.is === 'plug'; })[0];
    var rows = L.map(function (q, i) {
      var x = q[0], way = x.shape || (x.ways || [])[0], ev = lumEvidence([x], 'plug'); if (way && way.length < 4) way = null;
      all.push('Mean radius ' + x.r.toFixed(1) + ' Å, lining ' + x.core.toFixed(2).replace('-', '−') + '' + (x.p == null ? '' : ', chance of lipid ' + Math.round(100 * x.p) + '%'));
      return '<li class="lum-row">' + (way ? lumShape(way, fl, 'lum' + i) : '') + '<div>' + (x.n > 1 || two || L.length > 1 ? '<b>' + (x.n > 1 ? x.n + ' alike' : 'Plug ' + (i + 1)) + (two ? ', ' + (q[1] ? 'upper' : 'lower') + ' membrane' : '') + '</b><br>' : '') +
        (x.lipids ? x.lipids + (x.lipids === 1 ? ' lipid' : ' lipids') + ' inside' : '<b>Empty in this model</b>, so lipid is probably missing') + '.' + (ev ? '<br>' + ev : '') + '</div></li>';
    });
    return '<section class="panel stack" id="plug-or-pore"><h2>Plug</h2><p>' + (own && own.by === 'ring' ? 'The middle of this ring of small subunits is predicted to be filled with lipid, with nothing passing through it.' : own ? 'The middle of this protein is greasy from end to end. It is predicted to be filled with lipid, with nothing passing through it.' : 'This protein has a greasy space ' + (d.channel ? 'beside its pore' : 'across the membrane') + ', predicted to be filled with lipid.') + '</p>' +
      '<ul class="lums">' + rows.join('') + '</ul>' + (plugWays(d).length ? '<div class="btns"><button type="button" class="btn ghost" id="plug-3d">Show in 3D</button></div>' : '') +
      more('<p>MemPlug. ' + all.join('. ') + '.</p><p>Each shape is the space seen from the side, coloured by its lining: green suits water, brown is greasy. The lining is each amino acid’s contact with lipid tails against solvent in MemProtMD’s simulations. ' + 'The chance is fitted to where lipid or detergent is seen in 648 proteins. ' + (own ? own.by === 'ring' ? 'A ring of eight or more small helical subunits is taken to be packed round lipid.' : 'A pore has a polar stretch somewhere along it, such as a selectivity filter. Here, at most ' + Math.round(100 * own.polar) + '% of the atoms facing any part are oxygen or nitrogen; a pore has half or more.' : '') + '</p>' +
        '<p>' + (sim ? 'Measured in the last frame of the simulation' : 'Measured in the starting snapshot') + (d.cofactors ? ', with the protein’s cofactors put back' : '') + '.' + (d.begins ? ' The subunits start at residue ' + esc(String(d.begins)) + ', so some of the lining may be missing.' : '') + '</p>') + '</section>';
  }
  function snapPore(d, fl) {
    var P = d.pore; if (!P) return '';
    var S = 6, H = 0, pts = P.r.map(function (r, i) { return r == null ? null : [r, (P.z0 + i * P.dz) * (fl ? -1 : 1)]; }).filter(Boolean).sort(function (a, b) { return b[1] - a[1]; });
    var zm = Math.max(21, -P.z0 + 2), mx = Math.min(16, Math.max(5, Math.max.apply(null, pts.map(function (q) { return q[0]; })))), cx = 60 + mx * S, W = cx + mx * S + 190; H = 2 * zm * S + 34;
    function X(r) { return (cx + Math.max(-mx, Math.min(mx, r)) * S).toFixed(1); } function Y(z) { return (14 + (zm - z) * S).toFixed(1); }
    var at = P.at * (fl ? -1 : 1), t = (d.th && d.th.bulk_thickness || 40) / 2;
    /* its wall in colour, up the page */
    var wall = P.wall ? '<defs><linearGradient id="pore-wall" gradientUnits="userSpaceOnUse" x1="0" x2="0" y1="' + Y(zm) + '" y2="' + Y(-zm) + '">' + P.wall.map(function (v, i) { return [(P.z0 + i * P.dz) * (fl ? -1 : 1), v]; }).sort(function (a, b) { return b[0] - a[0]; }).map(function (q) {
      return '<stop offset="' + ((zm - q[0]) / (2 * zm)).toFixed(4) + '" stop-color="' + poreCol('wall', q[1]) + '"/>'; }).join('') + '</linearGradient></defs>' : '';
    var h = '<svg class="pore" viewBox="0 0 ' + W + ' ' + H + '" width="' + W + '" height="' + H + '" role="img" aria-label="Radius of the permeation path at each depth in the membrane">' + wall +
      '<rect x="44" y="' + Y(Math.min(zm, t)) + '" width="' + (2 * mx * S + 32) + '" height="' + (2 * Math.min(zm, t) * S).toFixed(1) + '" fill="var(--tint)"/>' +
      '<path d="M' + pts.map(function (q) { return X(-q[0]) + ',' + Y(q[1]); }).join(' L') + ' L' + pts.slice().reverse().map(function (q) { return X(q[0]) + ',' + Y(q[1]); }).join(' L') + ' Z" fill="' + (wall ? 'url(#pore-wall)' : 'var(--surface)') + '" stroke="var(--muted)" stroke-width="1.5" stroke-linejoin="round"/>' +
      '<g font-size="11" fill="var(--muted)">' + [-20, -10, 0, 10, 20].map(function (z) { return '<text x="38" y="' + (+Y(z) + 4) + '" text-anchor="end">' + (z > 0 ? '+' : z < 0 ? '−' : '') + Math.abs(z) + '</text>'; }).join('') +
      '<line x1="' + X(-5) + '" x2="' + X(5) + '" y1="' + (H - 12) + '" y2="' + (H - 12) + '" stroke="currentColor"/><text x="' + cx + '" y="' + (H - 1) + '" text-anchor="middle">10 Å</text></g>' +
      '<line x1="' + X(P.min) + '" x2="' + (cx + mx * S + 24) + '" y1="' + Y(at) + '" y2="' + Y(at) + '" stroke="var(--heat-pos)" stroke-dasharray="3 3"/><g font-size="12" fill="var(--ink)"><text x="' + (cx + mx * S + 28) + '" y="' + (+Y(at) + 4) + '" font-weight="700">' + P.min.toFixed(1) + ' Å radius</text>' +
      '<text x="' + (cx + mx * S + 28) + '" y="' + (+Y(at) + 20) + '" fill="var(--muted)">narrowest point</text></g></svg>';
    function where(z) { return Math.abs(z) < 1 ? 'at the membrane’s centre' : Math.abs(z).toFixed(0) + ' Å ' + (z > 0 ? 'above' : 'below') + ' the membrane’s centre'; }
    var D = P.dewet, dz = D && D.at != null ? where(D.at * (fl ? -1 : 1)) : '';
    var F = P.filter, evid = lumEvidence(lumsOf(d, 'pore').map(function (q) { return q[0]; }), 'pore');
    var fits = P.min >= 1.4, dry = D && D.dry, held = lumsOf(d, 'pore').reduce(function (n, q) { return n + (Object.keys(q[0].seen || {}).length ? 0 : q[0].lipids); }, 0);      /* not where the structure shows lipid there too */
    return '<section class="panel stack" id="pore"><h2>' + (d.channel ? 'Pore' : 'Permeation path') + (P.turn ? 's' : '') + '</h2><p>' + (P.turn ? 'One in each of the ' + P.turn[0] + ' subunits. ' : '') +
      (P.min < 0.05 ? 'Closes completely' : 'Narrowest radius <b>' + P.min.toFixed(1) + ' Å</b>') + (P.line.length ? ', at ' + esc(P.line.slice(0, 3).join(', ')) : '') + ': ' +
      (!fits ? 'too narrow for water' : dry ? 'wide enough for water, but too greasy to let it in' : 'wide enough for water') + '.' + (d.through && evid ? '<br>' + evid : '') +
      (held ? ' The ' + (held === 1 ? 'lipid' : held + ' lipids') + ' inside ' + (held === 1 ? 'is' : 'are') + ' probably trapped.' : '') + '</p>' +
      (P.way ? '<div class="btns"><button type="button" class="btn ghost" id="pore-3d">Show in 3D</button><span id="pore-form"></span></div>' : '') + '<div class="scroll">' + h + '</div>' +
      more((wall ? poreKey('wall') : '') + '<p>MemPore. ' + (F ? 'The selectivity filter, ' + where(F.at * (fl ? -1 : 1)) + ' (radius ' + F.min.toFixed(1) + ' Å), is not counted, as ions shed water to pass it. ' : '') +
        (D ? 'Score for keeping water out: ' + D.score.toFixed(2) + (D.line && D.line.length ? ', ' + dz + ' (' + esc(D.line.join(', ')) + ')' : '') + '; over 0.55 predicts a barrier (<a href="https://doi.org/10.1073/pnas.1902702116" target="_blank" rel="noopener">Rao et al., 2019</a>). ' : '') +
        'Depth is in Å from the membrane’s centre. ' + (d.channel ? '' : 'This is the widest way across and not on the protein’s own axis, so it may not be one that anything takes. ') + '</p>' +
        '<p>Measured in ' + (d.from === 'sim' ? 'the last frame of the simulation' : 'the starting snapshot') + ', without ligands or ions' + (d.cofactors ? ' but with cofactors put back' : '') + '. The method follows <a href="https://doi.org/10.1016/S0263-7855(97)00009-X" target="_blank" rel="noopener">HOLE</a> (Smart et al., 1996; please cite it) and <a href="https://doi.org/10.1016/j.jmb.2019.06.003" target="_blank" rel="noopener">CHAP</a> (Klesse et al., 2019).</p>') + '</section>';
  }
  /* the density of each chain's residues across the bilayer, as the simulations' records hold it */
  function snapProf(d) {
    var lo = -100, w = 5, n = 40, c = {};
    d.chains.forEach(function (ch) {
      var v = [0, 1, 2].map(function () { return Array(n).fill(0); }), rows = chainRows(d.csv.rows, ch.chainID);
      rows.forEach(function (r) { var i = Math.floor((parseFloat(r.z) - lo) / w); if (!(i >= 0 && i < n)) return; v[0][i] += 1 / rows.length; if (isHelix(r.DSSP)) v[1][i] += 1 / rows.length; else if (isStrand(r.DSSP)) v[2][i] += 1 / rows.length; });
      c[ch.chainID] = v;
    });
    return { lo: lo, w: w, c: c };
  }
  function chainData(base) {
    var own = /\/pdb\/(pdb_\w+)\/memprotmd\/dppc\/$/.exec(base);
    if (own && PEND[own[1]]) return CHAIN_DATA[base] || (CHAIN_DATA[base] = snapData(own[1]));
    /* the topology is worked out in the browser from the per-residue table, for every entry */
    if (!CHAIN_DATA[base]) CHAIN_DATA[base] = fetchText(base + 'contacts/by_resid_postprocess.csv').then(parseCsv).catch(function () { return null; }).then(function (csv) {
      return { topo: null, csv: csv };
    });
    return CHAIN_DATA[base];
  }
  /* sequence tracks: [label, matching columns] — lipid columns are matched by leaflet and bead, whatever the lipid */
  function seqTracks(head) {
    function cols(re) { return head.filter(function (h) { return re.test(h); }); }
    var t = [['Flip-flops', cols(/^leaflet=flip$/)], ['Water', cols(/^resname=W$/)], ['Ions', cols(/^resname=ION$/)]];
    /* drawn as the bilayer reads from top to bottom: upper choline down to its tail ends, then the lower leaflet from its tail ends down to choline */
    ['a', 'b'].forEach(function (l) { (l === 'a' ? SEQ_BEADS : SEQ_BEADS.slice().reverse()).forEach(function (b) { t.push([(l === 'a' ? 'Upper' : 'Lower') + ' ' + b.replace('_', ' ').toLowerCase(), cols(new RegExp('^leaflet=' + l + ';resname=[^;]+;bead=' + b + '$'))]); }); });
    return t.filter(function (x) { return x[1].length; });
  }
  function trackVal(row, cols) { var v = 0; cols.forEach(function (c) { v += parseFloat(row[c]) || 0; }); return Math.min(1, v); }
  function isHelix(d) { return d === 'H' || d === 'G' || d === 'I'; }
  function isStrand(d) { return d === 'E' || d === 'B'; }

  /* ---------- topology worked out in the browser ----------
     Where a simulation has no build_ss_topology file, the same diagram is built here from the per-residue
     table (DSSP code and average position of each residue). It follows the pipeline's build_ss_topology job,
     as ported to Python in MemPrO (mempro/topology.py): positions are smoothed over about one turn, each run
     of one DSSP class becomes an element whose x is the distance travelled in the membrane plane and whose
     y is z, the ends of helices and strands are straightened, and a Bezier curve is fitted. */
  var TOPO_WIN = { E: 4, B: 4, H: 3.6, G: 3, I: 4.1 }, TOPO_EDGE = { ssNone: [0, 1], ssAlpha: [5, 4], ssBeta: [1, 2] }, TOPO_MIN = { ssAlpha: 5, ssBeta: 4 };
  function topoClass(d) { return isHelix(d) ? 'ssAlpha' : isStrand(d) ? 'ssBeta' : 'ssNone'; }
  function topoBezier(n, vals) {
    var deg = n - 1, bin = [1], k;
    for (k = 1; k < n; k++) bin.push(bin[k - 1] * (deg - k + 1) / k);
    return vals.map(function (v) { var row = []; for (var i = 0; i < n; i++) row.push(bin[i] * Math.pow(v, i) * Math.pow(1 - v, deg - i)); return row; });
  }
  function topoSpace(n) { var o = []; for (var i = 0; i < n; i++) o.push(n > 1 ? i / (n - 1) : 0); return o; }
  /* least squares for the inner control points, the first and last fixed at the ends of the element */
  function topoFit(P, n) {
    var m = P.length, M = topoBezier(n, topoSpace(m)), a = P[0], b = P[m - 1], u = n - 2, i, j, k, r, c;
    var nodes = topoSpace(n).map(function (x) { return [a[0] * (1 - x) + b[0] * x, a[1] * (1 - x) + b[1] * x]; });
    if (u > 0 && m > 2) {
      var A = [], B = [];
      for (i = 0; i < u; i++) { A.push([]); B.push([0, 0]); for (j = 0; j < u; j++) A[i].push(i === j ? 1e-9 : 0); }
      for (k = 0; k < m; k++) {
        var tx = P[k][0] - M[k][0] * a[0] - M[k][n - 1] * b[0], ty = P[k][1] - M[k][0] * a[1] - M[k][n - 1] * b[1];
        for (i = 0; i < u; i++) { B[i][0] += M[k][i + 1] * tx; B[i][1] += M[k][i + 1] * ty; for (j = 0; j < u; j++) A[i][j] += M[k][i + 1] * M[k][j + 1]; }
      }
      for (c = 0; c < u; c++) {
        var p = c; for (r = c + 1; r < u; r++) if (Math.abs(A[r][c]) > Math.abs(A[p][c])) p = r;
        var t = A[c]; A[c] = A[p]; A[p] = t; t = B[c]; B[c] = B[p]; B[p] = t;
        if (Math.abs(A[c][c]) < 1e-14) continue;
        for (r = 0; r < u; r++) if (r !== c) { var f = A[r][c] / A[c][c]; if (f) { for (j = c; j < u; j++) A[r][j] -= f * A[c][j]; B[r][0] -= f * B[c][0]; B[r][1] -= f * B[c][1]; } }
      }
      for (i = 0; i < u; i++) if (Math.abs(A[i][i]) >= 1e-14 && isFinite(B[i][0] / A[i][i]) && isFinite(B[i][1] / A[i][i])) nodes[i + 1] = [B[i][0] / A[i][i], B[i][1] / A[i][i]];
    }
    var err = 0;
    for (k = 0; k < m; k++) { var x = 0, y = 0; for (i = 0; i < n; i++) { x += M[k][i] * nodes[i][0]; y += M[k][i] * nodes[i][1]; } err += Math.sqrt((x - P[k][0]) * (x - P[k][0]) + (y - P[k][1]) * (y - P[k][1])); }
    return { err: err / m, nodes: nodes };
  }
  function topoElement(S, cls) {
    var n = S.length, ec = TOPO_EDGE[cls][0], es = TOPO_EDGE[cls][1], ex = [0], ey = S.map(function (q) { return q[2]; }), i;
    if (n < ec * 2 + es) { ec = Math.floor(n / 3); es = Math.floor(n / 3) + 1; }
    for (i = 1; i < n; i++) ex.push(ex[i - 1] + Math.sqrt(Math.pow(S[i][0] - S[i - 1][0], 2) + Math.pow(S[i][1] - S[i - 1][1], 2)));
    if (es > 1) {
      var s0 = [ex[ec], ey[ec]], s1 = [ex[ec + es - 1], ey[ec + es - 1]], e1 = [ex[n - ec - es], ey[n - ec - es]], e0 = [ex[n - ec - 1], ey[n - ec - 1]];
      var sv = [(s1[0] - s0[0]) / (es - 1), (s1[1] - s0[1]) / (es - 1)], ev = [(e1[0] - e0[0]) / (es - 1), (e1[1] - e0[1]) / (es - 1)];
      for (i = 0; i < ec; i++) {
        ex[ec - (i + 1)] = s0[0] - (i + 1) * sv[0]; ey[ec - (i + 1)] = s0[1] - (i + 1) * sv[1];
        ex[n - ec + i] = e0[0] - (i + 1) * ev[0]; ey[n - ec + i] = e0[1] - (i + 1) * ev[1];
      }
    }
    var lo = Math.min.apply(null, ex), P = ex.map(function (x, j) { return [x - lo, ey[j]]; }), best = null;
    for (var np = 2; np <= Math.min(n + 1, 16); np++) { var f = topoFit(P, np); if (!best || f.err < best.err) best = f; if (f.err < 1) break; }
    var M = topoBezier(best.nodes.length, topoSpace(n));
    return M.map(function (row) { var x = 0, y = 0; row.forEach(function (w, k) { x += w * best.nodes[k][0]; y += w * best.nodes[k][1]; }); return { x: x, y: y }; });
  }
  function topoBuild(rows, mid) {
    var pos = rows.map(function (r) { var p = [parseFloat(r.x), parseFloat(r.y), parseFloat(r.z) + mid]; return isFinite(p[0]) && isFinite(p[1]) && isFinite(p[2]) ? p : null; });
    var segs = [], cur = null, last = null;
    pos.forEach(function (p, i) {
      if (!p) { cur = null; return; }
      if (!cur || Math.sqrt(Math.pow(p[0] - last[0], 2) + Math.pow(p[1] - last[1], 2) + Math.pow(p[2] - last[2], 2)) > 6) segs.push(cur = []);
      cur.push(i); last = p;
    });
    return { computed: true, segments: segs.map(function (idxs) {
      var n = idxs.length, raw = idxs.map(function (i) { return pos[i]; });
      var sm = raw.map(function (_, i) {
        var w = Math.min(Math.min(i, n - i - 1) + 1, TOPO_WIN[rows[idxs[i]].DSSP] || 3), nm = 1 / w, fl = (w - 1) / 2, o = 0, v = raw[i].map(function (c) { return c * nm; });
        while (fl > 1e-9) { o++; var cv = Math.min(1, fl); for (var k = 0; k < 3; k++) v[k] += cv * nm * (raw[i + o][k] + raw[i - o][k]); fl -= cv; }
        return v;
      });
      var els = [], prev = null;
      idxs.forEach(function (ri, i) {
        var d = rows[ri].DSSP, cls = topoClass(d), code = cls === 'ssNone' ? '' : d === 'B' ? 'E' : d;
        if (code !== prev) { els.push({ DSSP: code, DSSPClass: cls, idxs: i ? [i - 1] : [], resIdxs: [] }); prev = code; }
        els[els.length - 1].resIdxs.push(ri); els[els.length - 1].idxs.push(i);
      });
      els.forEach(function (el) {
        el.plot = { basisFitted: topoElement(el.idxs.map(function (i) { return sm[i]; }), el.DSSPClass) }; delete el.idxs;
        if (el.resIdxs.length < (TOPO_MIN[el.DSSPClass] || 0)) el.DSSPClass = 'ssNone';   /* too short to draw as a helix or strand */
      });
      return { elements: els };
    }) };
  }

  function topoSvg(ct, rows, th, ov, sel) {
    var S = 3, mid = th && th.bulk_mid != null ? +th.bulk_mid : 0, pts = [], shapes = [], xo = 0, prevEnd = null;
    /* Elements are placed one after another along x and joined into one unbroken line, as MemPrO's layout does:
       the ends of helices and strands are straightened, so each loop is eased to start and end exactly where its
       neighbours are drawn; a helix that DSSP gives in several parts is one shape; a helix and a strand in a row
       get a short joining line; and missing residues are bridged by a dashed line. */
    (ct.segments || []).forEach(function (sg, si) {
      if (si) xo += 12;
      var sx = xo, placed = [], joined = [];
      (sg.elements || []).forEach(function (el) {
        var P = ((el.plot || {}).basisFitted || []).map(function (q) { return [sx + q.x, q.y - mid]; }), res = el.resIdxs || [];
        if (!P.length) return;
        var k = res.length < (TOPO_MIN[el.DSSPClass] || 0) ? 'coil' : el.DSSPClass === 'ssAlpha' ? 'helix' : el.DSSPClass === 'ssBeta' ? 'strand' : 'coil';
        placed.push({ k: k, P: P, res: res.slice(), own: P.slice(Math.max(0, P.length - res.length)) });
        sx = P[P.length - 1][0];
      });
      xo = sx;
      placed.forEach(function (pc, n) {
        var before = joined[joined.length - 1], after = placed[n + 1];
        if (pc.k === 'coil') {
          var m = pc.P.length, d0 = before ? [before.P[before.P.length - 1][0] - pc.P[0][0], before.P[before.P.length - 1][1] - pc.P[0][1]] : [0, 0];
          pc.P.forEach(function (q, i) { var w = m > 1 ? i / (m - 1) : 0; q[0] += (1 - w) * d0[0]; q[1] += (1 - w) * d0[1]; });
          if (after && after.k !== 'coil') { var d1 = [after.P[0][0] - pc.P[m - 1][0], after.P[0][1] - pc.P[m - 1][1]]; pc.P.forEach(function (q, i) { var w = m > 1 ? i / (m - 1) : 1; q[0] += w * d1[0]; q[1] += w * d1[1]; }); }
        } else if (before && before.k === pc.k) {
          before.P = before.P.concat(pc.P); before.res = before.res.concat(pc.res); before.own = before.own.concat(pc.own); return;
        } else if (before && before.k !== 'coil') joined.push({ k: 'coil', P: [before.P[before.P.length - 1].slice(), pc.P[0].slice()], res: [], own: [] });
        joined.push(pc);
      });
      if (prevEnd && joined.length) shapes.push({ k: 'gap', P: [prevEnd.slice(), joined[0].P[0].slice()], res: [], own: [] });
      joined.forEach(function (pc) { shapes.push(pc); pc.res.forEach(function (ri, j) { if (pc.own[j]) pts[ri] = pc.own[j]; }); });
      if (joined.length) prevEnd = joined[joined.length - 1].P[joined[joined.length - 1].P.length - 1];
    });
    if (!shapes.length) return '';
    var am = th && th.annular_mid != null ? th.annular_mid - mid : 0, half = th && th.annular_thickness ? th.annular_thickness / 2 : 20;
    var zs = [am + half + 10, am - half - 10]; shapes.forEach(function (sh) { sh.P.forEach(function (q) { zs.push(q[1]); }); });
    var zmax = Math.max.apply(null, zs) + 4, zmin = Math.min.apply(null, zs) - 4, L = 70, R = 24, T = 10;
    function X(x) { return (L + x * S).toFixed(1); }
    function Y(z) { return (T + (zmax - z) * S).toFixed(1); }
    function line(P) { return P.map(function (q, i) { return (i ? 'L' : 'M') + X(q[0]) + ',' + Y(q[1]); }).join(''); }
    /* loops as a smooth curve through their points (Catmull-Rom, written as cubic Beziers) */
    function curve(P) {
      if (P.length < 3) return line(P);
      var d = 'M' + X(P[0][0]) + ',' + Y(P[0][1]);
      for (var i = 0; i < P.length - 1; i++) {
        var a = P[Math.max(0, i - 1)], b = P[i], c = P[i + 1], e = P[Math.min(P.length - 1, i + 2)];
        d += 'C' + X(b[0] + (c[0] - a[0]) / 6) + ',' + Y(b[1] + (c[1] - a[1]) / 6) + ' ' + X(c[0] - (e[0] - b[0]) / 6) + ',' + Y(c[1] - (e[1] - b[1]) / 6) + ' ' + X(c[0]) + ',' + Y(c[1]);
      }
      return d;
    }
    var bh = th && th.bulk_thickness ? +th.bulk_thickness / 2 : null, thin = bh != null && th.annular_thickness && !th.snapshot ? 2 * half - 2 * bh : null;
    var W = Math.max(L + xo * S + R, thin != null ? L + 330 : 0), H = T + (zmax - zmin) * S + 10 + (thin != null ? 16 : 0), up = am + half, lo = am - half;
    var h = '<svg class="topo" viewBox="0 0 ' + W.toFixed(0) + ' ' + H.toFixed(0) + '" width="' + W.toFixed(0) + '" height="' + H.toFixed(0) + '" role="img" aria-label="Topology of the chain relative to the bilayer">' +
      '<defs><marker id="topo-arrow" viewBox="0 0 10 10" refX="5" refY="5" markerWidth="3.2" markerHeight="3.2" orient="auto"><path d="M0 0L10 5L0 10z" style="fill:var(--ss-strand)"/></marker></defs>' +
      '<rect class="topo-band" x="' + L + '" y="' + Y(up) + '" width="' + (xo * S).toFixed(1) + '" height="' + (half * 2 * S).toFixed(1) + '"/>' +
      '<line class="topo-plane" x1="' + L + '" x2="' + X(xo) + '" y1="' + Y(up) + '" y2="' + Y(up) + '"/><line class="topo-plane" x1="' + L + '" x2="' + X(xo) + '" y1="' + Y(lo) + '" y2="' + Y(lo) + '"/>' +
      '<line class="topo-measure" x1="40" x2="40" y1="' + Y(up) + '" y2="' + Y(lo) + '"/><line class="topo-measure" x1="34" x2="46" y1="' + Y(up) + '" y2="' + Y(up) + '"/><line class="topo-measure" x1="34" x2="46" y1="' + Y(lo) + '" y2="' + Y(lo) + '"/>' +
      '<text class="topo-lbl" x="32" y="' + ((+Y(up) + +Y(lo)) / 2 + 4).toFixed(1) + '" text-anchor="end">' + (half * 2).toFixed(1) + '</text><text class="topo-lbl" x="32" y="' + ((+Y(up) + +Y(lo)) / 2 + 16).toFixed(1) + '" text-anchor="end">\u00c5</text>';
    if (thin != null) {
      h += '<line class="topo-bulk" x1="' + L + '" x2="' + X(xo) + '" y1="' + Y(bh) + '" y2="' + Y(bh) + '"/><line class="topo-bulk" x1="' + L + '" x2="' + X(xo) + '" y1="' + Y(-bh) + '" y2="' + Y(-bh) + '"/>' +
        '<text class="topo-lbl" x="' + L + '" y="' + (H - 6) + '">At protein ' + (2 * half).toFixed(1) + ' \u00c5 (shaded) \u00b7 bulk ' + (2 * bh).toFixed(1) + ' \u00c5 (dotted) \u00b7 ' + (thin < 0 ? '\u2212' : '+') + Math.abs(thin).toFixed(1) + ' \u00c5</text>';
    }
    /* with an overlay, helices and strands become tubes outlined in their structure colour: the tube's width follows
       contact averaged over about a helical turn (five residues), its fill each residue's own contact; loops thicken
       and redden where they touch. The shapes below stay on top, invisible, for hover and selection. */
    if (ov) {
      var prop = PROPS[ov], vOf = function (i) { return prop ? 0.45 : rows[i] ? Math.max(0, Math.min(1, parseFloat(rows[i][ov]) || 0)) : 0; };
      var outl = '', fill = '';
      shapes.forEach(function (sh) {
        var k = sh.k, el = k === 'helix' || k === 'strand', col = k === 'helix' ? 'var(--ss-helix)' : 'var(--ss-strand)';
        if (!el) outl += '<path class="topo-el topo-coil' + (k === 'gap' ? ' topo-gap' : '') + '" d="' + (k === 'coil' && sh.res.length ? curve(sh.P) : line(sh.P)) + '"/>';
        var r2 = sh.res.slice().sort(function (x, y) { return x - y; }), last = null;
        for (var j = 0; j + 1 < r2.length; j++) {
          var i = r2[j], p0 = pts[i], p1 = pts[r2[j + 1]]; if (!p0 || !p1) continue;
          var v = (vOf(i) + vOf(r2[j + 1])) / 2, t = 0, n = 0;
          for (var q = -2; q <= 2; q++) if (r2[j + q] != null) { t += vOf(r2[j + q]); n++; }
          var seg = 'x1="' + X(p0[0]) + '" y1="' + Y(p0[1]) + '" x2="' + X(p1[0]) + '" y2="' + Y(p1[1]) + '"', heat = 'color-mix(in oklab, var(--heat-pos) ' + Math.round(v * 100) + '%, ';
          if (prop) { var pc = propCol(ov, rows[i]), pw = el ? 8.5 : 3; outl += '<line class="topo-tube" ' + seg + ' style="stroke:' + (el ? col : 'var(--muted)') + ';stroke-width:' + (pw + (el ? 3 : 1.2)).toFixed(1) + '"/>'; fill += '<line class="topo-tube" ' + seg + ' style="stroke:' + pc + ';stroke-width:' + pw + '"/>'; if (el) last = [p0, p1, pw]; }
          else if (el) { var w = 4 + 10 * t / n; outl += '<line class="topo-tube" ' + seg + ' style="stroke:' + col + ';stroke-width:' + (w + 3).toFixed(1) + '"/>'; fill += '<line class="topo-tube" ' + seg + ' style="stroke:' + heat + 'var(--surface));stroke-width:' + w.toFixed(1) + '"/>'; last = [p0, p1, w]; }
          else if (v > 0.02) fill += '<line class="topo-tube" ' + seg + ' style="stroke:' + heat + 'var(--muted));stroke-width:' + (1.5 + 3.5 * v).toFixed(1) + '"/>';
        }
        /* a strand ends in an arrowhead */
        if (k === 'strand' && last) {
          var dx = last[1][0] - last[0][0], dy = last[1][1] - last[0][1], dl = Math.hypot(dx, dy) || 1, ux = dx / dl * S, uy = -dy / dl * S, ex = +X(last[1][0]), ey = +Y(last[1][1]), hw = last[2] / 2 + 5, nx = -uy / S, ny = ux / S;
          fill += '<path d="M' + (ex + ux * 3.2).toFixed(1) + ',' + (ey + uy * 3.2).toFixed(1) + 'L' + (ex + nx * hw).toFixed(1) + ',' + (ey + ny * hw).toFixed(1) + 'L' + (ex - nx * hw).toFixed(1) + ',' + (ey - ny * hw).toFixed(1) + 'Z" style="fill:var(--ss-strand)"/>';
        }
      });
      h += outl + fill;
    }
    shapes.forEach(function (sh) {
      var k = sh.k;
      if (ov && (k === 'gap' || !sh.res.length)) return;
      if (k === 'gap' || !sh.res.length) { h += '<path class="topo-el topo-coil' + (k === 'gap' ? ' topo-gap' : '') + '" d="' + line(sh.P) + '"/>'; return; }
      var a = Math.min.apply(null, sh.res), b = Math.max.apply(null, sh.res), on = sel && sh.res.some(function (i) { return i >= sel[0] && i <= sel[1]; });
      if (ov && k === 'coil') return;
      h += '<path class="topo-el topo-' + k + (ov ? ' topo-hit' : '') + (on ? ' on' : '') + '" d="' + (k === 'coil' ? curve(sh.P) : line(sh.P)) + '"' + (k === 'strand' && !ov ? ' marker-end="url(#topo-arrow)"' : '') + (k !== 'coil' ? ' data-res="' + a + '-' + b + '" tabindex="0" role="button" aria-label="Select residues ' + esc((rows[a] || {}).resSeq || '') + ' to ' + esc((rows[b] || {}).resSeq || '') + '"' : '') + '><title>' + (k === 'coil' ? 'Loop' : k === 'helix' ? 'Helix' : 'Strand') + ' ' + esc((rows[a] || {}).resSeq || '') + '–' + esc((rows[b] || {}).resSeq || '') + '</title></path>';
    });
    if (sel) pts.forEach(function (q, i) { if (q && i >= sel[0] && i <= sel[1]) h += '<circle class="topo-sel" cx="' + X(q[0]) + '" cy="' + Y(q[1]) + '" r="3"/>'; });
    return h + '</svg>';
  }

  function seqSvgs(rows, tracks, sel) {
    var N = 80, CW = 11, LW = 112, out = [];
    for (var b0 = 0; b0 < rows.length; b0 += N) {
      var blk = rows.slice(b0, b0 + N), y = 0, h = '';
      h += blk.map(function (r, j) { var i = b0 + j; return (+r.resSeq % 10 === 0 ? '<text class="seq-num" x="' + (LW + j * CW + CW / 2) + '" y="10" text-anchor="middle">' + esc(r.resSeq) + '</text>' : ''); }).join('');
      y = 14;
      h += '<text class="seq-lab" x="' + (LW - 8) + '" y="' + (y + 12) + '" text-anchor="end">Sequence</text>' + blk.map(function (r, j) {
        var d = r.DSSP, k = isHelix(d) ? 'helix' : isStrand(d) ? 'strand' : 'coil';
        return '<rect class="seq-ss seq-' + k + '" x="' + (LW + j * CW) + '" y="' + y + '" width="' + (CW - 1) + '" height="16" rx="2"/><text class="seq-aa seq-aa-' + k + '" x="' + (LW + j * CW + CW / 2 - 0.5) + '" y="' + (y + 12) + '" text-anchor="middle">' + (AA1[r.resName] || 'X') + '</text>';
      }).join('');
      y += 22;
      tracks.forEach(function (t) {
        h += '<text class="seq-lab" x="' + (LW - 8) + '" y="' + (y + 8) + '" text-anchor="end">' + t[0] + '</text>' + blk.map(function (r, j) {
          var v = trackVal(r, t[1]);
          return '<rect class="seq-bg" x="' + (LW + j * CW) + '" y="' + y + '" width="' + (CW - 1) + '" height="9"/>' + (v > 0.005 ? '<rect class="seq-v" x="' + (LW + j * CW) + '" y="' + y + '" width="' + (CW - 1) + '" height="9" fill-opacity="' + v.toFixed(2) + '"/>' : '');
        }).join('');
        y += 10;
      });
      if (sel) blk.forEach(function (r, j) { var i = b0 + j; if (i >= sel[0] && i <= sel[1]) h += '<rect class="seq-selbox" x="' + (LW + j * CW - 0.5) + '" y="13" width="' + CW + '" height="' + (y - 12) + '"/>'; });
      h += blk.map(function (r, j) { return '<rect class="seq-hit" data-i="' + (b0 + j) + '" x="' + (LW + j * CW) + '" y="0" width="' + CW + '" height="' + y + '"><title>' + esc(r.resName + ' ' + r.resSeq) + '</title></rect>'; }).join('');
      var W = LW + blk.length * CW + 8;
      out.push('<div class="seq-block"><p class="small muted">Residues ' + esc(blk[0].resSeq) + '–' + esc(blk[blk.length - 1].resSeq) + '</p><div class="scroll"><svg class="seqv" viewBox="0 0 ' + W + ' ' + (y + 2) + '" width="' + W + '" height="' + (y + 2) + '" role="img" aria-label="Contacts along residues ' + esc(blk[0].resSeq) + ' to ' + esc(blk[blk.length - 1].resSeq) + '">' + h + '</svg></div></div>');
    }
    return out.join('');
  }

  /* ---------- snake plot and top view, MemProtMD's own, their look inspired by GPCRdb's snake plots ----------
     Both are drawn from the per-residue table: DSSP code, average position (x, y, and z from the bilayer
     centre) and contacts. Transmembrane helices and strands are runs of one kind of secondary structure that
     cross the hydrophobic core. */
  var SN_R = 7, SN_RS = 10, SN_ZS = 7.2, SN_MAXLOOP = 34, SN_KEEP = 9;
  function snZ(r) { var z = parseFloat(r.z); return isFinite(z) ? z : NaN; }
  /* Membrane elements, judged against the local bilayer (its centre and thickness next to the protein):
     - a transmembrane helix crosses the core, reaching at least 6 Å either side of the centre and spanning 18 Å or more;
     - a half helix (re-entrant or pore helix) dips from one surface into the core and stops, reaching within 6 Å of the
       centre and spanning 8 Å or more without crossing;
     - a transmembrane strand crosses the middle and spans 12 Å or more.
     Helices broken by a kink or a short unwound stretch inside the membrane count as one, if both pieces run the same way. */
  function tmSpans(rows, th) {
    var am = th && th.annular_mid != null && th.bulk_mid != null ? +th.annular_mid - +th.bulk_mid : 0, ah = th && th.annular_thickness ? +th.annular_thickness / 2 : 20;
    function Z(i) { return snZ(rows[i]) - am; }
    var runs = [], cur = null;
    rows.forEach(function (r, i) {
      var k = isHelix(r.DSSP) ? 'H' : isStrand(r.DSSP) ? 'E' : '';
      if (k && cur && cur.k === k && i === cur.b + 1) cur.b = i;
      else if (k) runs.push(cur = { k: k, a: i, b: i }); else cur = null;
    });
    function dir(r) { var d = Z(r.b) - Z(r.a); return Math.abs(d) < 2 ? 0 : d > 0 ? 1 : -1; }
    for (var i = runs.length - 1; i > 0; i--) {
      var p = runs[i - 1], q = runs[i], dp = dir(p), dq = dir(q), za = Math.abs(Z(p.b)), zb = Math.abs(Z(q.a));
      var gap = q.a - p.b - 1, ok = gap <= 3 ? za < ah + 6 && zb < ah + 6 : gap <= 5 && za < 12 && zb < 12;
      if (p.k === q.k && ok && (!dp || !dq || dp === dq)) { p.b = q.b; runs.splice(i, 1); }
    }
    var tm = [], nT = 0, nH = 0;
    runs.forEach(function (s) {
      var n = s.b - s.a + 1; if (n < (s.k === 'H' ? 7 : 5)) return;
      var zs = [], j; for (j = s.a; j <= s.b; j++) { var z = Z(j); if (isFinite(z)) zs.push(z); }
      if (!zs.length) return;
      var lo = Math.min.apply(null, zs), hi = Math.max.apply(null, zs);
      /* trimmed to the membrane and its head groups */
      var a = s.a, b = s.b;
      while (a < b && !(Math.abs(Z(a)) <= ah + 8)) a++;
      while (b > a && !(Math.abs(Z(b)) <= ah + 8)) b--;
      var half = false;
      if (s.k === 'H') {
        var core = Math.min(Math.abs(lo), Math.abs(hi)) <= 6 || lo * hi < 0, sunk = Math.max(Math.abs(Z(a)), Math.abs(Z(b))) <= ah + 8;
        if (lo <= -6 && hi >= 6 && hi - lo >= 18) half = false;
        else if (core && hi - lo >= 15) half = false;          /* a short TM helix: into the core from one side, over 15 Å or more */
        else if (core && Math.max(Math.abs(lo), Math.abs(hi)) >= 8 && hi - lo >= 8 && sunk) half = true;
        else return;
      } else if (lo > 4 || hi < -4 || hi - lo < 12) return;
      tm.push({ k: s.k, a: a, b: b, half: half, za: Z(a), zb: Z(b) });
    });
    /* half helices only in helical proteins (in a β-barrel, a helix in the membrane is part of a plug) */
    if (!tm.some(function (t) { return t.k === 'H' && !t.half; })) tm = tm.filter(function (t) { return !t.half; });
    tm.forEach(function (t) {
      t.lbl = t.half ? 'HH' + (++nH) : (t.k === 'H' ? 'TM' : '\u03b2') + (++nT);
      /* the side the chain comes in from and leaves to: across for a TM element, back out the same way for a half helix */
      if (t.half) { t.entry = t.exit = Math.abs(t.za) >= Math.abs(t.zb) ? (t.za > 0 ? 1 : -1) : (t.zb > 0 ? 1 : -1); }
      else { t.entry = t.za >= t.zb ? 1 : -1; t.exit = -t.entry; }
    });
    return tm;
  }
  function resFill(r, ov) {
    if (!ov) return isHelix(r.DSSP) ? ['var(--ss-helix)', 1] : isStrand(r.DSSP) ? ['var(--ss-strand)', 1] : ['var(--surface)', 0];
    if (PROPS[ov]) return [propCol(ov, r), Math.abs(PROPS[ov].of(r) - 0.5) > 0.36 ? 1 : 0];
    var v = Math.min(1, Math.max(0, parseFloat(r[ov]) || 0)), t = v;
    return v < 0.005 ? ['var(--surface)', 0] : ['color-mix(in oklab, var(--heat-pos) ' + Math.round(t * 100) + '%, var(--surface))', t > 0.62 ? 1 : 0];
  }
  function resDot(r, i, x, y, ov, sel, extra, rad) {
    var R = rad || SN_R, f = resFill(r, ov), on = sel && i >= sel[0] && i <= sel[1], n = parseInt(r.resSeq, 10), ten = n % 10 === 0;
    return '<g class="sn-r' + (on ? ' on' : '') + (ten ? ' ten' : '') + (extra || '') + '" data-res="' + i + '-' + i + '" tabindex="0" aria-label="' + esc(r.resName + ' ' + r.resSeq) + '"><circle cx="' + x.toFixed(1) + '" cy="' + y.toFixed(1) + '" r="' + R + '" style="fill:' + f[0] + '"/>' +
      '<text x="' + x.toFixed(1) + '" y="' + (y + R * 0.41).toFixed(1) + '" text-anchor="middle"' + (R > SN_R ? ' style="font-size:' + (R * 1.2).toFixed(1) + 'px"' : '') + (f[1] ? ' class="on-dark"' : '') + '>' + (AA1[r.resName] || 'X') + '</text>' +
      (ten ? '<text class="sn-num" x="' + (x + R + 1.5).toFixed(1) + '" y="' + (y - R + 1).toFixed(1) + '">' + n + '</text>' : '') + '</g>';
  }
  /* the detail card for one residue: what it is, where it sits, and every contact share */
  /* the sequence view's rows for one residue: each lipid bead in the upper and lower leaflet side by side, then water, ions and flip-flops */
  function seqCard(r, tracks) {
    var by = {}; tracks.forEach(function (t) { by[t[0]] = Math.round(100 * trackVal(r, t[1])); });
    var h = '<table class="rc-beads"><tr><th></th><th>Upper</th><th>Lower</th></tr>';
    SEQ_BEADS.forEach(function (b) { var n = b.replace('_', ' ').toLowerCase(), u = by['Upper ' + n], l = by['Lower ' + n]; if (u == null && l == null) return; h += '<tr><td>' + n.charAt(0).toUpperCase() + n.slice(1) + '</td><td>' + (u == null ? '–' : u + '%') + '</td><td>' + (l == null ? '–' : l + '%') + '</td></tr>'; });
    h += '</table>';
    var other = ['Water', 'Ions', 'Flip-flops'].filter(function (k) { return by[k] != null; });
    if (other.length) h += '<p class="rc-other">' + other.map(function (k) { return k + ' ' + by[k] + '%'; }).join(' · ') + '</p>';
    return h;
  }
  function resCard(r, tm, near) {
    var i = r._i, t = null; tm.forEach(function (s) { if (i >= s.a && i <= s.b) t = s.half ? 'half helix ' + s.lbl.slice(2) : s.lbl; });
    var ss = isHelix(r.DSSP) ? 'Helix' : isStrand(r.DSSP) ? 'Strand' : 'Loop', z = snZ(r);
    var h = '<b>' + esc(r.resName) + ' ' + esc(r.resSeq) + '</b> <span class="muted">' + ss + (t ? ' · ' + t : '') + (isFinite(z) ? ' · ' + (z > 0 ? '+' : '') + z.toFixed(1) + ' Å' : '') + '</span>';
    if (near) h += '<p class="rc-other">Closeness in the starting snapshot: full within 4 Å of lipid or 3 Å of water</p>';
    h += CONTACT_OV.map(function (o) {
      var v = Math.round(100 * Math.min(1, Math.max(0, parseFloat(r[o[1]]) || 0)));
      return '<div class="rc-row"><span>' + o[0] + '</span><i><b style="width:' + v + '%"></b></i><span>' + (near ? '' : v + '%') + '</span></div>';
    }).join('');
    return h;
  }
  /* for strands: which residues face out of the barrel, into the lipids */
  function facingOut(rows, tm) {
    var xs = [], ys = [];
    tm.forEach(function (t) { if (t.k !== 'E') return; for (var i = t.a; i <= t.b; i++) { xs.push(+rows[i].x); ys.push(+rows[i].y); } });
    if (!xs.length) return {};
    var cx = xs.reduce(function (a, b) { return a + b; }, 0) / xs.length, cy = ys.reduce(function (a, b) { return a + b; }, 0) / ys.length, out = {};
    function rad(i) { var r = rows[i]; return r ? Math.hypot(+r.x - cx, +r.y - cy) : NaN; }
    tm.forEach(function (t) {
      if (t.k !== 'E') return;
      for (var i = t.a; i <= t.b; i++) {
        var n = [rad(i - 1), rad(i + 1)].filter(function (v, j) { return isFinite(v) && (j ? i + 1 <= t.b : i - 1 >= t.a); });
        out[i] = n.length ? rad(i) > n.reduce(function (a, b) { return a + b; }, 0) / n.length : false;
      }
    });
    return out;
  }
  /* zoom and pan for a plot in a scrolling box: buttons, ctrl/pinch wheel, two-finger pinch, drag to pan */
  function zoomBox(box, st) {
    var svg = box && box.querySelector('svg'); if (!svg) return;
    var bw = +svg.getAttribute('width'), bh = +svg.getAttribute('height'); if (!bw || !bh) return;
    var ctl = document.createElement('div'); ctl.className = 'zoom-ctl';
    ctl.innerHTML = '<button type="button" data-z="out" aria-label="Zoom out">\u2212</button><button type="button" data-z="fit" aria-label="Fit to width">Fit</button><button type="button" data-z="in" aria-label="Zoom in">+</button>';
    box.parentNode.insertBefore(ctl, box);
    box.classList.add('zoomable');
    function fit() { return Math.min(1, (box.clientWidth - 18) / bw); }
    if (st.z == null) st.z = fit();
    box.style.maxHeight = Math.max(260, Math.min(bh * st.z + 24, innerHeight * 0.8)) + 'px';
    function set(z, cx, cy) {
      z = Math.max(Math.min(fit(), 0.3), Math.min(4, z));
      var r = box.getBoundingClientRect(); cx = cx == null ? box.clientWidth / 2 : cx - r.left; cy = cy == null ? box.clientHeight / 2 : cy - r.top;
      var fx = (box.scrollLeft + cx) / (bw * st.z), fy = (box.scrollTop + cy) / (bh * st.z);
      st.z = z; svg.setAttribute('width', Math.round(bw * z)); svg.setAttribute('height', Math.round(bh * z));
      box.scrollLeft = fx * bw * z - cx; box.scrollTop = fy * bh * z - cy;
    }
    svg.setAttribute('width', Math.round(bw * st.z)); svg.setAttribute('height', Math.round(bh * st.z));
    if (st.x != null) { box.scrollLeft = st.x; box.scrollTop = st.y; }
    box.addEventListener('scroll', function () { st.x = box.scrollLeft; st.y = box.scrollTop; }, { passive: true });
    ctl.addEventListener('click', function (e) { var b = e.target.closest('[data-z]'); if (!b) return; var k = b.getAttribute('data-z'); set(k === 'in' ? st.z * 1.25 : k === 'out' ? st.z / 1.25 : fit()); });
    box.addEventListener('wheel', function (e) { if (!e.ctrlKey && !e.metaKey) return; e.preventDefault(); set(st.z * Math.exp(-e.deltaY * 0.01), e.clientX, e.clientY); }, { passive: false });
    var pts = {}, drag = null, pinch = null, moved = false;
    box.addEventListener('pointerdown', function (e) {
      pts[e.pointerId] = [e.clientX, e.clientY];
      var k = Object.keys(pts);
      if (k.length === 2) { var a = pts[k[0]], b = pts[k[1]]; pinch = { d: Math.hypot(a[0] - b[0], a[1] - b[1]), z: st.z }; drag = null; }
      else if (e.pointerType === 'mouse' && e.button === 0) { drag = { x: e.clientX, y: e.clientY, l: box.scrollLeft, t: box.scrollTop }; moved = false; }
    });
    box.addEventListener('pointermove', function (e) {
      if (!pts[e.pointerId]) return; pts[e.pointerId] = [e.clientX, e.clientY];
      var k = Object.keys(pts);
      if (pinch && k.length === 2) { var a = pts[k[0]], b = pts[k[1]]; set(pinch.z * Math.hypot(a[0] - b[0], a[1] - b[1]) / pinch.d, (a[0] + b[0]) / 2, (a[1] + b[1]) / 2); e.preventDefault(); return; }
      if (drag) { var dx = e.clientX - drag.x, dy = e.clientY - drag.y; if (!moved && Math.hypot(dx, dy) > 4) { moved = true; box.classList.add('panning'); } if (moved) { box.scrollLeft = drag.l - dx; box.scrollTop = drag.t - dy; } }
    });
    function up(e) { delete pts[e.pointerId]; if (Object.keys(pts).length < 2) pinch = null; drag = null; box.classList.remove('panning'); }
    box.addEventListener('pointerup', up); box.addEventListener('pointercancel', up); box.addEventListener('pointerleave', up);
    box.addEventListener('click', function (e) { if (moved) { e.stopPropagation(); e.preventDefault(); moved = false; } }, true);
  }
  function snakeSvg(rows, th, ov, sel) {
    var tm = tmSpans(rows, th);
    if (!tm.length) return '';
    var half = th && th.bulk_thickness ? +th.bulk_thickness / 2 : 20, P = [], out = facingOut(rows, tm), x = 40, NW = 76, labels = [];
    function Yz(z) { return -z * SN_ZS; }
    /* transmembrane columns */
    tm.forEach(function (t, n) {
      var idx = [], k, zs = [];
      for (k = t.a; k <= t.b; k++) { idx.push(k); zs.push(snZ(rows[k])); }
      /* a straight run through the membrane: the fitted depth, never flatter than the helix or strand allows */
      var m = idx.length, mk = (m - 1) / 2, mz = 0, sxx = 0, sxz = 0, c = 0;
      zs.forEach(function (z) { if (isFinite(z)) { mz += z; c++; } }); mz = c ? mz / c : 0;
      zs.forEach(function (z, j) { if (isFinite(z)) { sxx += (j - mk) * (j - mk); sxz += (j - mk) * (z - mz); } });
      var b = sxx ? sxz / sxx : 0, minb = t.k === 'H' ? 1.05 : 2.6;
      if (Math.abs(b) < minb) b = (b < 0 ? -1 : 1) * minb;
      t.dir = b > 0 ? 1 : -1;
      var w = t.k === 'H' ? NW : 36, cx = x + w / 2;
      idx.forEach(function (i, j) {
        var px = t.k === 'H' ? cx + (((j * 100) % 360) / 360 - 0.5) * NW : cx + (out[i] ? 10 : -10);
        P[i] = [px, Yz(mz + b * (j - mk))];
      });
      labels.push([cx, t]);
      /* room for a loop that climbs out of the core beside a half helix */
      var nx = tm[n + 1], leg = (t.half && Math.abs(t.zb) < Math.abs(t.za)) || (nx && nx.half && Math.abs(nx.za) < Math.abs(nx.zb));
      x += w + (n < tm.length - 1 ? 46 + (leg ? 2 * SN_RS + 14 : 0) : 0);
      t.cx = cx;
    });
    var W = x + 40;
    /* loops between them, as arcs on the side the chain leaves the membrane */
    var gaps = [], gapAt = null;
    function place(list, A, B, up, ea, eb) {
      var n = list.length; if (!n) return;
      /* out from the last residue to the surface on the loop's side, over in an arc, and in to the next element */
      var base = up ? Math.min(A[1], B[1]) : Math.max(A[1], B[1]), l1 = Math.abs(A[1] - base), l2 = Math.abs(B[1] - base);
      /* a long way out runs alongside the element, clear of its residues */
      var ax = l1 > 3 * SN_RS && ea != null ? ea : A[0], bx = l2 > 3 * SN_RS && eb != null ? eb : B[0];
      var a = Math.max(12, Math.abs(bx - ax) / 2), L = (n + 1) * (2 * SN_RS + 2);
      l1 += Math.abs(ax - A[0]); l2 += Math.abs(bx - B[0]);
      var La = Math.max(L - l1 - l2, Math.PI * a);
      var bb = Math.sqrt(Math.max(0, 2 * Math.pow(La / Math.PI, 2) - a * a)); bb = Math.max(16, Math.min(bb, 240));
      var mx = (ax + bx) / 2, sx = ax < bx ? 1 : -1, K = 400, pts = [], cum = [0], q;
      pts.push(A.slice()); for (q = 0; q <= 40; q++) pts.push([ax, A[1] + (base - A[1]) * q / 40]);
      for (q = 1; q <= K; q++) { var t = Math.PI * (1 - q / K); pts.push([mx + sx * a * Math.cos(t), base + (up ? -1 : 1) * bb * Math.sin(t)]); }
      for (q = 1; q <= 40; q++) pts.push([bx, base + (B[1] - base) * q / 40]); pts.push(B.slice());
      for (q = 1; q < pts.length; q++) cum.push(cum[q - 1] + Math.hypot(pts[q][0] - pts[q - 1][0], pts[q][1] - pts[q - 1][1]));
      K = pts.length - 1;
      var tot = cum[K], q2 = 0;
      list.forEach(function (i, j) {
        var want = tot * (j + 1) / (n + 1); while (q2 < K && cum[q2] < want) q2++;
        if (i != null) P[i] = pts[q2].slice(); else gapAt = [pts[q2].slice(), up];
      });
    }
    function shorten(a, b) {   /* residues a..b, with the middle of a long loop left out */
      var l = []; for (var i = a; i <= b; i++) l.push(i);
      if (l.length > SN_MAXLOOP) { var gone = l.length - 2 * SN_KEEP; l = l.slice(0, SN_KEEP).concat([null], l.slice(-SN_KEEP)); gaps.push([l, gone]); }
      return l;
    }
    for (var n = 0; n < tm.length - 1; n++) {
      var A = P[tm[n].b], B = P[tm[n + 1].a], l = shorten(tm[n].b + 1, tm[n + 1].a - 1);
      var ex = tm[n].exit, en = tm[n + 1].entry, zA = tm[n].zb, zB = tm[n + 1].za;
      var wa = tm[n].k === 'H' ? NW : 36, wb = tm[n + 1].k === 'H' ? NW : 36;
      gapAt = null; place(l, A, B, ex === en ? ex > 0 : (Math.abs(zA) >= Math.abs(zB) ? zA : zB) > 0, tm[n].cx + wa / 2 + SN_RS + 14, tm[n + 1].cx - wb / 2 - SN_RS - 14);
      if (gaps.length && gaps[gaps.length - 1][0] === l) gaps[gaps.length - 1].push(gapAt);
    }
    /* the two ends, as tails leading away from the membrane */
    function tail(from, to, at, sign, up) {
      var l = []; for (var i = from; i !== to + sign; i += sign) l.push(i);
      var gone = 0; if (l.length > 14) { gone = l.length - 12; l = l.slice(0, 12); }
      var A = P[at];
      l.forEach(function (i, j) { P[i] = [A[0] + sign * ((j % 2 ? 11 : 0) + 6), A[1] + (up ? -1 : 1) * (j + 1) * (2 * SN_RS + 1)]; });
      return gone ? [l[l.length - 1], gone, up] : null;
    }
    var nt = tm[0].a > 0 ? tail(tm[0].a - 1, 0, tm[0].a, -1, tm[0].entry > 0) : null, ctl = tm[tm.length - 1].b < rows.length - 1 ? tail(tm[tm.length - 1].b + 1, rows.length - 1, tm[tm.length - 1].b, 1, tm[tm.length - 1].exit > 0) : null;
    /* bounds */
    var x0 = 1e9, x1 = -1e9, y0 = 1e9, y1 = -1e9;
    P.forEach(function (p) { if (p) { x0 = Math.min(x0, p[0]); x1 = Math.max(x1, p[0]); y0 = Math.min(y0, p[1]); y1 = Math.max(y1, p[1]); } });
    /* the bilayer: bulk thickness away from the protein, thinning (or thickening) to its annular thickness next to it */
    var am = th && th.annular_mid != null && th.bulk_mid != null ? +th.annular_mid - +th.bulk_mid : 0, ah = th && th.annular_thickness ? +th.annular_thickness / 2 : half;
    var last = tm[tm.length - 1], pL = tm[0].cx - (tm[0].k === 'H' ? NW : 36) / 2 - 22, pR = last.cx + (last.k === 'H' ? NW : 36) / 2 + 46;
    var top = Math.max(half, am + ah), bot = Math.min(-half, am - ah);
    y0 = Math.min(y0, Yz(top)) - 34; y1 = Math.max(y1, Yz(bot)) + 26; x0 = Math.min(x0, 0, pL - 120) - 20; x1 = Math.max(x1, W, pR + 110) + 20;
    function edge(zb, za) {
      var b = Yz(zb).toFixed(1), a = Yz(za).toFixed(1);
      return x0 + ',' + b + ' L' + (pL - 40) + ',' + b + ' C' + (pL - 18) + ',' + b + ' ' + (pL - 22) + ',' + a + ' ' + pL + ',' + a + ' L' + pR + ',' + a + ' C' + (pR + 22) + ',' + a + ' ' + (pR + 18) + ',' + b + ' ' + (pR + 40) + ',' + b + ' L' + x1 + ',' + b;
    }
    function edgeBack(zb, za) {
      var b = Yz(zb).toFixed(1), a = Yz(za).toFixed(1);
      return x1 + ',' + b + ' L' + (pR + 40) + ',' + b + ' C' + (pR + 18) + ',' + b + ' ' + (pR + 22) + ',' + a + ' ' + pR + ',' + a + ' L' + pL + ',' + a + ' C' + (pL - 22) + ',' + a + ' ' + (pL - 18) + ',' + b + ' ' + (pL - 40) + ',' + b + ' L' + x0 + ',' + b;
    }
    var ax = x0 + 22, bulkT = 2 * half, annT = 2 * ah;
    var h = '<path class="sn-band" d="M' + edge(half, am + ah) + ' L' + edgeBack(-half, am - ah) + ' Z"/>' +
      '<path class="sn-plane" d="M' + edge(half, am + ah) + '"/><path class="sn-plane" d="M' + edge(-half, am - ah) + '"/>' +
      '<text class="sn-side" x="' + (x0 + 6) + '" y="' + (Yz(half) - 6) + '">Upper leaflet</text><text class="sn-side" x="' + (x0 + 6) + '" y="' + (Yz(-half) + 14) + '">Lower leaflet</text>' +
      '<g class="sn-dim"><line x1="' + ax + '" x2="' + ax + '" y1="' + (Yz(half) + 3) + '" y2="' + (Yz(-half) - 3) + '"/><path d="M' + (ax - 3.5) + ',' + (Yz(half) + 8) + ' L' + ax + ',' + (Yz(half) + 2) + ' L' + (ax + 3.5) + ',' + (Yz(half) + 8) + ' M' + (ax - 3.5) + ',' + (Yz(-half) - 8) + ' L' + ax + ',' + (Yz(-half) - 2) + ' L' + (ax + 3.5) + ',' + (Yz(-half) - 8) + '"/>' +
      '<text x="' + (ax + 7) + '" y="' + (Yz(0) - 2) + '">' + bulkT.toFixed(1) + ' \u00c5</text><text class="sub" x="' + (ax + 7) + '" y="' + (Yz(0) + 10) + '">bulk</text></g>';
    if (th && th.snapshot) h += '<text class="sn-side" x="' + (x0 + 6) + '" y="__CY__">Bilayer ' + bulkT.toFixed(1) + ' \u00c5 thick in the starting snapshot, before the lipids relax</text>';
    else if (th && th.annular_thickness) {
      var d = annT - bulkT, bx = pR - 10;
      h += '<g class="sn-dim"><line x1="' + bx + '" x2="' + bx + '" y1="' + (Yz(am + ah) + 3) + '" y2="' + (Yz(am - ah) - 3) + '"/><path d="M' + (bx - 3.5) + ',' + (Yz(am + ah) + 8) + ' L' + bx + ',' + (Yz(am + ah) + 2) + ' L' + (bx + 3.5) + ',' + (Yz(am + ah) + 8) + ' M' + (bx - 3.5) + ',' + (Yz(am - ah) - 8) + ' L' + bx + ',' + (Yz(am - ah) - 2) + ' L' + (bx + 3.5) + ',' + (Yz(am - ah) - 8) + '"/>' +
        '<text x="' + (bx + 7) + '" y="' + (Yz(am) - 8) + '">' + annT.toFixed(1) + ' \u00c5</text><text class="sub" x="' + (bx + 7) + '" y="' + (Yz(am) + 4) + '">at protein</text><text class="sub" x="' + (bx + 7) + '" y="' + (Yz(am) + 16) + '">' + (d >= 0 ? '+' : '\u2212') + Math.abs(d).toFixed(1) + ' \u00c5</text></g>';
      h += '<text class="sn-side" x="' + (x0 + 6) + '" y="__CY__">Bilayer ' + bulkT.toFixed(1) + ' \u00c5 thick in bulk, ' + annT.toFixed(1) + ' \u00c5 next to the protein (' + (d >= 0 ? '+' : '\u2212') + Math.abs(d).toFixed(1) + ' \u00c5 from bulk)</text>';
    }
    /* backbone trace, broken where residues are left out */
    var inH = []; tm.forEach(function (t) { if (t.k === 'H') for (var k = t.a; k < t.b; k++) inH[k] = 1; });
    var d = '', pen = false;
    rows.forEach(function (r, i) {
      if (!P[i]) { pen = false; return; }
      var xy = P[i][0].toFixed(1) + ',' + P[i][1].toFixed(1);
      d += (pen && !inH[i - 1] ? 'L' : 'M') + xy; pen = true;
    });
    h += '<path class="sn-trace" d="' + d + '"/>';
    gaps.forEach(function (g) {
      var l = g[0], a = P[l[SN_KEEP - 1]], b = P[l[SN_KEEP + 1]], at = g[2]; if (!a || !b) return;
      var tx = at ? at[0][0] : (a[0] + b[0]) / 2, ty = at ? at[0][1] + (at[1] ? -SN_RS - 6 : SN_RS + 14) : (a[1] + b[1]) / 2;
      h += '<line class="sn-gap" x1="' + a[0] + '" y1="' + a[1] + '" x2="' + b[0] + '" y2="' + b[1] + '"/><text class="sn-gapt" x="' + tx.toFixed(1) + '" y="' + ty.toFixed(1) + '" text-anchor="middle">' + g[1] + ' more</text>';
      if (at) { y0 = Math.min(y0, ty - 12); y1 = Math.max(y1, ty + 4); }
    });
    [nt, ctl].forEach(function (g, j) { if (!g) return; var p = P[g[0]]; h += '<text class="sn-gapt" x="' + p[0] + '" y="' + (p[1] + (g[2] ? -14 : 20)) + '" text-anchor="middle">' + g[1] + ' more</text>'; });
    var ly = y0 + 4; y0 -= 14;
    labels.forEach(function (l, j) {
      var t = l[1];
      h += '<line class="sn-guide" x1="' + l[0] + '" x2="' + l[0] + '" y1="' + (ly + 4) + '" y2="' + Yz(half) + '"/><text class="sn-tm' + (t.half ? ' half' : '') + '" x="' + l[0] + '" y="' + ly + '" text-anchor="middle">' + t.lbl + '</text>';
    });
    var ends = [['N', 0], ['C', rows.length - 1]];
    ends.forEach(function (e) { var p = P[e[1]]; if (p) h += '<text class="sn-end" x="' + (p[0] - 14) + '" y="' + (p[1] + 4) + '" text-anchor="end">' + e[0] + '</text>'; });
    rows.forEach(function (r, i) { if (P[i]) h += resDot(r, i, P[i][0], P[i][1], ov, sel, out[i] ? ' out' : '', SN_RS); });
    if (h.indexOf('__CY__') > 0) { h = h.replace('__CY__', (y1 + 2).toFixed(1)); y1 += 12; }
    var VW = x1 - x0, VH = y1 - y0;
    h = h.replace(/__X0__/g, x0).replace(/__W__/g, VW);
    return '<svg class="snake" viewBox="' + x0 + ' ' + y0 + ' ' + VW + ' ' + VH + '" width="' + Math.round(VW) + '" height="' + Math.round(VH) + '" role="img" aria-label="Snake plot of the chain">' + h + '</svg>';
  }
  /* top view, from the upper leaflet: each helix as a helical wheel where the helix sits, turned to the way its
     residues face in the simulation; strands at their own positions */
  function wheelSvg(rows, ov, sel, th) {
    var tm = tmSpans(rows, th), hel = [], P = {}, cs = [];
    tm.forEach(function (t, n) {
      var idx = [], zc = t.k === 'H' ? 22 : 8; for (var i = t.a; i <= t.b; i++) if (Math.abs(snZ(rows[i])) <= zc && isFinite(+rows[i].x)) idx.push(i);
      if (!idx.length) return;
      var cx = 0, cy = 0; idx.forEach(function (i) { cx += +rows[i].x; cy += +rows[i].y; }); cx /= idx.length; cy /= idx.length;
      t.c = [cx, cy]; t.n = n + 1; t.idx = idx; cs.push(t);
    });
    if (!cs.length) return '';
    /* scale: neighbouring helices just clear of each other */
    /* scale from the typical spacing between neighbouring helices, then nudge apart any wheels that would still
       overlap (short or half helices can sit very close), keeping the arrangement */
    var HX = cs.filter(function (t) { return t.k === 'H'; }), nn = HX.map(function (a) { var m = 1e9; HX.forEach(function (b) { if (b !== a) m = Math.min(m, Math.hypot(a.c[0] - b.c[0], a.c[1] - b.c[1])); }); return m; }).filter(function (m) { return m < 1e9; }).sort(function (a, b) { return a - b; });
    var med = nn.length ? nn[Math.floor(nn.length / 2)] : 0;
    var S = med ? Math.max(3, Math.min(16, 124 / med)) : 9.5, R0 = 50, DMIN = 2 * (R0 + SN_R + 3) + 8;
    HX.forEach(function (t) { t.p = [t.c[0] * S, -t.c[1] * S]; });
    for (var it = 0; it < 400; it++) {
      var moved = false;
      HX.forEach(function (a, i) { HX.forEach(function (b, j) {
        if (j <= i) return; var dx = b.p[0] - a.p[0], dy = b.p[1] - a.p[1], d = Math.hypot(dx, dy);
        if (d >= DMIN) return; if (d < 0.01) { dx = 1; dy = 0; d = 1; }
        var m = (DMIN - d) / 2 + 0.5; a.p[0] -= dx / d * m; a.p[1] -= dy / d * m; b.p[0] += dx / d * m; b.p[1] += dy / d * m; moved = true;
      }); });
      if (!moved) break;
    }
    var h = '', x0 = 1e9, x1 = -1e9, y0 = 1e9, y1 = -1e9;
    function put(i, X, Y) { P[i] = [X, Y]; x0 = Math.min(x0, X); x1 = Math.max(x1, X); y0 = Math.min(y0, Y); y1 = Math.max(y1, Y); }
    cs.forEach(function (t) {
      var CX = t.p ? t.p[0] : t.c[0] * S, CY = t.p ? t.p[1] : -t.c[1] * S;
      if (t.k === 'E') { t.idx.forEach(function (i) { put(i, +rows[i].x * S, -rows[i].y * S); }); return; }
      /* turn the wheel to match the simulation: fit the phase and handedness to where each residue sits */
      var best = null;
      [1, -1].forEach(function (s) {
        var sx = 0, sy = 0;
        t.idx.forEach(function (i, k) { var a = Math.atan2(+rows[i].y - t.c[1], +rows[i].x - t.c[0]) - s * k * 100 * Math.PI / 180; sx += Math.cos(a); sy += Math.sin(a); });
        var Rl = Math.hypot(sx, sy) / t.idx.length; if (!best || Rl > best[0]) best = [Rl, s, Math.atan2(sy, sx)];
      });
      var n = t.idx.length, step = n > 1 ? Math.min(1.2, 20 / (n - 1)) : 0;
      h += '<circle class="wh-ring" cx="' + CX.toFixed(1) + '" cy="' + CY.toFixed(1) + '" r="' + (R0 + SN_R + 3) + '"/>';
      t.idx.forEach(function (i, k) {
        var a = best[2] + best[1] * k * 100 * Math.PI / 180, rr = R0 - k * step;
        put(i, CX + rr * Math.cos(a), CY - rr * Math.sin(a));
      });
      x0 = Math.min(x0, CX - R0 - 12); x1 = Math.max(x1, CX + R0 + 12); y0 = Math.min(y0, CY - R0 - 12); y1 = Math.max(y1, CY + R0 + 12);
      /* the spiral in sequence order, outside in */
      h += '<path class="wh-trace" d="M' + t.idx.map(function (i) { return P[i][0].toFixed(1) + ',' + P[i][1].toFixed(1); }).join('L') + '"/>';
      t.lab = [CX, CY];
    });
    /* strands: the trace along each, and a label at its middle */
    cs.forEach(function (t) {
      if (t.k !== 'E') return;
      h += '<path class="wh-trace" d="M' + t.idx.map(function (i) { return P[i][0].toFixed(1) + ',' + P[i][1].toFixed(1); }).join('L') + '"/>';
      var m = t.idx[Math.floor(t.idx.length / 2)]; t.lab = P[m];
    });
    var bx = 0, by = 0; cs.forEach(function (t) { bx += t.lab[0]; by += t.lab[1]; }); bx /= cs.length; by /= cs.length;
    cs.forEach(function (t) {
      if (t.k === 'H') { h += '<text class="wh-tm' + (t.half ? ' half' : '') + '" x="' + t.lab[0].toFixed(1) + '" y="' + (t.lab[1] + 4).toFixed(1) + '" text-anchor="middle">' + t.lbl + '</text>'; return; }
      var dx = t.lab[0] - bx, dy = t.lab[1] - by, dl = Math.hypot(dx, dy) || 1;   /* strand labels just outside the barrel */
      var lx = t.lab[0] + dx / dl * 34, ly = t.lab[1] + dy / dl * 34;
      h += '<text class="wh-tm" x="' + lx.toFixed(1) + '" y="' + (ly + 4).toFixed(1) + '" text-anchor="middle">' + t.lbl + '</text>';
      x0 = Math.min(x0, lx - 16); x1 = Math.max(x1, lx + 16); y0 = Math.min(y0, ly - 12); y1 = Math.max(y1, ly + 12);
    });
    Object.keys(P).forEach(function (i) { h += resDot(rows[i], +i, P[i][0], P[i][1], ov, sel); });
    x0 -= 14; y0 -= 14; x1 += 14; y1 += 14;
    var VW = x1 - x0, VH = y1 - y0;
    return '<svg class="snake wheel" viewBox="' + x0.toFixed(1) + ' ' + y0.toFixed(1) + ' ' + VW.toFixed(1) + ' ' + VH.toFixed(1) + '" width="' + Math.round(VW) + '" height="' + Math.round(VH) + '" role="img" aria-label="Top view of the chain from the upper leaflet">' + h + '</svg>';
  }

  /* a chain's residues from its first copy in the simulation; the copies are not always numbered from 1 (3M9I's chain A is copy 5) */
  function chainRows(csvRows, chain) {
    var first = null;
    csvRows.forEach(function (r) { if (r.chainID === chain) { var i = r.chainInstance === undefined ? 1 : +r.chainInstance; if (first === null || i < first) first = i; } });
    return csvRows.filter(function (r) { return r.chainID === chain && (r.chainInstance === undefined ? 1 : +r.chainInstance) === first; });
  }
  function chainView(pdb, base, chain, th, st) {
    var host = document.getElementById('chain-view'); if (!host) return;
    var cv = st.cv && st.cv.chain === chain ? st.cv : (st.cv = { chain: chain, ov: 0, sel: null, anchor: null, view: 'topo' });
    chainData(base).then(function (d) {
      host = document.getElementById('chain-view'); if (!host || route.current.indexOf('ref/PDB/' + pdb) !== 0) return;
      var rows = d.csv ? chainRows(d.csv.rows, chain) : [];
      if (rows.length && isFlip(pdb)) rows = flipRows(rows);
      var ct = !rows.length && d.topo && (d.topo.topology || []).filter(function (t) { return t.chainID === chain; }).sort(function (a, b) { return (+a.chainInstance || 1) - (+b.chainInstance || 1); })[0];
      /* the pipeline's file numbers residues along the whole table, so later chains are shifted back to their own rows */
      if (ct && !ct.shifted) { var off = d.csv && rows.length ? d.csv.rows.indexOf(rows[0]) : 0; ct.shifted = true; if (off > 0) (ct.segments || []).forEach(function (sg) { (sg.elements || []).forEach(function (el) { el.resIdxs = (el.resIdxs || []).map(function (i) { return i - off; }); }); }); }
      if (!ct && rows.length) { try { ct = topoBuild(rows, th && th.bulk_mid != null ? +th.bulk_mid : 0); if (!ct.segments.length) ct = null; } catch (e) { ct = null; } }
      if (!ct && !rows.length) { host.innerHTML = '<p class="small muted">The analysis files for this chain could not be loaded from file storage.</p>'; return; }
      var tracks = d.snapshot ? SNAP_TRACKS : d.csv ? seqTracks(d.csv.head) : [];
      function selText() {
        if (!cv.sel) return 'Click a helix or strand, or a residue in the sequence, to select it.';
        var a = rows[cv.sel[0]] || {}, b = rows[cv.sel[1]] || {};
        return 'Selected ' + (cv.sel[0] === cv.sel[1] ? esc(a.resName + ' ' + a.resSeq) : 'residues ' + esc(a.resSeq) + '–' + esc(b.resSeq)) + (MOL.viewer && MOL.pdb === pdb ? ', also highlighted in the 3D view.' : '.') + ' <button type="button" class="linkbtn" id="cv-clear">Clear</button>';
      }
      var hasTm = rows.length && tmSpans(rows, th).some(function (t) { return !t.half; }), VIEWS = [['topo', 'Topology'], ['snake', 'Snake plot'], ['wheel', 'Top view']].filter(function (v) { return v[0] === 'topo' ? ct : hasTm; });
      if (!VIEWS.some(function (v) { return v[0] === cv.view; })) cv.view = VIEWS.length ? VIEWS[0][0] : 'topo';
      var BLURB = {
        topo: 'Helices (blue) and strands (green) of at least five residues, arranged relative to the bilayer (shaded, with its local thickness). Choose an overlay to show contacts: each helix and strand becomes a tube, wider where that stretch spends more of the simulation in contact and shaded residue by residue from pale (rarely) to strong (always); loops thicken and redden where they touch.',
        snake: 'Each residue of the chain, with the transmembrane helices unrolled as helical nets and strands as zig-zags (residues facing the lipids on the right), at their depth in the bilayer. TM helices cross the core; half helices (HH, such as pore or re-entrant helices) dip into it from one side and stop. Loops are drawn on the side they leave the membrane; long ones are shortened. Choose an overlay to colour residues by how much of the simulation they spend in contact: pale is rarely, strong is always.',
        wheel: 'Looking down on the membrane from the upper leaflet. Each transmembrane helix is a helical wheel, outside in from its first residue, placed where the helix sits and turned to the way its residues face in the simulation. Wheels are nudged apart where helices sit too close to show without overlapping. Strands are drawn where they sit in a slice through the middle of the membrane, so residues facing the lipids and the barrel interior alternate. Choose an overlay to colour residues by contact.'
      };
      if (d.snapshot) {
        BLURB.topo = 'Helices (blue) and strands (green) of at least five residues, arranged relative to the bilayer (shaded). Choose an overlay to colour each residue by how close it is to lipid or water.';
        BLURB.snake = BLURB.snake.replace(/Choose an overlay.*$/, 'Choose an overlay to colour residues by how close they are to lipid or water.');
        BLURB.wheel = BLURB.wheel.replace('face in the simulation', 'face in the snapshot').replace('by contact.', 'by how close they are to lipid or water.');
      }
      function paint() {
        var ovk = OVERLAYS[cv.ov][1], KEY = !d.snapshot ? ['0%', '100%'] : ovk === 'group=Solvent' ? ['6 Å or more', '3 Å or less'] : ['8 Å or more', '4 Å or less'];
        host.innerHTML =
          (VIEWS.length ? '<h3>Chain ' + esc(chain) + '</h3>' + (VIEWS.length > 1 ? '<div class="seg" role="group" aria-label="View">' + VIEWS.map(function (v) { return '<button type="button" data-cvv="' + v[0] + '" aria-pressed="' + (v[0] === cv.view) + '">' + v[1] + '</button>'; }).join('') + '</div>' : '') +
            '<p class="small muted">' + BLURB[cv.view] + '</p>' +
            '<div class="seg" role="group" aria-label="Overlay">' + OVERLAYS.map(function (o, i) { return '<button type="button" data-ov="' + i + '" aria-pressed="' + (i === cv.ov) + '">' + o[0] + '</button>'; }).join('') + '</div>' +
            (ovk && (cv.view !== 'topo' || PROPS[ovk]) ? ovKey(ovk, KEY) : '') +
            '<div class="topo-box scroll">' + (cv.view === 'snake' ? snakeSvg(rows, th, ovk, cv.sel) : cv.view === 'wheel' ? wheelSvg(rows, ovk, cv.sel, th) : topoSvg(ct, rows, th, ovk, cv.sel)) + '</div>' : '') +
          '<p class="small" id="cv-sel">' + selText() + '</p>' +
          (rows.length ? '<h3>Sequence view</h3><p class="small muted">' + (d.snapshot ? 'How close each residue is to lipid (strong within 4 Å, pale beyond 8 Å) and water (3 Å, 6 Å) in the starting snapshot, averaged over identical chains.' : 'Contacts along the sequence, as the share of the simulation each residue spends within 6 Å of each group: pale is rarely, strong is always.') + ' Helices are blue, strands green. Click a residue to select it; shift-click to extend the selection.</p><div class="ct-key" aria-hidden="true"><span>' + (d.snapshot ? 'far' : '0%') + '</span><i class="seq-key"></i><span>' + (d.snapshot ? 'close' : '100%') + '</span></div>' + seqSvgs(rows, tracks, cv.sel) : '');
        wire();
        cv.zoom = cv.zoom || {}; zoomBox(host.querySelector('.topo-box'), cv.zoom[cv.view] || (cv.zoom[cv.view] = {}));
        var svgEl = host.querySelector('.topo-box svg'), zc = host.querySelector('.zoom-ctl');
        if (svgEl && zc) {
          var vname = { topo: 'Topology', snake: 'Snake plot', wheel: 'Top view' }[cv.view], oname = OVERLAYS[cv.ov][0];
          var meta = { title: PID(pdb) + ' chain ' + chain + ' \u00b7 ' + vname, sub: (PROPS[ovk] ? 'Coloured by ' + PROPS[ovk].text : ovk ? 'Coloured by ' + (d.snapshot ? 'closeness to ' + oname.toLowerCase() : oname.toLowerCase() + ' contact') : 'Coloured by secondary structure') + (cv.view === 'wheel' ? ' \u00b7 viewed from the upper leaflet' : '') + (d.snapshot ? ' \u00b7 CCD2MD starting snapshot in a DPPC bilayer, not a simulation' : ' \u00b7 MemProtMD coarse-grained simulation in a DPPC bilayer'),
            url: 'stansfeldlab.github.io/memprotmd/#/ref/PDB/' + pdb + '/chain/' + chain, file: pdb + '_' + chain + '_' + slug(vname) + '_' + slug(oname), key: PROPS[ovk] ? ovk : ovk ? 'heat' : (cv.view === 'topo' ? null : 'ss'), keyLabel: PROPS[ovk] ? oname : ovk ? oname + (d.snapshot ? ' closeness' : ' contact') : '', read: cv.view === 'topo' ? 0.2 : 0.16 };
          var lay = plotLayout(svgEl, true, meta.read), tmeta = { title: PID(pdb) + ' chain ' + chain + ' residues', sub: d.snapshot ? 'Every residue of the chain in the CCD2MD starting snapshot. Columns show closeness: 100% within 4 Å of lipid (3 Å of water), 0% beyond 8 Å (6 Å)' : 'Every residue of the chain in the simulation', url: meta.url, file: pdb + '_' + chain + '_residues' };
          var items = [['Plot as SVG', function () { plotSvgFile(svgEl, meta); }], ['Plot as PDF, one A4 page', function () { return plotPdfFile(svgEl, meta, false); }]];
          if (lay.n > 1) items.push(['Plot as PDF, ' + lay.n + ' A4 pages at a readable size', function () { return plotPdfFile(svgEl, meta, true); }]);
          if (rows.length && d.csv) items.push(null, ['Residues as CSV (every column)', function () { residueCsv(rows, d.csv.head, tmeta.file); }], ['Residues as PDF table', function () { return residuePdf(rows, tmeta); }]);
          var wrap = document.createElement('div'); wrap.innerHTML = dlMenu(items); zc.insertBefore(wrap.firstChild, zc.firstChild); dlWire(zc, items);
        }
      }
      function setSel(a, b) {
        cv.sel = a == null ? null : [Math.min(a, b), Math.max(a, b)];
        var ra = cv.sel && rows[cv.sel[0]], rb = cv.sel && rows[cv.sel[1]];
        MOL.sel = cv.sel && ra && rb ? { chain: chain, a: +ra.resSeq, b: +rb.resSeq } : null;
        if (MOL.sel && d.snapshot) {   /* its 3D files number residues in one run, and a chain broken by a gap need not be listed together */
          var at = [], sel = [];
          d.csv.rows.forEach(function (r, i) { if (r.chainID === chain && r.chainInstance === '1') at.push(i + 1); });
          at.slice(cv.sel[0], cv.sel[1] + 1).forEach(function (n) { var l = sel[sel.length - 1]; if (l && l.end_auth_seq_id === n - 1) l.end_auth_seq_id = n; else sel.push({ beg_auth_seq_id: n, end_auth_seq_id: n }); });
          MOL.sel.runs = sel;
        }
        if (MOL.viewer && MOL.pdb === pdb) molPaint(base);
        var y = window.scrollY; paint(); window.scrollTo(0, y);
      }
      function wire() {
        Array.prototype.forEach.call(host.querySelectorAll('[data-ov]'), function (b) { b.addEventListener('click', function () { cv.ov = +b.getAttribute('data-ov'); var y = window.scrollY; paint(); window.scrollTo(0, y); }); });
        Array.prototype.forEach.call(host.querySelectorAll('[data-cvv]'), function (b) { b.addEventListener('click', function () { cv.view = b.getAttribute('data-cvv'); var y = window.scrollY; paint(); window.scrollTo(0, y); }); });
        var pop = document.getElementById('res-pop');
        if (!pop) { pop = document.createElement('div'); pop.id = 'res-pop'; pop.className = 'res-pop'; pop.setAttribute('role', 'status'); document.body.appendChild(pop); }
        pop.hidden = true;
        var spans = tmSpans(rows, th);
        function show(e) {
          var seq = e.classList.contains('seq-hit'), i = seq ? +e.getAttribute('data-i') : +e.getAttribute('data-res').split('-')[0], c = (seq ? e : e.querySelector('circle')).getBoundingClientRect();
          rows[i]._i = i; pop.innerHTML = resCard(rows[i], spans, d.snapshot) + (seq && !d.snapshot ? seqCard(rows[i], tracks) : ''); pop.hidden = false;
          var w = pop.offsetWidth, hh = pop.offsetHeight, x = c.left + c.width / 2 - w / 2, y = c.top - hh - 8;
          if (y < 8) y = c.bottom + 8;
          pop.style.left = Math.max(8, Math.min(x, innerWidth - w - 8)) + 'px'; pop.style.top = y + 'px';
        }
        function hide() { var s = host.querySelector('.sn-r.on'); if (s && cv.sel && cv.sel[0] === cv.sel[1]) show(s); else pop.hidden = true; }
        Array.prototype.forEach.call(host.querySelectorAll('.sn-r'), function (e) {
          function go(ev) { var i = +e.getAttribute('data-res').split('-')[0]; if (ev.shiftKey && cv.anchor != null) setSel(cv.anchor, i); else { cv.anchor = i; setSel(i, i); } }
          e.addEventListener('click', go);
          e.addEventListener('keydown', function (ev) { if (ev.key === 'Enter' || ev.key === ' ') { ev.preventDefault(); go(ev); } });
          e.addEventListener('mouseenter', function () { show(e); }); e.addEventListener('focus', function () { show(e); });
          e.addEventListener('mouseleave', hide); e.addEventListener('blur', hide);
        });
        hide();
        if (!window._resPopScroll) { window._resPopScroll = 1; window.addEventListener('scroll', function () { var p = document.getElementById('res-pop'); if (p) p.hidden = true; }, { passive: true }); window.addEventListener('hashchange', function () { var p = document.getElementById('res-pop'); if (p) p.hidden = true; }); }
        Array.prototype.forEach.call(host.querySelectorAll('[data-res]:not(.sn-r)'), function (e) {
          function go() { var r = e.getAttribute('data-res').split('-'); cv.anchor = +r[0]; setSel(+r[0], +r[1]); }
          e.addEventListener('click', go); e.addEventListener('keydown', function (ev) { if (ev.key === 'Enter' || ev.key === ' ') { ev.preventDefault(); go(); } });
        });
        Array.prototype.forEach.call(host.querySelectorAll('.seq-hit'), function (e) { e.addEventListener('click', function (ev) {
          var i = +e.getAttribute('data-i');
          if (ev.shiftKey && cv.anchor != null) setSel(cv.anchor, i); else { cv.anchor = i; setSel(i, i); }
        }); e.addEventListener('mouseenter', function () { show(e); }); e.addEventListener('mouseleave', function () { pop.hidden = true; }); });
        var c = document.getElementById('cv-clear'); if (c) c.addEventListener('click', function () { cv.anchor = null; setSel(null); });
      }
      paint();
    });
  }

  /* ---------- authors: found through search, shown as a live co-author network ---------- */
  var AUTH = null, AUTHD = null;
  function auKey(n) { return String(n).toLowerCase().replace(/[^a-zÀ-ɏ]/g, ''); }
  function loadAuthors() {
    if (!AUTH) AUTH = getJSON('data/authors.json').then(function (a) {
      a.by = a.names.map(function () { return []; }); a.key = {}; a.k = a.names.map(auKey);
      Object.keys(a.e).forEach(function (pdb) { a.e[pdb].forEach(function (i) { a.by[i].push(pdb); }); });
      a.k.forEach(function (k, i) { if (!(k in a.key)) a.key[k] = i; });
      return (AUTHD = a);
    });
    return AUTH;
  }
  function authorHref(name) { return /[^\x00-\xff]/.test(name) ? '#/authors/' + encodeURIComponent(name) : href('authors/' + name); }
  /* authors whose name starts with the query (surname first, punctuation ignored), most structures first */
  function authorHits(q, n) {
    var a = AUTHD, k = auKey(q), out = [];
    if (!a || k.length < 3 || /\d/.test(q) || q.split(/\s+/).length > 3) return out;
    for (var i = 0; i < a.k.length && out.length < n; i++) if (a.k[i].indexOf(k) === 0) out.push(i);
    return out;
  }
  function authorRow(i) {
    var a = AUTHD, nm = a.names[i], ini = nm.replace(/,.*$/, '').trim().charAt(0) + (nm.split(',')[1] || '').trim().charAt(0);
    return '<a class="rowlink" href="' + authorHref(nm) + '"><span class="au-ico" aria-hidden="true">' + esc(ini) + '</span><span><span class="t">' + esc(nm) + '</span><span class="k">Author · co-author network</span></span><span class="m">' + num(a.n[i]) + ' structures</span></a>';
  }

  function pageAuthors(name) {
    if (!name) { location.replace(href('search/text')); return; }
    show('authors', '<div class="stack-lg" id="au-body"><p class="muted">Loading authors…</p></div>', 'Authors');
    loadAuthors().then(function (a) {
      var body = document.getElementById('au-body'); if (!body || route.current.indexOf('authors') !== 0) return;
      var c = a.key[auKey(name)];
      if (c == null) { body.innerHTML = '<div class="pagehead"><h1>Author not found</h1><p class="muted">No author called ' + esc(name) + ' in MemProtMD. <a href="' + href('search/text') + '">Search</a> for another name.</p></div>'; return; }
      var K = +(sessGet('au-k') || 40), trail = [], W = 960, H = 620, view = { x: 0, y: 0, k: 1 }, sim = { nodes: {}, list: [], links: [], alpha: 1, raf: 0 }, svg, vp, drag = null, hover = null, all = false;
      document.title = a.names[c] + ' · MemProtMD';
      body.innerHTML = '<div class="pagehead">' + crumbs([['Home', href('home')], ['Search', href('search/text')], ['Authors', null]]) + '<h1 id="au-h1"></h1><p class="muted" id="au-sub"></p></div>' +
        '<div class="panel stack"><div class="au-tools"><div class="seg" role="group" aria-label="Co-authors shown">' + [20, 40, 80].map(function (k) { return '<button type="button" data-k="' + k + '" aria-pressed="' + (k === K) + '">' + k + ' co-authors</button>'; }).join('') + '</div>' +
        '<div class="au-zoom"><button type="button" class="btn ghost" data-z="1.25" aria-label="Zoom in">+</button><button type="button" class="btn ghost" data-z="0.8" aria-label="Zoom out">−</button><button type="button" class="btn ghost" data-z="0">Reset view</button></div></div>' +
        '<div class="net-box"><svg class="net" id="au-net" viewBox="0 0 ' + W + ' ' + H + '" role="group" aria-label="Co-author network"><g id="au-vp"></g></svg></div>' +
        '<p class="small" id="au-trail"></p>' +
        '<p class="small muted">Click an author to move the network onto them; drag authors to rearrange it, drag the background to move it, and scroll or use + and − to zoom. Lines join authors on the same structures, thicker for more; circles grow with each author’s structures in MemProtMD. Names are as the PDB gives them, so people with the same surname and initials count as one.</p></div>' +
        '<section class="panel stack" id="au-shared" hidden></section><section class="panel stack" id="au-list"></section>';
      svg = document.getElementById('au-net'); vp = document.getElementById('au-vp');
      /* one unit = one screen pixel, so names stay readable on phones; narrow screens start zoomed out */
      W = Math.round(svg.getBoundingClientRect().width) || 960; H = W < 600 ? 520 : 620; svg.setAttribute('viewBox', '0 0 ' + W + ' ' + H);
      var k0 = Math.min(1, W / 760); view.k = k0;

      function rowOf(pdb) { var r = byId[pdb] || [pdb, '']; return rowLink({ db: 'PDB', acc: pdb, title: r[1], date: r[5] }); }
      function newest(list) { return list.slice().sort(function (p, q) { return String((byId[q] || [])[5] || '').localeCompare(String((byId[p] || [])[5] || '')); }); }
      function radius(i) { return i === c ? 12 : 4 + Math.min(9, Math.sqrt(a.n[i]) * 0.8); }

      /* the network around the centre author; authors already on screen keep their places, so a new centre glides in */
      function build() {
        var w = {};
        a.by[c].forEach(function (pdb) { a.e[pdb].forEach(function (j) { if (j !== c) w[j] = (w[j] || 0) + 1; }); });
        var ids = Object.keys(w).map(Number).sort(function (x, y) { return (w[y] - w[x]) || (a.n[y] - a.n[x]); }).slice(0, K), set = {}, old = sim.nodes, nodes = {};
        set[c] = 1; ids.forEach(function (j) { set[j] = 1; });
        var from = old[c] || { x: 0, y: 0 };
        [c].concat(ids).forEach(function (j, n) {
          var o = old[j], t = n * 2.39996, rr = 60 + 9 * Math.sqrt(n);
          nodes[j] = o ? { i: j, x: o.x, y: o.y, vx: 0, vy: 0 } : { i: j, x: from.x + Math.cos(t) * rr, y: from.y + Math.sin(t) * rr, vx: 0, vy: 0 };
        });
        var links = ids.map(function (j) { return { s: c, t: j, w: w[j] }; }), pw = {};
        ids.forEach(function (j) { a.by[j].forEach(function (pdb) { a.e[pdb].forEach(function (k) { if (k > j && set[k]) pw[j + ' ' + k] = (pw[j + ' ' + k] || 0) + 1; }); }); });
        Object.keys(pw).forEach(function (k) { var q = k.split(' '); links.push({ s: +q[0], t: +q[1], w: pw[k] }); });
        var big = {}; ids.slice(0, W < 600 ? 5 : 12).forEach(function (j) { big[j] = 1; });
        sim = { nodes: nodes, list: [c].concat(ids).map(function (j) { return nodes[j]; }), links: links, w: w, big: big, alpha: 1, raf: sim.raf, lw: links.reduce(function (m, l) { return Math.max(m, l.w); }, 1) };
        draw(); text(); kick();
      }
      function draw() {
        var h = '<g class="net-links">' + sim.links.map(function (l) { return '<line class="net-l' + (l.s === c ? ' net-l0' : '') + '" stroke-width="' + (0.6 + 3 * l.w / sim.lw).toFixed(2) + '"/>'; }).join('') + '</g>';
        h += sim.list.map(function (d) { var nm = esc(a.names[d.i]); return '<g class="net-n' + (d.i === c ? ' net-c' : '') + '" data-a="' + d.i + '" tabindex="0" role="button" aria-label="' + nm + (d.i === c ? '' : ', ' + sim.w[d.i] + ' shared structures; select to centre on them') + '"><circle r="' + radius(d.i).toFixed(1) + '"/><title>' + nm + ': ' + (d.i === c ? '' : sim.w[d.i] + ' shared, ') + a.n[d.i] + ' structures in MemProtMD</title></g>'; }).join('');
        h += '<g class="net-labels">' + sim.list.map(function (d) { return '<text data-a="' + d.i + '" class="' + (d.i === c ? 'c' : '') + '" text-anchor="middle"' + (d.i === c || sim.big[d.i] ? '' : ' visibility="hidden"') + '>' + esc(a.names[d.i]) + '</text>'; }).join('') + '</g>';
        vp.innerHTML = h;
        Array.prototype.forEach.call(vp.querySelectorAll('.net-n'), function (g) {
          var i = +g.getAttribute('data-a');
          g.addEventListener('pointerdown', function (e) { if (e.button) return; e.stopPropagation(); drag = { node: sim.nodes[i], id: e.pointerId, sx: e.clientX, sy: e.clientY, moved: false }; svg.setPointerCapture(e.pointerId); });
          g.addEventListener('keydown', function (e) { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); recentre(i); } });
          g.addEventListener('pointerenter', function () { hover = i; label(); });
          g.addEventListener('pointerleave', function () { hover = null; label(); });
          g.addEventListener('focus', function () { hover = i; label(); });
          g.addEventListener('blur', function () { hover = null; label(); });
        });
        place();
      }
      function label() { Array.prototype.forEach.call(vp.querySelectorAll('.net-labels text'), function (t) { var i = +t.getAttribute('data-a'); t.setAttribute('visibility', i === c || sim.big[i] || i === hover || (drag && drag.node && drag.node.i === i) ? 'visible' : 'hidden'); }); }
      function place() {
        vp.setAttribute('transform', 'translate(' + (W / 2 + view.x).toFixed(1) + ',' + (H / 2 + view.y).toFixed(1) + ') scale(' + view.k.toFixed(3) + ')');
        var ls = vp.querySelectorAll('.net-l'), gs = vp.querySelectorAll('.net-n circle'), ts = vp.querySelectorAll('.net-labels text');
        sim.links.forEach(function (l, n) { var P = sim.nodes[l.s], Q = sim.nodes[l.t], e = ls[n]; e.setAttribute('x1', P.x.toFixed(1)); e.setAttribute('y1', P.y.toFixed(1)); e.setAttribute('x2', Q.x.toFixed(1)); e.setAttribute('y2', Q.y.toFixed(1)); });
        var fs = (1 / view.k).toFixed(3);
        sim.list.forEach(function (d, n) { gs[n].setAttribute('cx', d.x.toFixed(1)); gs[n].setAttribute('cy', d.y.toFixed(1)); ts[n].setAttribute('x', d.x.toFixed(1)); ts[n].setAttribute('y', (d.y - radius(d.i) - 5 / view.k).toFixed(1)); ts[n].style.fontSize = ((d.i === c ? 15 : 12) * fs) + 'px'; ts[n].style.strokeWidth = (4 * fs) + 'px'; });
      }
      /* forces: authors push apart, shared structures pull together, the centre author drifts to the middle */
      function step() {
        var L = sim.list, n = L.length, A = sim.alpha;
        L.forEach(function (d) { var g = d.i === c ? 0.08 : 0.003; d.fx = -d.x * g; d.fy = -d.y * g; });
        for (var u = 0; u < n; u++) for (var v = u + 1; v < n; v++) {
          var P = L[u], Q = L[v], dx = Q.x - P.x, dy = Q.y - P.y, d2 = dx * dx + dy * dy + 1, f = Math.min(40, 9000 / d2), dd = Math.sqrt(d2);
          P.fx -= dx / dd * f; P.fy -= dy / dd * f; Q.fx += dx / dd * f; Q.fy += dy / dd * f;
        }
        sim.links.forEach(function (l) {
          var P = sim.nodes[l.s], Q = sim.nodes[l.t], dx = Q.x - P.x, dy = Q.y - P.y, dd = Math.sqrt(dx * dx + dy * dy) + 0.01, len = l.s === c ? 230 / (1 + 0.25 * Math.log(l.w)) : 150, f = (dd - len) * (l.s === c ? 0.03 : 0.012);
          P.fx += dx / dd * f; P.fy += dy / dd * f; Q.fx -= dx / dd * f; Q.fy -= dy / dd * f;
        });
        L.forEach(function (d) {
          if (drag && drag.moved && drag.node === d) { d.vx = d.vy = 0; return; }
          d.vx = (d.vx + d.fx * A) * 0.62; d.vy = (d.vy + d.fy * A) * 0.62;
          var sp = Math.sqrt(d.vx * d.vx + d.vy * d.vy); if (sp > 20) { d.vx *= 20 / sp; d.vy *= 20 / sp; }
          d.x += d.vx; d.y += d.vy;
        });
        sim.alpha = Math.max(0, A * 0.985 - 0.0005);
      }
      function frame() {
        sim.raf = 0;
        if (!document.body.contains(svg)) return;
        step(); place();
        if (sim.alpha > 0.01 || drag) sim.raf = requestAnimationFrame(frame);
      }
      function kick(al) { sim.alpha = Math.max(sim.alpha, al || 1); if (!sim.raf) sim.raf = requestAnimationFrame(frame); }
      function world(e) { var r = svg.getBoundingClientRect(), s = W / r.width; return { x: ((e.clientX - r.left) * s - W / 2 - view.x) / view.k, y: ((e.clientY - r.top) * s - H / 2 - view.y) / view.k }; }
      svg.addEventListener('pointerdown', function (e) { if (e.button || e.pointerType === 'touch') return; drag = { pan: true, id: e.pointerId, sx: e.clientX, sy: e.clientY, vx: view.x, vy: view.y }; svg.setPointerCapture(e.pointerId); svg.classList.add('grab'); });
      svg.addEventListener('pointermove', function (e) {
        if (!drag || drag.id !== e.pointerId) return;
        var r = svg.getBoundingClientRect(), s = W / r.width;
        if (drag.pan) { view.x = drag.vx + (e.clientX - drag.sx) * s; view.y = drag.vy + (e.clientY - drag.sy) * s; place(); return; }
        if (!drag.moved && Math.abs(e.clientX - drag.sx) + Math.abs(e.clientY - drag.sy) < 4) return;
        drag.moved = true; var p = world(e); drag.node.x = p.x; drag.node.y = p.y; label(); kick(0.3);
      });
      function release(e) {
        if (!drag || drag.id !== e.pointerId) return;
        var d = drag; drag = null; svg.classList.remove('grab');
        if (!d.pan && !d.moved) recentre(d.node.i); else if (!d.pan) { label(); kick(0.2); }
      }
      svg.addEventListener('pointerup', release); svg.addEventListener('pointercancel', release);
      svg.addEventListener('wheel', function (e) { e.preventDefault(); var r = svg.getBoundingClientRect(), s = W / r.width; zoom(Math.exp(-e.deltaY * 0.0015), (e.clientX - r.left) * s, (e.clientY - r.top) * s); }, { passive: false });
      function zoom(f, px, py) {
        var k = Math.max(0.3, Math.min(4, view.k * f)); f = k / view.k;
        px = px == null ? W / 2 : px; py = py == null ? H / 2 : py;
        view.x = px - W / 2 - (px - W / 2 - view.x) * f; view.y = py - H / 2 - (py - H / 2 - view.y) * f; view.k = k; place();
      }
      Array.prototype.forEach.call(body.querySelectorAll('[data-z]'), function (b) { b.addEventListener('click', function () { var z = +b.getAttribute('data-z'); if (z) zoom(z); else { view = { x: 0, y: 0, k: k0 }; place(); } }); });
      Array.prototype.forEach.call(body.querySelectorAll('[data-k]'), function (b) { b.addEventListener('click', function () {
        K = +b.getAttribute('data-k'); sessSet('au-k', K);
        Array.prototype.forEach.call(body.querySelectorAll('[data-k]'), function (x) { x.setAttribute('aria-pressed', x === b); });
        build();
      }); });

      function recentre(i) {
        if (i === c) return;
        trail.push(c); c = i;
        var nm = a.names[c];
        try { history.pushState(null, '', authorHref(nm)); } catch (e) {}
        route.current = route.last = 'authors/' + nm; document.title = nm + ' · MemProtMD';
        build();
      }
      function text() {
        var mine = newest(a.by[c]), prev = trail.length ? trail[trail.length - 1] : null;
        document.getElementById('au-h1').textContent = a.names[c];
        document.getElementById('au-sub').textContent = num(mine.length) + ' structures in MemProtMD with ' + num(Object.keys(sim.w).length) + ' co-authors; the network shows the ' + num(sim.list.length - 1) + ' closest.';
        document.getElementById('au-trail').innerHTML = trail.length ? 'Visited: ' + trail.slice(-6).map(function (t) { return '<button type="button" class="linkbtn" data-back="' + t + '">' + esc(a.names[t]) + '</button>'; }).join(' → ') : '';
        Array.prototype.forEach.call(body.querySelectorAll('[data-back]'), function (b) { b.addEventListener('click', function () { recentre(+b.getAttribute('data-back')); }); });
        var sh = document.getElementById('au-shared'), shared = prev != null ? mine.filter(function (pdb) { return a.e[pdb].indexOf(prev) >= 0; }) : [];
        sh.hidden = !shared.length;
        sh.innerHTML = shared.length ? '<h2>Shared with ' + esc(a.names[prev]) + '</h2><div class="rowlist">' + shared.map(rowOf).join('') + '</div>' : '';
        var lst = document.getElementById('au-list'), cap = all ? mine.length : 40;
        lst.innerHTML = '<h2>Structures by ' + esc(a.names[c]) + '</h2><div class="rowlist">' + mine.slice(0, cap).map(rowOf).join('') + '</div>' + (mine.length > cap ? '<p><button type="button" class="btn ghost" id="au-all">Show all ' + num(mine.length) + '</button></p>' : '');
        var ab = document.getElementById('au-all'); if (ab) ab.addEventListener('click', function () { all = true; text(); });
      }
      build();
    }).catch(function () { var b = document.getElementById('au-body'); if (b) b.innerHTML = '<p>The author list could not be loaded.</p>'; });
  }
  function sessGet(k) { try { return sessionStorage.getItem(k); } catch (e) { return null; } }
  function sessSet(k, v) { try { sessionStorage.setItem(k, v); } catch (e) {} }

  /* ---------- statistics ---------- */
  var GROUP_NAMES = ['Negative', 'Positive', 'Hydrophilic polar', 'Low weight', 'Aromatic', 'Mildly hydrophobic', 'Low-weight hydrophobic', 'Hydrophobic'];
  var REDUCE = window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches;
  /* diverging scale on a square-root ramp, so small differences from glycine still show; strong cells get white text */
  function heat(v) {
    if (!v) return '';
    var t = Math.sqrt(Math.min(1, Math.abs(v) / 100)), pc = Math.round(t * 100);
    return 'background:color-mix(in oklab, var(--enr-' + (v > 0 ? 'pos' : 'neg') + ') ' + pc + '%, var(--surface))' + (t > 0.62 ? ';color:var(--heat-on)' : '');   /* teal more than glycine, purple less: the enrichment heatmap's scale */
  }
  /* which lipid beads each amino acid touches: a coarse-grained lipid whose beads shade by contact with the chosen
     amino acid (with a ranking for the chosen bead), and each amino acid's rank from choline down to the tail end.
     Amino acids take the sequence logo's colours; beads choline blue, phosphate orange, glycerol red, tails grey. */
  var BEADS = ['Choline', 'Phosphate', 'Glycerol', 'Tail 1', 'Tail 2', 'Tail 3', 'Tail 4'], BEAD_COL = ['#378add', '#e8862a', '#d9473f', '#888780', '#888780', '#888780', '#888780'];
  function aaLogoCol(a) { return aaCol(a); }
  function beadPanel(t) {
    if (!t || !t.rows) return '';
    var ok = BEADS.every(function (b) { return t.rows.some(function (r) { return r.label === b; }); });
    if (!ok) return '';
    var raw = BEADS.every(function (b) { return t.rows.filter(function (r) { return r.label === b; })[0].raw; });
    return '<section class="panel stack" id="bead-panel"><div class="head-row" style="margin:0"><h2>Which lipid beads each amino acid touches</h2>' +
      '<div class="seg" role="group" aria-label="View"><button type="button" data-bv="lipid" aria-pressed="true">Lipid</button>' + (raw ? '<button type="button" data-bv="raw" aria-pressed="false">Contact</button>' : '') + (raw && t.n ? '<button type="button" data-bv="comp" aria-pressed="false">Composition</button><button type="button" data-bv="enr" aria-pressed="false">Enrichment</button>' : '') + '<button type="button" data-bv="rank" aria-pressed="false">Rank changes</button></div></div>' +
      '<p class="small muted" style="max-width:46rem" id="bead-note"></p><div id="bead-fig" class="bead-fig"></div><div class="bead-aas" id="bead-aas"></div>' +
      '<div class="hlegend bead-key">' + AA_GROUPS.map(function (k) { return '<span class="key" style="--sc:' + (k[1] || 'var(--ink)') + '"><i></i>' + k[0] + '</span>'; }).join('') + '</div></section>';
  }
  function beadWire(t) {
    var box = document.getElementById('bead-panel'); if (!box) return;
    var cols = t.cols, rows = BEADS.map(function (b) { return t.rows.filter(function (r) { return r.label === b; })[0].v; });
    var one = function (aa) { return AA1[aa] || aa; }, col = function (aa) { return aaLogoCol(one(aa)); };
    var val = function (b, aa) { return rows[b][cols.indexOf(aa)]; };
    var raws = BEADS.map(function (b) { return t.rows.filter(function (r) { return r.label === b; })[0].raw; });
    var rawv = function (b, aa) { return raws[b] ? 100 * raws[b][cols.indexOf(aa)] : 0; };
    var view = 'lipid', pick = 'TRP', sel = ['TRP', 'PHE', 'TYR', 'LYS', 'LEU'], bead = 1;
    var notes = { lipid: 'Pick an amino acid to shade the beads of a coarse-grained lipid by how often it touches each one; click a bead to rank every amino acid there. Scores per bead: glycine 0, the amino acid with most contact 100. The two tails are pooled.',
      raw: 'The measured contact behind the scores: for each amino acid, the mean share of the simulation that its residues spend within 6 Å of each bead, from choline down to the end of the tails. Averaged over the residues of that amino acid in each simulation, then over each protein\'s structures, then over proteins, so it also reflects how often that amino acid sits in the membrane at all. Pick amino acids to follow.',
      comp: 'Who makes the contacts at each bead: all residues\' contact with that bead added up, and the share of it from each amino acid. Common amino acids take large shares everywhere; Enrichment corrects for that. Each column is all the contacts at one bead; hover over a block to see that amino acid\'s share at every bead.',
      enr: 'How much more or less often each amino acid touches each bead than its numbers alone would give: its share of the contacts at that bead over its share of all residues, on a log2 scale. 0 is as expected; +1 is twice as often (teal), −1 half as often (purple), +2 four times. Click a bead\'s name to sort by it, again to reverse, a third time for the usual order.',
      rank: 'Each amino acid\'s rank at each bead, from choline down to the end of the tails, by its score (most contact at the top). Pick amino acids to follow, or hover over any line to see its rank at each bead; small differences near the bottom move ranks a long way.' };
    function lipid() {
      var aa = pick, W = 620, H = 340, cx = 150, c = col(aa);
      var p1 = [[cx, 30], [cx, 72], [cx - 24, 112], [cx + 24, 112], [cx - 24, 156], [cx - 24, 198], [cx - 24, 240], [cx - 24, 282]], p2 = [[cx + 24, 156], [cx + 24, 198], [cx + 24, 240], [cx + 24, 282]];
      var bi = [0, 1, 2, 2, 3, 4, 5, 6];
      var s = '<svg viewBox="0 0 ' + W + ' ' + H + '" role="img" aria-label="Lipid beads shaded by contact with ' + aa + '">';
      function link(p, q) { return '<line class="bead-bond" x1="' + p[0] + '" y1="' + p[1] + '" x2="' + q[0] + '" y2="' + q[1] + '"/>'; }
      s += link(p1[0], p1[1]) + link(p1[1], p1[2]) + link(p1[2], p1[3]) + link(p1[2], p1[4]) + link(p1[3], p2[0]);
      for (var i = 4; i < 7; i++) s += link(p1[i], p1[i + 1]) + link(p2[i - 4], p2[i - 3]);
      function bd(p, b, label) {
        var sc = val(b, aa), o = Math.max(0.08, sc / 100), bc = BEAD_COL[b];
        return '<g class="bead" data-b="' + b + '" tabindex="0" role="button" aria-label="' + BEADS[b] + ': ' + sc + '"><circle cx="' + p[0] + '" cy="' + p[1] + '" r="17" class="bead-bg"/><circle cx="' + p[0] + '" cy="' + p[1] + '" r="17" fill="' + bc + '" fill-opacity="' + o.toFixed(2) + '" stroke="' + (bead === b ? 'var(--ink)' : bc) + '" stroke-width="' + (bead === b ? 2.5 : 1.25) + '"/>' +
          '<text x="' + p[0] + '" y="' + (p[1] + 4) + '" class="bead-v' + (o > 0.6 ? ' on' : '') + '" text-anchor="middle">' + sc + '</text>' + (label ? '<text x="' + (cx - 52) + '" y="' + (p[1] + 4) + '" class="bead-l" text-anchor="end" fill="' + bc + '">' + label + '</text>' : '') + '</g>';
      }
      p1.forEach(function (p, k) { s += bd(p, bi[k], k === 3 ? '' : BEADS[bi[k]]); });
      p2.forEach(function (p, k) { s += bd(p, 3 + k, ''); });
      s += '<text x="' + cx + '" y="' + (H - 6) + '" class="bead-aa" text-anchor="middle" fill="' + c + '">' + aa + '</text>';
      var rk = cols.slice().sort(function (p, q) { return val(bead, q) - val(bead, p); }).slice(0, 10), X0 = 330, bw = 240;
      s += '<text x="' + X0 + '" y="24" class="bead-h">Top amino acids at <tspan fill="' + BEAD_COL[bead] + '">' + BEADS[bead].toLowerCase() + '</tspan></text>';
      rk.forEach(function (r, k) {
        var y = 40 + k * 28, v = Math.max(0, val(bead, r));
        s += '<text x="' + (X0 + 14) + '" y="' + (y + 14) + '" class="bead-aa" text-anchor="end" fill="' + col(r) + '">' + one(r) + '</text><rect x="' + (X0 + 22) + '" y="' + (y + 3) + '" width="' + (v / 100 * bw).toFixed(1) + '" height="16" rx="3" fill="' + col(r) + '" opacity="' + (r === aa ? 1 : 0.45) + '"/>' +
          '<text x="' + (X0 + 28 + v / 100 * bw).toFixed(1) + '" y="' + (y + 15) + '" class="xtick">' + val(bead, r) + '</text>';
      });
      return s + '</svg>';
    }
    /* each amino acid's rank at each bead as a line, drawn and hovered like the Contact view: hovering a line lifts it out
       with its rank written at every bead */
    function rank() {
      var W = 620, H = 430, L = 36, R = 36, T = 14, B = 28, X = function (i) { return L + i * (W - L - R) / 6; }, Y = function (k) { return T + k * (H - T - B) / (cols.length - 1); };
      var rk = BEADS.map(function (b, i) { var m = {}; cols.slice().sort(function (p, q) { return val(i, q) - val(i, p); }).forEach(function (a, k) { m[a] = k; }); return m; });
      var s = '<svg class="bead-lines" viewBox="0 0 ' + W + ' ' + H + '" role="img" aria-label="Rank of each amino acid at each lipid bead">';
      BEADS.forEach(function (b, i) { s += '<text x="' + X(i) + '" y="' + (H - 8) + '" class="bead-l" text-anchor="middle" fill="' + BEAD_COL[i] + '">' + b + '</text>'; });
      cols.filter(function (a) { return sel.indexOf(a) < 0; }).concat(sel).forEach(function (aa) {
        var on = sel.indexOf(aa) >= 0, c = on ? col(aa) : 'var(--line)', d = BEADS.map(function (b, i) { return (i ? 'L' : 'M') + X(i).toFixed(1) + ',' + Y(rk[i][aa]).toFixed(1); }).join('');
        s += '<g class="bl' + (on ? ' on' : '') + '" style="--c:' + col(aa) + '"><path class="bl-hit" d="' + d + '"/><path class="bl-line" d="' + d + '" stroke="' + c + '" stroke-width="' + (on ? 2.5 : 1) + '"/>';
        BEADS.forEach(function (b, i) { s += '<circle class="bl-dot" cx="' + X(i).toFixed(1) + '" cy="' + Y(rk[i][aa]).toFixed(1) + '" r="' + (on ? 4.5 : 2.5) + '" fill="' + c + '"><title>' + aa + ', ' + b + ': rank ' + (rk[i][aa] + 1) + ' (score ' + val(i, aa) + ')</title></circle><text class="bl-v" x="' + X(i).toFixed(1) + '" y="' + (Y(rk[i][aa]) - 9).toFixed(1) + '" text-anchor="middle">' + (rk[i][aa] + 1) + '</text>'; });
        var tc = on ? col(aa) : 'var(--muted)';
        s += '<text x="' + (L - 10) + '" y="' + (Y(rk[0][aa]) + 4) + '" class="bead-aa' + (on ? '' : ' off') + '" text-anchor="end" fill="' + tc + '">' + one(aa) + '</text><text x="' + (W - R + 10) + '" y="' + (Y(rk[6][aa]) + 4) + '" class="bead-aa' + (on ? '' : ' off') + '" fill="' + tc + '">' + one(aa) + '</text></g>';
      });
      return s + '</svg>';
    }
    function rawPlot() {
      var W = 620, H = 430, L = 46, R = 36, T = 14, B = 28, X = function (i) { return L + i * (W - L - R) / 6; };
      var top = 0; cols.forEach(function (aa) { BEADS.forEach(function (b, i) { top = Math.max(top, rawv(i, aa)); }); });
      var step = top > 40 ? 10 : top > 20 ? 5 : top > 8 ? 2 : 1, ymax = Math.max(step, Math.ceil(top / step) * step);
      var Y = function (v) { return T + (1 - v / ymax) * (H - T - B); };
      var s = '<svg class="bead-lines" viewBox="0 0 ' + W + ' ' + H + '" role="img" aria-label="Mean contact of each amino acid with each lipid bead">';
      for (var g = 0; g <= ymax + 1e-9; g += step) s += '<line x1="' + L + '" x2="' + (W - R) + '" y1="' + Y(g).toFixed(1) + '" y2="' + Y(g).toFixed(1) + '" stroke="var(--line)" stroke-width="0.6"/><text x="' + (L - 8) + '" y="' + (Y(g) + 4).toFixed(1) + '" class="xtick" text-anchor="end">' + g + '%</text>';
      BEADS.forEach(function (b, i) { s += '<text x="' + X(i) + '" y="' + (H - 8) + '" class="bead-l" text-anchor="middle" fill="' + BEAD_COL[i] + '">' + b + '</text>'; });
      cols.filter(function (a) { return sel.indexOf(a) < 0; }).concat(sel).forEach(function (aa) {
        /* each amino acid's line is one group: hovering it lifts it above the rest, in its colour, with its name and values */
        var on = sel.indexOf(aa) >= 0, c = on ? col(aa) : 'var(--line)', d = BEADS.map(function (b, i) { return (i ? 'L' : 'M') + X(i).toFixed(1) + ',' + Y(rawv(i, aa)).toFixed(1); }).join('');
        s += '<g class="bl' + (on ? ' on' : '') + '" style="--c:' + col(aa) + '"><path class="bl-hit" d="' + d + '"/><path class="bl-line" d="' + d + '" stroke="' + c + '" stroke-width="' + (on ? 2.5 : 1) + '"/>';
        BEADS.forEach(function (b, i) { s += '<circle class="bl-dot" cx="' + X(i).toFixed(1) + '" cy="' + Y(rawv(i, aa)).toFixed(1) + '" r="' + (on ? 4.5 : 2.5) + '" fill="' + c + '"><title>' + aa + ', ' + b + ': ' + rawv(i, aa).toFixed(1) + '% of the simulation</title></circle><text class="bl-v" x="' + X(i).toFixed(1) + '" y="' + (Y(rawv(i, aa)) - 9).toFixed(1) + '" text-anchor="middle">' + rawv(i, aa).toFixed(1) + '</text>'; });
        s += '<text class="bl-name" x="' + (W - R + 10) + '" y="' + (Y(rawv(6, aa)) + 4).toFixed(1) + '">' + one(aa) + '</text></g>';
      });
      /* labels at the tail end, nudged apart where lines finish close together */
      var lab = sel.map(function (aa) { return { aa: aa, y: Y(rawv(6, aa)) }; }).sort(function (a, b) { return a.y - b.y; });
      lab.forEach(function (l, k) { if (k && l.y - lab[k - 1].y < 13) l.y = lab[k - 1].y + 13; });
      lab.forEach(function (l) { s += '<text x="' + (W - R + 10) + '" y="' + (l.y + 4).toFixed(1) + '" class="bead-aa" fill="' + col(l.aa) + '">' + one(l.aa) + '</text>'; });
      return s + '</svg>';
    }
    /* shares of contact: each amino acid's summed contact with a bead (mean × residues) over all residues' summed contact */
    var keyOrder = AA_GROUPS.map(function (g) { return g[0]; }).join('');
    var byKey = cols.slice().sort(function (a, b) { return keyOrder.indexOf(one(a)) - keyOrder.indexOf(one(b)); });
    var nres = t.n || [], ntot = nres.reduce(function (a, b) { return a + b; }, 0);
    var nOf = function (aa) { return nres[cols.indexOf(aa)] || 0; };
    var beadTot = BEADS.map(function (b, i) { var x = 0; cols.forEach(function (aa) { x += rawv(i, aa) * nOf(aa); }); return x; });
    var share = function (i, aa) { return beadTot[i] ? 100 * rawv(i, aa) * nOf(aa) / beadTot[i] : 0; };
    var enrich = function (i, aa) { return beadTot[i] && ntot ? (rawv(i, aa) * ntot) / beadTot[i] : 0; };
    /* amino acids of one colour group take lighter steps of its colour, so neighbouring blocks stay apart */
    var shade = function (aa) { var g = AA_GROUPS.filter(function (x) { return x[0].indexOf(one(aa)) >= 0; })[0], k = g ? g[0].indexOf(one(aa)) : 0; return k ? 'color-mix(in oklab, ' + col(aa) + ' ' + (100 - 17 * k) + '%, var(--surface))' : col(aa); };
    function compPlot() {
      var W = 620, H = 440, L = 4, T = 10, B = 28, cw = 58, gap = (W - L - 34 - 7 * cw) / 7, Y = function (v) { return H - B - v / 100 * (H - T - B); };
      var s = '<svg class="bead-comp" viewBox="0 0 ' + W + ' ' + H + '" role="img" aria-label="Share of each bead\'s contacts from each amino acid">';
      /* where each amino acid's block sits in each column, to join them when it is picked out */
      var mid = {}; BEADS.forEach(function (b, i) { var acc = 0, x = L + gap / 2 + i * (cw + gap); byKey.forEach(function (aa) { var v = share(i, aa); (mid[aa] = mid[aa] || []).push([x, (Y(acc) + Y(acc + v)) / 2]); acc += v; }); });
      byKey.forEach(function (aa) { s += '<path class="rk-path" data-aa="' + aa + '" d="' + mid[aa].map(function (p, i) { return (i ? 'L' + p[0].toFixed(1) + ',' + p[1].toFixed(1) : 'M' + p[0].toFixed(1) + ',' + p[1].toFixed(1)) + 'H' + (p[0] + cw).toFixed(1); }).join('') + '" stroke="' + col(aa) + '"/>'; });
      BEADS.forEach(function (b, i) {
        var x = L + gap / 2 + i * (cw + gap), acc = 0;
        byKey.forEach(function (aa) {
          var v = share(i, aa), y0 = Y(acc + v), hgt = Y(acc) - y0; acc += v;   /* stacked from the bottom, in the key's order */
          if (hgt <= 0) return;
          s += '<g class="cb" data-aa="' + aa + '"><rect x="' + x.toFixed(1) + '" y="' + y0.toFixed(1) + '" width="' + cw + '" height="' + hgt.toFixed(1) + '" fill="' + shade(aa) + '" stroke="var(--surface)" stroke-width="1"><title>' + aa + ' at ' + b.toLowerCase() + ': ' + v.toFixed(1) + '% of the contacts</title></rect>' +
            (hgt >= 13 ? '<text x="' + (x + cw / 2).toFixed(1) + '" y="' + (y0 + hgt / 2 + 4).toFixed(1) + '" class="cb-l" text-anchor="middle">' + one(aa) + '</text>' : '') +
            /* no axis: the share is written beside the block when that amino acid is picked out */
            '<text x="' + (x + cw + 4).toFixed(1) + '" y="' + (y0 + hgt / 2 + 4).toFixed(1) + '" class="cb-v">' + (v < 1 ? v.toFixed(1) : Math.round(v)) + '%</text></g>';
        });
        s += '<text x="' + (x + cw / 2).toFixed(1) + '" y="' + (H - 8) + '" class="bead-l" text-anchor="middle" fill="' + BEAD_COL[i] + '">' + b + '</text>';
      });
      return s + '</svg>';
    }
    /* log2 of the enrichment: 0 as expected, +1 twice as often, −1 half as often; below −4 (a sixteenth) shown as such */
    function enrTxt(lg) { return lg < -4 ? '<−4' : (lg > 0.05 ? '+' : lg < -0.05 ? '−' : '') + Math.abs(lg).toFixed(1); }
    var esort = null;   /* enrichment rows: null in the key's order, else {i: bead, dir: 1 most enriched first, -1 least} */
    function enrPlot() {
      var W = 620, L = 64, T = 22, cw = (W - L - 10) / 7, ch = 19, H = T + byKey.length * ch + 6;
      var order = esort ? byKey.slice().sort(function (a, b) { return esort.dir * (enrich(esort.i, b) - enrich(esort.i, a)); }) : byKey;
      var s = '<svg class="bead-enr" viewBox="0 0 ' + W + ' ' + H + '" role="img" aria-label="Enrichment of each amino acid at each lipid bead">';
      BEADS.forEach(function (b, i) { var on = esort && esort.i === i; s += '<text x="' + (L + i * cw + cw / 2).toFixed(1) + '" y="14" class="bead-l enr-h" data-es="' + i + '" tabindex="0" role="button" aria-label="Sort by ' + b.toLowerCase() + '" text-anchor="middle" fill="' + BEAD_COL[i] + '">' + b + (on ? (esort.dir > 0 ? ' ↓' : ' ↑') : '') + '</text>'; });
      order.forEach(function (aa, r) {
        var y = T + r * ch;
        s += '<text x="' + (L - 8) + '" y="' + (y + 13) + '" class="bead-aa" text-anchor="end" fill="' + col(aa) + '">' + aa.charAt(0) + aa.slice(1).toLowerCase() + '</text>';
        BEADS.forEach(function (b, i) {
          var e = enrich(i, aa), lg = e > 0 ? Math.log(e) / Math.log(2) : -99, k = Math.min(1, Math.abs(lg) / 2.5), pc = Math.round(k * 100);   /* linear, so values near 0 stay close to white */
          var fill = 'color-mix(in oklab, var(--enr-' + (lg >= 0 ? 'pos' : 'neg') + ') ' + pc + '%, var(--surface))';   /* teal more often, purple less, white as expected */
          s += '<rect x="' + (L + i * cw + 1).toFixed(1) + '" y="' + (y + 1) + '" width="' + (cw - 2).toFixed(1) + '" height="' + (ch - 2) + '" rx="2" style="fill:' + fill + '"><title>' + aa + ' at ' + b.toLowerCase() + ': ' + enrTxt(lg) + ', ' + e.toFixed(2) + '× as often as expected (' + share(i, aa).toFixed(1) + '% of the contacts from ' + (100 * nOf(aa) / ntot).toFixed(1) + '% of the residues)</title></rect>' +
            '<text x="' + (L + i * cw + cw / 2).toFixed(1) + '" y="' + (y + 13) + '" class="enr-v' + (pc > 55 ? ' on' : '') + '" text-anchor="middle">' + enrTxt(lg) + '</text>';
        });
      });
      return s + '</svg>' + (esort ? '<p class="enr-reset"><button type="button" class="btn ghost" data-es-reset>Reset order</button></p>' : '');
    }
    function draw() {
      document.getElementById('bead-fig').innerHTML = view === 'lipid' ? lipid() : view === 'raw' ? rawPlot() : view === 'comp' ? compPlot() : view === 'enr' ? enrPlot() : rank();
      document.getElementById('bead-aas').hidden = view === 'comp' || view === 'enr';
      document.getElementById('bead-note').textContent = notes[view];
      /* the buttons follow the colour key below them (KR, H, DE, AILV, FWY, CM, STNQ, GP), not the table's order */
      document.getElementById('bead-aas').innerHTML = byKey.map(function (aa) {
        var on = view === 'lipid' ? pick === aa : sel.indexOf(aa) >= 0;
        return '<button type="button" class="bead-chip" data-aa="' + aa + '" aria-pressed="' + on + '" title="' + aa + '" style="--sc:' + col(aa) + '">' + one(aa) + '</button>';
      }).join('');
      each('#bead-panel [data-bv]', function (b) { b.setAttribute('aria-pressed', String(b.getAttribute('data-bv') === view)); });
    }
    box.addEventListener('click', function (e) {
      if (e.target.closest('[data-es-reset]')) { esort = null; draw(); return; }
      var es = e.target.closest('[data-es]');
      if (es) { var ei = +es.getAttribute('data-es'); esort = !esort || esort.i !== ei ? { i: ei, dir: 1 } : esort.dir > 0 ? { i: ei, dir: -1 } : null; draw(); return; }
      if (e.target.closest('.cb')) return;
      var b = e.target.closest('[data-bv],[data-aa],[data-b]'); if (!b) return;
      if (b.hasAttribute('data-bv')) view = b.getAttribute('data-bv');
      else if (b.hasAttribute('data-b')) bead = +b.getAttribute('data-b');
      else { var aa = b.getAttribute('data-aa'); if (view === 'lipid') pick = aa; else sel = sel.indexOf(aa) >= 0 ? sel.filter(function (x) { return x !== aa; }) : sel.concat(aa); }
      draw();
    });
    box.addEventListener('mouseover', function (e) { var c = e.target.closest && e.target.closest('.cb'); var svg = box.querySelector('.bead-comp'); if (svg) { var a = c ? c.getAttribute('data-aa') : ''; each('#bead-panel .cb', function (g) { g.classList.toggle('dim', !!a && g.getAttribute('data-aa') !== a); }); each('#bead-panel .rk-path', function (g) { g.classList.toggle('show', !!a && g.getAttribute('data-aa') === a); }); } });
    box.addEventListener('mouseover', function (e) { var g = e.target.closest && e.target.closest('.bl'); if (g && g.nextElementSibling && g.nextElementSibling.classList.contains('bl')) { var last = g.parentNode.querySelectorAll('.bl'); last = last[last.length - 1]; last.after(g); } });
    box.addEventListener('mouseleave', function () { each('#bead-panel .cb.dim', function (g) { g.classList.remove('dim'); }); each('#bead-panel .rk-path.show', function (g) { g.classList.remove('show'); }); });
    box.addEventListener('keydown', function (e) { var h = e.target.closest('[data-es]'); if (h && (e.key === 'Enter' || e.key === ' ')) { e.preventDefault(); h.dispatchEvent(new MouseEvent('click', { bubbles: true })); } });
    box.addEventListener('keydown', function (e) { var g = e.target.closest('[data-b]'); if (g && (e.key === 'Enter' || e.key === ' ')) { e.preventDefault(); bead = +g.getAttribute('data-b'); draw(); } });
    draw();
  }
  function ctable(id, t) {
    var CW = 46, RH = 30, LW = 104, n = t.cols.length;
    var h = '<div class="scroll"><div class="ctable" id="' + id + '" style="width:' + (LW + n * CW) + 'px;height:' + ((t.rows.length + 1) * RH) + 'px">' +
      t.rows.map(function (r, ri) { return '<button type="button" class="ct-label" data-row="' + ri + '" aria-pressed="false" style="top:' + ((ri + 1) * RH) + 'px;width:' + LW + 'px">' + esc(r.label) + '<span class="ct-dir" aria-hidden="true"></span></button>'; }).join('') +
      t.cols.map(function (aa, ci) {
        return '<div class="ct-col" data-aa="' + aa + '" style="left:' + LW + 'px;width:' + CW + 'px;transform:translateX(' + ci * CW + 'px)"><div class="ct-h">' + aa + '</div>' +
          t.rows.map(function (r) { var v = r.v[ci]; return '<div class="ct-c" style="' + heat(v) + '">' + (v < 0 ? '−' + (-v) : v) + '</div>'; }).join('') + '</div>';
      }).join('') + '</div></div>';
    return h;
  }
  function wireTable(id, t, initial) {
    var CW = 46, el = document.getElementById(id), state = { row: initial[0], dir: initial[1] };
    function order() {
      var idx = t.cols.map(function (c, i) { return i; });
      if (state.row !== null) idx.sort(function (a, b) { return state.dir * (t.rows[state.row].v[a] - t.rows[state.row].v[b]) || a - b; });
      idx.forEach(function (ci, pos) { el.querySelector('[data-aa="' + t.cols[ci] + '"]').style.transform = 'translateX(' + pos * CW + 'px)'; });
      Array.prototype.forEach.call(el.querySelectorAll('.ct-label'), function (b) {
        var on = +b.getAttribute('data-row') === state.row; b.setAttribute('aria-pressed', String(on));
        b.querySelector('.ct-dir').textContent = on ? (state.dir > 0 ? ' ↑' : ' ↓') : '';
      });
    }
    Array.prototype.forEach.call(el.querySelectorAll('.ct-label'), function (b) {
      b.addEventListener('click', function () { var r = +b.getAttribute('data-row'); if (state.row === r) state.dir = -state.dir; else { state.row = r; state.dir = 1; } order(); });
    });
    order();
  }
  function highlight(aa) {
    each('[data-aa]', function (e) { e.classList.toggle('hl', !!aa && e.getAttribute('data-aa') === aa); e.classList.toggle('dim', !!aa && e.getAttribute('data-aa') !== aa && e.hasAttribute('data-line')); });
  }
  function growth(only) {
    var GROUPS = [['all', 'All structures'], ['xray', 'X-ray'], ['em', 'Cryo-EM'], ['nmr', 'NMR'], ['other', 'Other']];
    var y0 = 9999, y1 = 0, per = {};
    GROUPS.forEach(function (g) { per[g[0]] = {}; });
    DB.pdb.forEach(function (r) {
      if (!r[5] || (only && !only(r))) return; var y = +String(r[5]).slice(0, 4); if (!y) return; y0 = Math.min(y0, y); y1 = Math.max(y1, y);
      var m = String(r[3] || ''), k = /X-RAY/.test(m) ? 'xray' : /ELECTRON MICROSCOPY/.test(m) ? 'em' : /NMR/.test(m) ? 'nmr' : 'other';
      per.all[y] = (per.all[y] || 0) + 1; per[k][y] = (per[k][y] || 0) + 1;
    });
    var years = []; for (var y = y0; y <= y1; y++) years.push(y);
    var data = { per: {}, cum: {} };
    GROUPS.forEach(function (g) { var c = 0; data.per[g[0]] = years.map(function (y) { return per[g[0]][y] || 0; }); data.cum[g[0]] = data.per[g[0]].map(function (v) { c += v; return c; }); });
    return { groups: GROUPS, years: years, data: data };
  }
  function growthChart(G, meta) {
    meta = meta || { noun: 'Structures', note: 'Structures in MemProtMD by the year they were released in the PDB.' };
    var W = 860, H = 300, L = 52, R = 16, T = 14, B = 30, mode = 'cum', on = { all: 1, xray: 1, em: 1, nmr: 1, other: 1 }, anim = null;
    var n = G.years.length;
    function X(i) { return L + i / (n - 1) * (W - L - R); }
    function ymax(m) { var mx = 0; G.groups.forEach(function (g) { if (on[g[0]]) G.data[m][g[0]].forEach(function (v) { mx = Math.max(mx, v); }); }); return nice(mx || 1); }
    function nice(v) { var p = Math.pow(10, Math.floor(Math.log10(v))), f = v / p; return (f <= 1 ? 1 : f <= 2 ? 2 : f <= 2.5 ? 2.5 : f <= 5 ? 5 : 10) * p; }
    function Y(v, ym) { return T + (1 - v / ym) * (H - T - B); }
    function d(vals, ym) { return vals.map(function (v, i) { return (i ? 'L' : 'M') + X(i).toFixed(1) + ',' + Y(v, ym).toFixed(1); }).join(''); }
    function axes(ym) {
      var h = '';
      for (var k = 0; k <= 4; k++) { var v = ym * k / 4, yy = Y(v, ym).toFixed(1); h += '<line class="grid" x1="' + L + '" x2="' + (W - R) + '" y1="' + yy + '" y2="' + yy + '"/><text class="ytick" x="' + (L - 8) + '" y="' + (+yy + 4) + '" text-anchor="end">' + num(v) + '</text>'; }
      return h;
    }
    var xt = ''; G.years.forEach(function (y, i) { if (y % 5 === 0) xt += '<text class="xtick" x="' + X(i) + '" y="' + (H - 8) + '" text-anchor="middle">' + y + '</text><line class="tickm" x1="' + X(i) + '" x2="' + X(i) + '" y1="' + (H - B) + '" y2="' + (H - B + 4) + '"/>'; });
    var ym = ymax(mode);
    var html = '<div class="growth"><div class="head-row" style="margin:0"><div class="chips" role="group" aria-label="Series">' + G.groups.map(function (g) { return '<button type="button" class="chip key g-' + g[0] + '" data-series="' + g[0] + '" aria-pressed="true"><i></i>' + g[1] + '</button>'; }).join('') + '</div>' +
      '<div class="seg" role="group" aria-label="Scale"><button type="button" data-gmode="cum" aria-pressed="true">Cumulative</button><button type="button" data-gmode="per" aria-pressed="false">Per year</button></div></div>' +
      '<div class="gwrap"><svg class="gsvg" viewBox="0 0 ' + W + ' ' + H + '" role="img" aria-label="' + esc(meta.noun) + ' in MemProtMD by year, ' + G.years[0] + ' to ' + G.years[n - 1] + '"><g class="gaxes">' + axes(ym) + '</g>' + xt +
      '<line class="baseline" x1="' + L + '" x2="' + (W - R) + '" y1="' + (H - B) + '" y2="' + (H - B) + '"/>' +
      G.groups.slice().reverse().map(function (g) { return '<path class="gline g-' + g[0] + '" data-series="' + g[0] + '" d="' + d(G.data[mode][g[0]], ym) + '"/>'; }).join('') +
      '<line class="guide" y1="' + T + '" y2="' + (H - B) + '" hidden/>' + G.groups.map(function (g) { return '<circle class="gdot g-' + g[0] + '" r="4" hidden/>'; }).join('') +
      '<rect class="hit" x="' + L + '" y="' + T + '" width="' + (W - L - R) + '" height="' + (H - T - B) + '"/></svg><div class="gtip" hidden></div></div>' +
      '<p class="small muted">' + esc(meta.note) + ' ' + G.years[n - 1] + ' is part of a year.</p></div>';
    function wire(root) {
      var svg = root.querySelector('.gsvg'), tip = root.querySelector('.gtip'), guide = root.querySelector('.guide');
      function redraw(fromMode, fromYm, fromOn) {
        var toYm = ymax(mode), t0 = performance.now(), dur = REDUCE ? 0 : 650;
        root.querySelector('.gaxes').innerHTML = axes(toYm);
        cancelAnimationFrame(anim);
        (function step(now) {
          var k = dur ? Math.min(1, (now - t0) / dur) : 1, e = k < 0.5 ? 2 * k * k : 1 - Math.pow(-2 * k + 2, 2) / 2, yv = fromYm + (toYm - fromYm) * e;
          Array.prototype.forEach.call(root.querySelectorAll('.gline'), function (p) {
            var s = p.getAttribute('data-series'), a = G.data[fromMode][s], b = G.data[mode][s];
            p.setAttribute('d', d(a.map(function (v, i) { return v + (b[i] - v) * e; }), yv));
          });
          if (k < 1) anim = requestAnimationFrame(step);
        })(t0);
        Array.prototype.forEach.call(root.querySelectorAll('.gline'), function (p) { p.classList.toggle('off', !on[p.getAttribute('data-series')]); });
      }
      Array.prototype.forEach.call(root.querySelectorAll('[data-gmode]'), function (b) { b.addEventListener('click', function () {
        var to = b.getAttribute('data-gmode'); if (to === mode) return; var fm = mode, fy = ymax(fm); mode = to;
        Array.prototype.forEach.call(root.querySelectorAll('[data-gmode]'), function (x) { x.setAttribute('aria-pressed', String(x.getAttribute('data-gmode') === to)); });
        redraw(fm, fy); hide();
      }); });
      Array.prototype.forEach.call(root.querySelectorAll('button[data-series]'), function (b) { b.addEventListener('click', function () {
        var sKey = b.getAttribute('data-series'), fy = ymax(mode); on[sKey] = on[sKey] ? 0 : 1; if (!Object.keys(on).some(function (k) { return on[k]; })) on[sKey] = 1;
        b.setAttribute('aria-pressed', String(!!on[sKey])); redraw(mode, fy); hide();
      }); });
      function hide() { guide.setAttribute('hidden', ''); tip.hidden = true; Array.prototype.forEach.call(root.querySelectorAll('.gdot'), function (c) { c.setAttribute('hidden', ''); }); }
      function move(ev) {
        var r = svg.getBoundingClientRect(), sx = (ev.clientX - r.left) / r.width * W, i = Math.max(0, Math.min(n - 1, Math.round((sx - L) / (W - L - R) * (n - 1)))), ymv = ymax(mode);
        guide.removeAttribute('hidden'); guide.setAttribute('x1', X(i)); guide.setAttribute('x2', X(i));
        G.groups.forEach(function (g, gi) { var c = root.querySelectorAll('.gdot')[gi]; if (on[g[0]]) { c.removeAttribute('hidden'); c.setAttribute('cx', X(i)); c.setAttribute('cy', Y(G.data[mode][g[0]][i], ymv)); } else c.setAttribute('hidden', ''); });
        tip.innerHTML = '<b>' + G.years[i] + '</b>' + G.groups.filter(function (g) { return on[g[0]]; }).map(function (g) { return '<span class="g-' + g[0] + '"><i></i>' + g[1] + '<em>' + num(G.data[mode][g[0]][i]) + '</em></span>'; }).join('');
        tip.hidden = false;
        var px = X(i) / W * r.width; tip.style.left = Math.min(Math.max(px + 14, 0), r.width - tip.offsetWidth - 4) + 'px';
        if (px + 14 + tip.offsetWidth > r.width) tip.style.left = Math.max(0, px - tip.offsetWidth - 14) + 'px';
      }
      svg.addEventListener('pointermove', move); svg.addEventListener('pointerdown', move); svg.addEventListener('pointerleave', hide);
      if (!REDUCE) Array.prototype.forEach.call(root.querySelectorAll('.gline'), function (p) { var len = p.getTotalLength(); p.style.strokeDasharray = len; p.style.strokeDashoffset = len; p.getBoundingClientRect(); p.style.transition = 'stroke-dashoffset 1.2s ease-out'; p.style.strokeDashoffset = 0; setTimeout(function () { p.style.transition = ''; p.style.strokeDasharray = ''; p.style.strokeDashoffset = ''; }, 1300); });
    }
    return { html: html, wire: wire };
  }
  var COUNTS = [['structures', 'Structures'], ['sims', 'With a simulation'], ['uniprot', 'Proteins'], ['pfam', 'Pfam families']];
  var COUNT_NOTE = {
    structures: 'Structures in MemProtMD by the year they were released in the PDB, including those built with CCD2MD whose simulation has not been run yet.',
    sims: 'Structures with a MemProtMD simulation, by the year they were released in the PDB. The amino acid statistics further down come from these.',
    uniprot: 'Distinct proteins (UniProt accessions of the chains in the membrane), each counted in the year its first structure was released and under that structure\'s method.',
    pfam: 'Distinct Pfam families with a structure in MemProtMD, each counted in the year its first structure was released and under that structure\'s method. Pfam assignments come from MemProtMD and the RCSB PDB.'
  };
  function growthOf(key, gj) {
    if (key === 'sims') return growth(function (r) { return !PEND[r[0]]; });
    if (key === 'structures' || !gj || !gj[key]) return growth();
    var base = growth(), years = [], data = { per: {}, cum: {} };
    for (var y = gj.years[0]; y <= gj.years[1]; y++) years.push(y);
    base.groups.forEach(function (g) { var c = 0, per = (gj[key].per[g[0]] || []).slice(); data.per[g[0]] = per; data.cum[g[0]] = per.map(function (v) { c += v; return c; }); });
    return { groups: base.groups.map(function (g) { return g[0] === 'all' ? ['all', key === 'uniprot' ? 'All proteins' : 'All Pfam families'] : g; }), years: years, data: data };
  }
  function pageStats() {
    show('stats', '<p class="muted">Loading…</p>', 'Statistics');
    Promise.all([getJSON('data/residues/all.json'), getJSON('data/growth.json').catch(function () { return null; })]).then(function (res) {
      /* the contact tables and depth profiles of every simulation, from the site's own residue build (residues.py) */
      var d = res[0], gj = res[1], bd = d.detail;
      if (route.current !== 'stats') return;
      var GC = growthChart(growth(), { noun: 'Structures', note: COUNT_NOTE.structures });
      var counts = gj ? COUNTS : COUNTS.slice(0, 2), pending = DB.pdb.filter(function (r) { return PEND[r[0]]; }).length;
      var W = 300, H = 170, L = 34, R = 8, T = 8, B = 26, x0 = d.bins[0][0], x1 = d.bins[d.bins.length - 1][1];
      var total = 0; d.groups.forEach(function (g) { Object.keys(g.counts).forEach(function (k) { total += g.counts[k]; }); });
      function series(mode) {
        var out = {};
        d.groups.forEach(function (g) { Object.keys(g.h).forEach(function (aa) { var f = mode === 'abs' ? g.counts[aa] / total * Object.keys(d.groups).length : 1; out[aa] = g.h[aa].map(function (v) { return v * f; }); }); });
        return out;
      }
      var modes = { norm: series('norm'), abs: series('abs') }, mode = 'norm';
      function ymax(m) { var mx = 0; Object.keys(modes[m]).forEach(function (k) { modes[m][k].forEach(function (v) { mx = Math.max(mx, v); }); }); return mx * 1.08; }
      function X(z) { return L + (z - x0) / (x1 - x0) * (W - L - R); }
      function path(vals, ym) {
        return vals.map(function (v, i) { var z = (d.bins[i][0] + d.bins[i][1]) / 2; return (i ? 'L' : 'M') + X(z).toFixed(1) + ',' + (T + (1 - v / ym) * (H - T - B)).toFixed(1); }).join('');
      }
      function axis(ym) {
        var ticks = [0, 0.25, 0.5, 0.75, 1].map(function (f) { return f * ym / 1.08; });
        return ticks.map(function (v) { var y = (T + (1 - v / ym) * (H - T - B)).toFixed(1); return '<line class="grid" x1="' + L + '" x2="' + (W - R) + '" y1="' + y + '" y2="' + y + '"/><text class="ytick" x="' + (L - 5) + '" y="' + (+y + 3) + '" text-anchor="end">' + v.toFixed(3).replace(/^0/, '') + '</text>'; }).join('');
      }
      var cards = d.groups.map(function (g, gi) {
        var aas = Object.keys(g.h), ym = ymax(mode);
        return '<figure class="hcard"><figcaption>' + GROUP_NAMES[gi] + '</figcaption><svg viewBox="0 0 ' + W + ' ' + H + '" role="img" aria-label="Depth distribution of ' + aas.join(', ') + '">' +
          membraneMarks(d, X, T, H - B, X(x0) + 2, X(x1) - 2) +
          '<g class="yaxis">' + axis(ym) + '</g>' +
          [-40, -20, 0, 20, 40].map(function (z) { return '<text class="xtick" x="' + X(z) + '" y="' + (H - B + 13) + '" text-anchor="middle">' + (z < 0 ? '−' + (-z) : z) + '</text>'; }).join('') +
          '<text class="xtick" x="' + (W - R) + '" y="' + (H - 2) + '" text-anchor="end">Å from bilayer centre</text>' +
          aas.map(function (aa, k) { return '<path class="sline s' + (k + 1) + '" data-line="1" data-aa="' + aa + '" d="' + path(modes[mode][aa], ym) + '"><title>' + aa + '</title></path>'; }).join('') +
          '</svg><div class="hlegend">' + aas.map(function (aa, k) { return '<button type="button" class="key s' + (k + 1) + '" data-aa="' + aa + '"><i></i>' + aa + '</button>'; }).join('') + '</div></figure>';
      }).join('');
      show('stats', '<div class="stack-lg"><div class="pagehead"><h1>MemProtMD findings</h1><p class="muted" style="max-width:46rem">Ensemble analysis across every simulation in the database.</p></div>' +
        '<section class="panel stack"><div class="head-row" style="margin:0"><h2>Growth of the database</h2>' + (counts.length > 1 ? '<div class="seg" role="group" aria-label="What to count">' + counts.map(function (c, i) { return '<button type="button" data-count="' + c[0] + '" aria-pressed="' + (i === 0) + '">' + c[1] + '</button>'; }).join('') + '</div>' : '') + '</div>' +
        '<div class="figures"><div><b>' + num(DB.pdb.length) + '</b><span>structures</span></div><div><b>' + num(DB.pdb.length - pending) + '</b><span>with a simulation</span></div>' + (gj ? '<div><b>' + num(gj.uniprot.total) + '</b><span>distinct proteins</span></div><div><b>' + num(gj.pfam.total) + '</b><span>Pfam families</span></div>' : '') + '</div>' +
        '<div id="growth-box">' + GC.html + '</div></section>' +
        '<section class="panel stack cmp-wide"><h2>The entries</h2><p class="small muted" style="max-width:46rem">Select a bar to list its entries, then narrow the list with other filters or download it. Thickness is measured from the ' + num(DB.pdb.length - pending) + ' simulations; values beyond the ends of each scale are counted in the end bars.</p><div class="hists">' + hists(ALL || (ALL = tally(DB.pdb.map(function (r) { return r[0]; })))) + '</div></section>' +
        '<section class="panel stack"><h2>Amino acid interactions</h2><p class="small muted" style="max-width:46rem">How often each amino acid touches solvent, lipid head groups and lipid tails, relative to glycine (0) and scaled so the amino acid with most contact in each row is 100. Teal cells mean more contact than glycine, purple cells less. Select a row to sort the amino acids by it; select it again to reverse. Point at an amino acid in a table or chart to highlight it everywhere on the page.</p>' +
        '<div class="ct-key" aria-hidden="true"><span>Less contact than glycine</span><i></i><span>More</span></div>' +
        '<h3>Overview</h3>' + ctable('ct-over', d.overview) + '<details class="aa-more"><summary>By lipid bead and solvent species, as a table</summary>' + ctable('ct-detail', d.detail) + '</details></section>' + beadPanel(bd) +
        '<section class="panel stack"><div class="head-row" style="margin:0"><h2>Where amino acids sit within membranes</h2>' + '<div class="seg" role="group" aria-label="Scale"><button type="button" data-mode="norm" aria-pressed="true">Normalised</button><button type="button" data-mode="abs" aria-pressed="false">Absolute</button></div></div>' +
        '<p class="small muted" style="max-width:46rem" id="h-note"></p><div class="hgrid">' + cards + '</div></section></div>', 'Statistics');
      GC.wire(app.querySelector('.growth'));
      each('[data-count]', function (b) { b.addEventListener('click', function () {
        var k = b.getAttribute('data-count'), box = document.getElementById('growth-box');
        each('[data-count]', function (x) { x.setAttribute('aria-pressed', String(x === b)); });
        var C = growthChart(growthOf(k, gj), { noun: COUNTS.filter(function (c) { return c[0] === k; })[0][1], note: COUNT_NOTE[k] });
        box.innerHTML = C.html; C.wire(box.querySelector('.growth'));
      }); });
      wireTable('ct-over', d.overview, [2, 1]); wireTable('ct-detail', d.detail, [null, 1]); beadWire(bd);
      var how = d.depth ? ' From the ' + num(d.depth.entries) + ' simulations (' + num(d.depth.proteins) + ' proteins) whose cytoplasmic side UniProt topology decides, turned so it is on the left (the periplasmic side, for outer-membrane proteins). Depth is measured between the lipid head groups beside each residue, so it follows the membrane where it bends or thins, and each residue counts by how exposed it is; each protein counts once.' : '';
      var note = { norm: 'Abundance of each amino acid at each depth, normalised so the area under each line is one. Dotted lines mark the phosphate groups of the lipids next to the protein; the shaded band is the membrane core.' + how, abs: 'Abundance scaled by how common each amino acid is, so commoner residues have larger areas. Dotted lines mark the phosphate groups of the lipids next to the protein; the shaded band is the membrane core.' + how };
      document.getElementById('h-note').textContent = note.norm;
      var anim = null;
      each('[data-mode]', function (b) { b.addEventListener('click', function () {
        var to = b.getAttribute('data-mode'); if (to === mode) return;
        var from = mode, yf = ymax(from), yt = ymax(to), t0 = performance.now(), dur = REDUCE ? 0 : 700; mode = to;
        each('[data-mode]', function (x) { x.setAttribute('aria-pressed', String(x.getAttribute('data-mode') === to)); });
        document.getElementById('h-note').textContent = note[to];
        each('.yaxis', function (g) { g.innerHTML = axis(yt); });
        cancelAnimationFrame(anim);
        (function step(now) {
          var k = dur ? Math.min(1, (now - t0) / dur) : 1, e = k < 0.5 ? 2 * k * k : 1 - Math.pow(-2 * k + 2, 2) / 2;
          each('path.sline', function (p) { var aa = p.getAttribute('data-aa'), a = modes[from][aa], c = modes[to][aa];
            var ym = yf + (yt - yf) * e; p.setAttribute('d', path(a.map(function (v, i) { return v + (c[i] - v) * e; }), ym)); });
          if (k < 1) anim = requestAnimationFrame(step);
        })(t0);
      }); });
      each('[data-aa]', function (e) {
        e.addEventListener('mouseenter', function () { highlight(e.getAttribute('data-aa')); });
        e.addEventListener('mouseleave', function () { highlight(null); });
        e.addEventListener('focus', function () { highlight(e.getAttribute('data-aa')); });
        e.addEventListener('blur', function () { highlight(null); });
      });
    });
  }

  /* ---------- amino acids in a group: the Statistics page's tables and depth profiles for its entries ---------- */
  var AA_DATA = {};
  function aaData(db, acc) {
    var k = db ? db + '/' + enc(acc) : 'all';
    if (!(k in AA_DATA)) AA_DATA[k] = getJSON('data/residues/' + k + '.json').catch(function () { return null; });
    return AA_DATA[k];
  }
  function depthCards(d, all) {
    var W = 300, H = 170, L = 34, R = 8, T = 8, B = 26, x0 = d.bins[0][0], x1 = d.bins[d.bins.length - 1][1];
    function X(z) { return L + (z - x0) / (x1 - x0) * (W - L - R); }
    var allH = {}; if (all) all.groups.forEach(function (g) { Object.keys(g.h).forEach(function (aa) { allH[aa] = g.h[aa]; }); });
    return d.groups.map(function (g) {
      var aas = Object.keys(g.h), ym = 0;
      aas.forEach(function (aa) { g.h[aa].concat(allH[aa] || []).forEach(function (v) { ym = Math.max(ym, v); }); }); ym = ym * 1.08 || 1;
      function path(vals) { return vals.map(function (v, i) { var z = (d.bins[i][0] + d.bins[i][1]) / 2; return (i ? 'L' : 'M') + X(z).toFixed(1) + ',' + (T + (1 - v / ym) * (H - T - B)).toFixed(1); }).join(''); }
      var gi = GROUP_NAMES.length ? d.groups.indexOf(g) : 0, name = (all && all.groups.map(function (x) { return x.desc; }).indexOf(g.desc) >= 0) ? GROUP_NAMES[all.groups.map(function (x) { return x.desc; }).indexOf(g.desc)] || g.desc : g.desc;
      return '<figure class="hcard"><figcaption>' + esc(name) + '</figcaption><svg viewBox="0 0 ' + W + ' ' + H + '" role="img" aria-label="Depth distribution of ' + aas.join(', ') + ' in this group">' +
        membraneMarks(d, X, T, H - B, X(x0) + 2, X(x1) - 2) +
        [-40, -20, 0, 20, 40].map(function (z) { return '<text class="xtick" x="' + X(z) + '" y="' + (H - B + 13) + '" text-anchor="middle">' + (z < 0 ? '−' + (-z) : z) + '</text>'; }).join('') +
        '<text class="xtick" x="' + (W - R) + '" y="' + (H - 2) + '" text-anchor="end">Å from bilayer centre</text>' +
        aas.map(function (aa, k) { return allH[aa] ? '<path class="sline s' + (k + 1) + ' all" data-all="' + aa + '" d="' + path(allH[aa]) + '"/>' : ''; }).join('') +
        aas.map(function (aa, k) { return '<path class="sline s' + (k + 1) + '" data-line="1" data-aa="' + aa + '" d="' + path(g.h[aa]) + '"><title>' + aa + ' (' + num(g.counts[aa]) + ' residues)</title></path>'; }).join('') +
        '</svg><div class="hlegend">' + aas.map(function (aa, k) { return '<button type="button" class="key s' + (k + 1) + '" data-aa="' + aa + '"><i></i>' + aa + '</button>'; }).join('') + '</div></figure>';
    }).join('');
  }
  function aaPanel(d, all, pfx, what) {
    return '<section class="panel stack aa-panel"><h2>Amino acids ' + what + '</h2><p class="small muted" style="max-width:46rem">From the per-residue contacts of ' + num(d.entries) + ' simulation' + (d.entries === 1 ? '' : 's') + ' (' + num(d.residues) + ' residues). Contacts are relative to glycine (0), scaled so the amino acid with most contact in each row is 100: teal means more contact than glycine, purple less. Select a row to sort by it.</p>' +
      '<div class="ct-key" aria-hidden="true"><span>Less contact than glycine</span><i></i><span>More</span></div>' + ctable(pfx + '-over', d.overview) +
      '<details class="aa-more"><summary>By lipid bead and solvent species</summary>' + ctable(pfx + '-detail', d.detail) + '</details>' +
      (d.groups && d.groups.length ? '<h3>Where the amino acids sit</h3><p class="small muted" style="max-width:46rem">Share of each amino acid at each depth' + (all ? '; dashed lines are all of MemProtMD, for comparison. Select an amino acid, here or in the tables above, to set it against all of MemProtMD' : '') + '. Dotted lines mark the lipid phosphates; the shaded band is the membrane core.' +
        (d.depth ? ' From the ' + num(d.depth.entries) + ' simulations here whose cytoplasmic side UniProt topology decides, with that side on the left; each protein counts once.' : '') + '</p>' +
        (all ? '<div class="aa-focus" id="' + pfx + '-focus"></div>' : '') + '<div class="hgrid">' + depthCards(d, all) + '</div>' : '') + '</section>';
  }
  /* one amino acid in this group (solid) against all of MemProtMD (dashed) */
  function aaFocus(d, all, aa) {
    function hmap(x) { var o = {}, n = {}; (x ? x.groups : []).forEach(function (g) { Object.keys(g.h).forEach(function (k) { o[k] = g.h[k]; n[k] = g.counts[k]; }); }); return { h: o, n: n }; }
    var G = hmap(d), A = hmap(all), have = Object.keys(G.h).sort();
    if (!G.h[aa]) aa = have[0];
    var W = 640, H = 230, L = 40, R = 12, T = 10, B = 30, x0 = d.bins[0][0], x1 = d.bins[d.bins.length - 1][1], ym = 0;
    (G.h[aa] || []).concat(A.h[aa] || []).forEach(function (v) { ym = Math.max(ym, v); }); ym = ym * 1.1 || 1;
    function X(z) { return L + (z - x0) / (x1 - x0) * (W - L - R); }
    function Y(v) { return T + (1 - v / ym) * (H - T - B); }
    function path(vals) { return vals.map(function (v, i) { return (i ? 'L' : 'M') + X((d.bins[i][0] + d.bins[i][1]) / 2).toFixed(1) + ',' + Y(v).toFixed(1); }).join(''); }
    function mean(vals) { var s = 0, w = 0; vals.forEach(function (v, i) { var z = Math.abs((d.bins[i][0] + d.bins[i][1]) / 2); s += v * z; w += v; }); return w ? s / w : null; }
    var yt = [0, ym / 2 / 1.1, ym / 1.1].map(function (v) { return v; });
    var mg = mean(G.h[aa]), ma = A.h[aa] ? mean(A.h[aa]) : null;
    return '<div class="aa-chips" role="group" aria-label="Amino acid">' + have.map(function (k) { return '<button type="button" class="chip" data-focus="' + k + '" aria-pressed="' + (k === aa) + '">' + k + '</button>'; }).join('') + '</div>' +
      '<figure class="hcard aa-fig"><figcaption>' + aa + ' at each depth</figcaption><svg viewBox="0 0 ' + W + ' ' + H + '" role="img" aria-label="Depth distribution of ' + aa + ' in this group and in all of MemProtMD">' +
      membraneMarks(d, X, T, H - B, X(x0) + 2, X(x1) - 2) +
      yt.map(function (v) { return '<text class="xtick" x="' + (L - 6) + '" y="' + (Y(v) + 3).toFixed(1) + '" text-anchor="end">' + Math.round(v * 100) + '%</text>'; }).join('') +
      [-40, -20, 0, 20, 40].map(function (z) { return '<text class="xtick" x="' + X(z) + '" y="' + (H - B + 14) + '" text-anchor="middle">' + (z < 0 ? '−' + (-z) : z) + '</text>'; }).join('') +
      '<text class="xtick" x="' + (W - R) + '" y="' + (H - 2) + '" text-anchor="end">Å from bilayer centre</text>' +
      (A.h[aa] ? '<path class="fline all" d="' + path(A.h[aa]) + '"/>' : '') + '<path class="fline" d="' + path(G.h[aa]) + '"/></svg>' +
      '<div class="hlegend"><span class="key"><i></i>This group · ' + num(G.n[aa]) + ' residues' + (mg != null ? ' · on average ' + mg.toFixed(1) + ' Å from the centre' : '') + '</span>' +
      (A.h[aa] ? '<span class="key dashed"><i></i>All of MemProtMD · ' + num(A.n[aa]) + ' residues' + (ma != null ? ' · ' + ma.toFixed(1) + ' Å' : '') + '</span>' : '') + '</div></figure>';
  }
  function aaWire(d, pfx, all) {
    wireTable(pfx + '-over', d.overview, [2, 1]); wireTable(pfx + '-detail', d.detail, [null, 1]);
    var box = document.getElementById(pfx + '-focus');
    function focus(aa) {
      if (!box) return; aaWire.sel = aa;
      box.innerHTML = aaFocus(d, all, aa);
      Array.prototype.forEach.call(box.querySelectorAll('[data-focus]'), function (b) { b.addEventListener('click', function () { focus(b.getAttribute('data-focus')); }); });
    }
    function hl(aa) { highlight(aa); each('.aa-panel [data-all]', function (e) { e.classList.toggle('hl', !!aa && e.getAttribute('data-all') === aa); }); }
    focus(aaWire.sel || 'TRP');
    each('.aa-panel [data-aa]', function (e) {
      e.addEventListener('mouseenter', function () { hl(e.getAttribute('data-aa')); });
      e.addEventListener('mouseleave', function () { hl(null); });
      e.addEventListener('focus', function () { hl(e.getAttribute('data-aa')); });
      e.addEventListener('blur', function () { hl(null); });
      if (box) e.addEventListener('click', function () { focus(e.getAttribute('data-aa')); });
    });
  }

  /* ---------- comparing two entries ---------- */
  /* two Mol* viewers side by side, separate from the entry page's single viewer */
  var CMPV = [];
  function cmpDispose() { CMPV.forEach(function (v) { if (!v) return; v.dead = true; if (v.viewer) { try { v.viewer.dispose(); } catch (e) {} } if (v.src && v.src.blob) URL.revokeObjectURL(v.src.url); }); CMPV = []; }
  function cmpTree(s, flip, pore) {
    var tube = pore && !s.rcsb ? poreShape(pore, flip, 'radius') : [];
    var rep = { kind: 'representation', params: { type: 'cartoon' }, children: [] };
    if (tube.length) rep.children.push({ kind: 'color', params: { color: '#aeb7c6' } }, { kind: 'opacity', params: { opacity: 0.32 } });
    else if (s.ss && (s.ss.h.length || s.ss.s.length)) {
      rep.children.push({ kind: 'color', params: { color: '#dfe4ec' } });
      if (s.ss.h.length) rep.children.push({ kind: 'color', params: { selector: s.ss.h, color: '#2f6fd0' } });
      if (s.ss.s.length) rep.children.push({ kind: 'color', params: { selector: s.ss.s, color: '#17946b' } });
    } else rep.children.push({ kind: 'color', params: { color: CHAIN_COLS[0] } });
    var prot = { kind: 'component', params: { selector: 'protein' }, children: [rep] }, kids = [];
    /* turned 180° about the viewing direction's vertical axis, as the flipped image is */
    if (flip) kids.push({ kind: 'transform', params: { rotation: [-1, 0, 0, 0, 1, 0, 0, 0, -1] } });
    if (!s.rcsb) prot.children.push({ kind: 'focus', params: { direction: [0, 1, 0], up: [0, 0, 1], radius_factor: 1.15 } });
    kids.push(prot);
    if (s.rcsb) kids.push({ kind: 'component', params: { selector: 'ligand' }, children: [{ kind: 'representation', params: { type: 'ball_and_stick' }, children: [{ kind: 'color', params: { color: '#8a94a8' } }] }] });
    else kids.push({ kind: 'component', params: { selector: ['DPPC', 'DPP'].map(function (n) { return { label_comp_id: n, type_symbol: 'P' }; }) }, children: [{ kind: 'representation', params: { type: 'spacefill', size_factor: 0.85 }, children: [{ kind: 'color', params: { color: '#e0a526' } }] }] });
    return { metadata: { version: '1' }, root: { kind: 'root', children: [{ kind: 'canvas', params: { background_color: '#ffffff' } },
      { kind: 'download', params: { url: s.url }, children: [{ kind: 'parse', params: { format: s.format }, children: [{ kind: 'structure', params: { type: 'model' }, children: kids }] }] }].concat(tube) } };
  }
  function cmpCam(v) { try { v.viewer.plugin.canvas3d.setProps({ camera: { mode: MOL.cam ? 'perspective' : 'orthographic' } }); } catch (e) {} }
  function cmpPaint(v, flip, pore) {
    if (!v.viewer) return Promise.resolve();
    return v.viewer.loadMvsData(JSON.stringify(cmpTree(v.src, flip, pore)), 'mvsj', { doNotReportErrors: true })
      .then(function () { if (!v.dead) return molHideGaps(v.viewer); })
      .then(function () { if (!v.dead) { cmpCam(v); v.status.hidden = true; } })
      .catch(function () { if (!v.dead) { v.status.textContent = 'The 3D view could not be loaded.'; v.status.hidden = false; } });
  }
  /* rotating one view turns the other the same way, each about its own centre */
  function cmpLink(i, link) {
    var v = CMPV[i];
    try {
      v.viewer.plugin.canvas3d.camera.changed.subscribe(function () {
        var o = CMPV[1 - i];
        if (!link() || v.syncing || !o || !o.viewer || o.dead) return;
        var a = v.viewer.plugin.canvas3d.camera.getSnapshot(), oc = o.viewer.plugin.canvas3d.camera, b = oc.getSnapshot();
        var d = [a.position[0] - a.target[0], a.position[1] - a.target[1], a.position[2] - a.target[2]], la = Math.hypot(d[0], d[1], d[2]);
        var lb = Math.hypot(b.position[0] - b.target[0], b.position[1] - b.target[1], b.position[2] - b.target[2]);
        if (!la || !lb) return;
        var pos = [b.target[0] + d[0] / la * lb, b.target[1] + d[1] / la * lb, b.target[2] + d[2] / la * lb];
        o.syncing = true;
        try { oc.setState({ position: pos, up: [a.up[0], a.up[1], a.up[2]] }, 0); o.viewer.plugin.canvas3d.requestDraw(); } catch (e) {}
        o.syncing = false;
      });
    } catch (e) {}
  }
  function cmpOpen(i, p, el, flip, link, pore) {
    var v = CMPV[i] = { viewer: null, src: null, dead: false };
    el.classList.add('is-3d');
    el.innerHTML = '<div class="molview"><div class="mol-canvas" role="img" aria-label="Interactive 3D view of ' + esc(PID(p)) + ' in its simulated bilayer"></div><div class="mol-status">Loading the 3D viewer…</div></div>';
    var stat = el.querySelector('.mol-status');
    v.status = stat;
    Promise.all([loadMolstar(), PEND[p] ? pendingSource(v, p) : molSource(p, simBase(p))]).then(function (r) {
      if (v.dead) { if (r[1].blob) URL.revokeObjectURL(r[1].url); return; }
      v.src = r[1];
      return r[0].Viewer.create(el.querySelector('.mol-canvas'), {
        layoutIsExpanded: false, layoutShowControls: false, layoutShowRemoteState: false, layoutShowSequence: false, layoutShowLog: false, layoutShowLeftPanel: false,
        viewportShowExpand: true, viewportShowSelectionMode: false, viewportShowAnimation: false, viewportShowTrajectoryControls: false, viewportShowSettings: false,
        viewportShowControls: false, viewportBackgroundColor: '#ffffff', pdbProvider: 'rcsb', collapseLeftPanel: true
      }).then(function (vw) {
        if (v.dead) { vw.dispose(); return; }
        molShortLabels(vw); v.viewer = vw; cmpCam(v);
        return vw.loadMvsData(JSON.stringify(cmpTree(v.src, flip(), pore())), 'mvsj', { doNotReportErrors: true })
          .then(function () { if (!v.dead) return molHideGaps(vw); })
          .then(function () { if (!v.dead) { cmpCam(v); stat.hidden = true; cmpLink(i, link); } });
      });
    }).catch(function () { if (!v.dead) stat.textContent = 'The 3D view could not be loaded.'; });
  }
  var CMP_METRICS = [['z', 'Depth', 'Å from the bilayer centre'], ['group=Tail', 'Tails', 'share of the simulation in contact with lipid tails'], ['group=Head', 'Heads', 'share of the simulation in contact with lipid head groups'], ['group=Solvent', 'Solvent', 'share of the simulation in contact with water and ions']];
  /* open and closed forms of a channel, by the width of the path (pairs.py) */
  var PAIRS = null;
  function loadPairs() { return PAIRS || (PAIRS = getJSON('data/lumens/pairs.json').catch(function () { return { pairs: [], min: {} }; })); }
  function widthOf(v) { return v < 0.05 ? 'closes completely' : 'narrowest ' + v.toFixed(1) + ' Å'; }
  /* the other form of an entry: [entry, 'open' or 'closed'], or null */
  function otherForm(D, p) {
    var x = D.pairs.filter(function (q) { return q[1] === p || q[2] === p; })[0]; if (x) return x[1] === p ? [x[2], 'open'] : [x[1], 'closed'];
    var r = D.min[p]; if (r == null) return null;
    var same = sameProtein(p); x = D.pairs.filter(function (q) { return same.indexOf(q[1]) >= 0 && same.indexOf(q[2]) >= 0; })[0];
    return !x ? null : D.min[x[2]] - r >= 1 && r < 1.4 ? [x[2], 'open'] : r - D.min[x[1]] >= 1 && r >= 1.4 ? [x[1], 'closed'] : null;
  }
  function pagePairs() {
    show(null, '<p class="muted">Loading…</p>', 'Open and closed channels');
    loadPairs().then(function (D) {
      if (route.current !== 'compare') return;
      function one(p) { return '<a href="' + refHref('PDB', p) + '"><b>' + PID(p) + '</b></a> <span class="small muted">' + D.min[p].toFixed(1) + ' Å</span><div class="small muted">' + ttl(pdbTitle(byId[p][1], p)) + '</div>'; }
      var L = D.pairs.filter(function (q) { return byId[q[1]] && byId[q[2]]; });
      show(null, '<div class="stack-lg"><div class="pagehead">' + crumbs([['Home', href('home')], ['Open and closed channels', null]]) + '<h1>Open and closed channels</h1></div>' +
        '<section class="panel stack"><p style="max-width:46rem">' + num(L.length) + ' channels with one structure whose permeation path is too narrow or too greasy for water, and another that is at least 1 Å wider and lets water through. Radii are at the narrowest point, leaving out any selectivity filter.</p>' +
        '<p class="small muted" style="max-width:46rem">Chosen by the width of the path that MemPore finds, not from the papers, so check them before calling a structure open or closed. Pairs are left out where the residues that close the pore are missing from the wider structure. Mutants and bound ligands are not left out.</p>' +
        (L.length ? '<div class="scroll"><table class="tbl pair-tbl"><thead><tr><th>Closed</th><th>Open</th></tr></thead><tbody>' + L.map(function (q) { return '<tr><td>' + one(q[1]) + '</td><td>' + one(q[2]) + '<a class="small" href="' + href('compare/' + q[1] + '/' + q[2]) + '">Compare the two</a></td></tr>'; }).join('') + '</tbody></table></div>' : '<p>None have been found yet.</p>') + '</section></div>', 'Open and closed channels');
    });
  }
  /* two paths on one depth axis, each drawn either side of its middle */
  function poreBoth(P, pores, flips) {
    var S = 6, sets = pores.map(function (q, i) { return q.r.map(function (r, k) { return r == null ? null : [r, (q.z0 + k * q.dz) * (flips[i] ? -1 : 1)]; }).filter(Boolean).sort(function (x, y) { return y[1] - x[1]; }); });
    var all = sets[0].concat(sets[1]), zm = Math.max(21, Math.max.apply(null, all.map(function (q) { return Math.abs(q[1]); })) + 2), mx = Math.min(16, Math.max(5, Math.max.apply(null, all.map(function (q) { return q[0]; })))), cx = 60 + mx * S, W = cx + mx * S + 24, H = 2 * zm * S + 34;
    function X(r) { return (cx + Math.max(-mx, Math.min(mx, r)) * S).toFixed(1); } function Y(z) { return (14 + (zm - z) * S).toFixed(1); }
    return '<div class="scroll"><svg class="pore cmp-pore" viewBox="0 0 ' + W + ' ' + H + '" width="' + W + '" height="' + H + '" role="img" aria-label="Radius of the permeation path at each depth, ' + esc(PID(P[0]) + ' and ' + PID(P[1])) + '">' +
      '<rect x="44" y="' + Y(20) + '" width="' + (2 * mx * S + 32) + '" height="' + 40 * S + '" fill="var(--tint)"/>' +
      sets.map(function (pts, i) { return '<path class="cmp-' + (i ? 'b' : 'a') + '" d="M' + pts.map(function (q) { return X(-q[0]) + ',' + Y(q[1]); }).join(' L') + ' L' + pts.slice().reverse().map(function (q) { return X(q[0]) + ',' + Y(q[1]); }).join(' L') + ' Z"/>'; }).join('') +
      '<g font-size="11" fill="var(--muted)">' + [-20, -10, 0, 10, 20].map(function (z) { return '<text x="38" y="' + (+Y(z) + 4) + '" text-anchor="end">' + (z > 0 ? '+' : z < 0 ? '−' : '') + Math.abs(z) + '</text>'; }).join('') +
      '<line x1="' + X(-5) + '" x2="' + X(5) + '" y1="' + (H - 12) + '" y2="' + (H - 12) + '" stroke="currentColor"/><text x="' + cx + '" y="' + (H - 1) + '" text-anchor="middle">10 Å</text></g></svg></div>';
  }
  function pageCompare(a, b) {
    a = (a || '').toLowerCase(); b = (b || '').toLowerCase();
    if (!byId[a]) return notFound('PDB ' + PID(a));
    var same = sameProtein(a);
    function head() { return '<div class="pagehead">' + crumbs([['Home', href('home')], ['PDB ' + PID(a), refHref('PDB', a)], ['Compare', null]]) + '<h1>Compare ' + PID(a) + (b && byId[b] ? ' and ' + PID(b) : ' with another entry') + '</h1></div>'; }
    function picker() {
      return '<section class="panel stack"><label class="eyebrow" for="cmp-q">' + (b ? 'Compare ' + PID(a) + ' with a different entry' : 'Choose an entry to compare with ' + PID(a)) + '</label>' +
        '<div class="au-search"><input class="field" id="cmp-q" type="search" placeholder="PDB code, e.g. 5t1a" autocomplete="off" maxlength="4"><div class="pop" id="cmp-pop" hidden></div></div>' +
        (same.length ? '<p class="small muted">Other structures of the same protein</p><div class="chips">' + same.slice(0, 30).map(function (p) { return '<a class="chip" data-form="' + p + '" href="' + href('compare/' + a + '/' + p) + '" title="' + esc(plain(byId[p][1])) + '">' + PID(p) + ' · ' + esc((byId[p][3] || '').replace(' DIFFRACTION', '').replace('ELECTRON MICROSCOPY', 'EM').toLowerCase()) + (byId[p][4] ? ' ' + byId[p][4] + ' Å' : '') + '</a>'; }).join('') + '</div>' : '') + '</section>';
    }
    function wirePicker() {
      loadPairs().then(function (D) {
        var o = otherForm(D, a);
        each('[data-form]', function (x) {
          var p = x.getAttribute('data-form'); if (D.min[p] == null) return;
          x.appendChild(document.createTextNode(' · ' + widthOf(D.min[p]))); if (o && o[0] === p) { x.insertAdjacentHTML('afterbegin', '<b>' + (o[1] === 'open' ? 'Open form' : 'Closed form') + ':</b>&nbsp;'); x.parentNode.insertBefore(x, x.parentNode.firstChild); }
        });
      });
      var inp = document.getElementById('cmp-q'), pop = document.getElementById('cmp-pop'); if (!inp) return;
      inp.addEventListener('input', function () {
        var q = inp.value.trim().toLowerCase(), hits = q ? DB.pdb.filter(function (r) { return (r[0].indexOf(q) === 0 || (altId(r[0]) || '').indexOf(q) === 0) && r[0] !== a; }).slice(0, 8) : [];
        pop.innerHTML = hits.map(function (r) { return '<a href="' + href('compare/' + a + '/' + r[0]) + '">' + PID(r[0]) + ' <span class="muted">' + esc(plain(r[1]).slice(0, 48)) + '</span></a>'; }).join('');
        pop.hidden = !hits.length;
      });
      inp.addEventListener('keydown', function (e) { var q = canonId(inp.value.trim()); if (e.key === 'Enter' && byId[q]) location.hash = href('compare/' + a + '/' + q); });
      inp.addEventListener('blur', function () { setTimeout(function () { pop.hidden = true; }, 200); });
    }
    if (!b || !byId[b]) { show(null, '<div class="stack-lg">' + head() + picker() + '</div>', 'Compare ' + PID(a)); wirePicker(); return; }
    var P = [a, b], baseOf = function (p) { return simBase(p); };
    var structs = '<section class="panel stack"><h2>Structures</h2><div class="cmp-structs">' + P.map(function (p, i) {
      return '<figure class="cmp-struct"><div class="well herowell" id="cmp-mol-' + i + '"><img class="heroimg' + (isFlip(p) ? ' flipped' : '') + '" src="' + (imgUrl('pdbhero', p) || PH) + '"' + fbAttr('pdbhero', p) + ' alt="' + esc(PID(p)) + ' in its simulated bilayer" onerror="mpmFb(this)"></div>' +
        '<figcaption><a href="' + refHref('PDB', p) + '"><b>' + PID(p) + '</b></a><div class="btns"><button type="button" class="btn ghost" data-cmp3d="' + i + '">3D view</button><button type="button" class="btn ghost" data-cmpflip="' + i + '" aria-pressed="' + isFlip(p) + '">' + FLIP_ICO + 'Flip</button></div></figcaption></figure>';
    }).join('') + '</div><div class="cmp-tools"><label class="small"><input type="checkbox" id="cmp-link" checked> Turn the 3D views together</label><label class="small" id="cmp-pore-l" hidden><input type="checkbox" id="cmp-pore" checked> Show the permeation paths in 3D</label></div>' +
      '<p class="small muted">If one structure sits upside down in its membrane, Flip turns it over everywhere: the picture, the 3D view, the plots and the topology, here and on its entry page. Your choice is remembered in this browser.</p></section>';
    show(null, '<div class="stack-lg">' + head() + structs + '<div id="cmp-body"><p class="muted">Loading both entries…</p></div>' + picker() + '</div>', 'Compare ' + PID(a) + ' and ' + PID(b));
    wirePicker();
    var st = { metric: 0, ch: [null, null], ov: 2, flip: [isFlip(a), isFlip(b)], link: true, d3: [false, false], view: 'topo', zoom: {}, alnOv: 2, alnTrack: true, pairs: {}, pore: true, lum: [{}, {}] };
    function showPore(i) { return st.pore && st.lum[i].pore && st.lum[i].pore.way ? st.lum[i].pore : null; }
    Promise.all(P.map(function (p) { return getJSON('data/entries/' + p + '.json').catch(function () { return null; }); }).concat(P.map(function (p) { return chainData(baseOf(p)); }), P.map(lumData))).then(function (res) {
      var rec = res.slice(0, 2), dat = res.slice(2, 4), host = document.getElementById('cmp-body');
      st.lum = res.slice(4).map(function (d, i) { return d && d.pore ? d : dat[i] && dat[i].pore ? { pore: dat[i].pore } : {}; });
      if (!host || route.current !== 'compare/' + a + '/' + b) return;
      function obj(v) { if (v && typeof v === 'object') return v; try { return JSON.parse(String(v).replace(/'/g, '"').replace(/\bTrue\b/g, 'true').replace(/\bFalse\b/g, 'false').replace(/\bNone\b/g, 'null')); } catch (e) { return {}; } }
      var sims = rec.map(function (r) { return (r && r.sim) || {}; }), th = sims.map(function (s, i) { return dat[i] && dat[i].snapshot ? dat[i].th : obj(s.thinning); }), val = sims.map(function (s) { return obj(s.sim_validate); });
      var chainsOf = sims.map(function (s, i) { var c = dat[i] && dat[i].snapshot ? dat[i].chains : null; if (c) return c; c = obj(s.chains); return Array.isArray(c) ? c : []; });
      function chainIds(i) { var d = dat[i]; if (!d || !d.csv) return []; var seen = {}, out = []; d.csv.rows.forEach(function (r) { if (!seen[r.chainID]) { seen[r.chainID] = 1; out.push(r.chainID); } }); return out; }
      var ids = [chainIds(0), chainIds(1)];
      [0, 1].forEach(function (i) { var m = chainsOf[i].filter(function (c) { return c.type === 'membrane spanning'; })[0]; st.ch[i] = m && ids[i].indexOf(m.chainID) >= 0 ? m.chainID : ids[i][0] || null; });
      function rowsOf(i) {
        var d = dat[i], rows = d && d.csv ? chainRows(d.csv.rows, st.ch[i]) : [];
        return st.flip[i] ? flipRows(rows) : rows;
      }
      function thOf(i) { return st.flip[i] ? flipTh(th[i]) : th[i]; }
      function tm(i, k) { return chainsOf[i].reduce(function (s, c) { return s + (+c[k] || 0); }, 0); }
      function f1(v) { return v == null || isNaN(v) ? '–' : (+v).toFixed(1); }
      function metricsTable() {
        var R = [['Released', function (i) { return esc(byId[P[i]][5] || '–'); }], ['Method', function (i) { return esc(byId[P[i]][3] || '–'); }], ['Resolution (Å)', function (i) { return byId[P[i]][4] ? byId[P[i]][4] : '–'; }],
          ['Bilayer thickness next to the protein (Å)', function (i) { return th[i].snapshot ? '–' : f1(th[i].annular_thickness); }], ['Bilayer thickness away from it (Å)', function (i) { return th[i].snapshot ? '–' : f1(th[i].bulk_thickness); }],
          ['Thickness change (Å)', function (i) { return f1(th[i].thickness_diff); }], ['Membrane-spanning helices', function (i) { return tm(i, 'tm_alpha'); }], ['Membrane-spanning strands', function (i) { return tm(i, 'tm_beta'); }],
          ['Chosen chain: TM helices, half helices, TM strands', function (i) { var rr = rowsOf(i); if (!rr.length) return '–'; var sp = tmSpans(rr, thOf(i)); return esc(st.ch[i]) + ': ' + sp.filter(function (t) { return t.k === 'H' && !t.half; }).length + ', ' + sp.filter(function (t) { return t.half; }).length + ', ' + sp.filter(function (t) { return t.k === 'E'; }).length; }],
          ['Sequence identity of the chosen chains', function (i) { var pr = pair(); return pr ? Math.round(100 * pr.same / Math.max(1, pr.both)) + '% over ' + num(pr.both) + ' residues' : '–'; }],
          ['Protein residues simulated', function (i) { return val[i].n_protein_residues != null ? num(val[i].n_protein_residues) : '–'; }], ['Lipids', function (i) { return val[i].n_lipid_molecules != null ? num(val[i].n_lipid_molecules) : '–'; }]];
        return '<div class="scroll"><table class="tbl cmp-tbl"><thead><tr><th></th>' + P.map(function (p) { return '<th><a href="' + refHref('PDB', p) + '">' + PID(p) + '</a><div class="small muted">' + ttl(pdbTitle(byId[p][1], p)) + '</div></th>'; }).join('') + '</tr></thead><tbody>' +
          R.map(function (r) { return '<tr><th scope="row">' + r[0] + '</th><td>' + r[1](0) + '</td><td>' + r[1](1) + '</td></tr>'; }).join('') + '</tbody></table></div>';
      }
      function lineChart() {
        var m = CMP_METRICS[st.metric], A = rowsOf(0), Bv = rowsOf(1), key = m[0], pr = pair();
        var all = A.concat(Bv); if (!all.length || !pr) return '<p class="small muted">The per-residue files for these chains could not be loaded from file storage.</p>';
        /* residues are placed along the sequence alignment, so different proteins line up too */
        var al = pr.al, W = 1000, H = 260, L = 46, Rr = 12, T = 12, Bb = 30, isZ = key === 'z';
        /* sequences too different to align: each chain spread over the full width instead */
        if (pr.weak) { var NA = A.length, NB = Bv.length, NN = Math.max(NA, NB); al = []; for (var q = 0; q < NN; q++) al.push([-1, -1]); for (q = 0; q < NA; q++) al[Math.round(q * (NN - 1) / Math.max(1, NA - 1))][0] = q; for (q = 0; q < NB; q++) al[Math.round(q * (NN - 1) / Math.max(1, NB - 1))][1] = q; }
        var n = al.length;
        var vals = all.map(function (r) { return +r[key] || 0; }), y0 = isZ ? Math.min(-30, Math.min.apply(null, vals)) : 0, y1 = isZ ? Math.max(30, Math.max.apply(null, vals)) : 1;
        function X(c) { return L + c / Math.max(1, n - 1) * (W - L - Rr); }
        function Y(v) { return T + (1 - (v - y0) / (y1 - y0)) * (H - T - Bb); }
        function line(rows, s2) { var d = '', pen = false; al.forEach(function (p, c) { var i = p[s2]; if (i < 0) { if (!pr.weak) pen = false; return; } d += (pen ? 'L' : 'M') + X(c).toFixed(1) + ',' + Y(+rows[i][key] || 0).toFixed(1); pen = true; }); return d; }
        var ticks = [], step = A.length > 600 ? 100 : 50;
        al.forEach(function (p, c) { if (p[0] >= 0) { var nn = +A[p[0]].resSeq; if (nn % step === 0) ticks.push([c, nn]); } });
        var yt = isZ ? [-40, -20, 0, 20, 40].filter(function (v) { return v >= y0 && v <= y1; }) : [0, 0.25, 0.5, 0.75, 1];
        return '<div class="scroll"><svg class="cmp-chart" viewBox="0 0 ' + W + ' ' + H + '" role="img" aria-label="' + m[1] + ' along chains ' + esc(st.ch[0] + ' and ' + st.ch[1]) + '">' +
          (isZ ? '<rect class="band" x="' + L + '" width="' + (W - L - Rr) + '" y="' + Y(20) + '" height="' + (Y(-20) - Y(20)) + '"/>' : '') +
          yt.map(function (v) { return '<line class="grid" x1="' + L + '" x2="' + (W - Rr) + '" y1="' + Y(v).toFixed(1) + '" y2="' + Y(v).toFixed(1) + '"/><text class="ytick" x="' + (L - 6) + '" y="' + (Y(v) + 4).toFixed(1) + '" text-anchor="end">' + (isZ ? (v > 0 ? '+' : '') + v : Math.round(v * 100) + '%') + '</text>'; }).join('') +
          ticks.map(function (t) { return '<text class="xtick" x="' + X(t[0]).toFixed(1) + '" y="' + (H - 10) + '" text-anchor="middle">' + t[1] + '</text>'; }).join('') +
          '<path class="cmp-a" d="' + line(A, 0) + '"/><path class="cmp-b" d="' + line(Bv, 1) + '"/></svg></div>' +
          '<div class="legend"><span><i class="cmp-ka"></i>' + PID(a) + ' chain ' + esc(st.ch[0]) + (st.flip[0] ? ' (flipped)' : '') + '</span><span><i class="cmp-kb"></i>' + PID(b) + ' chain ' + esc(st.ch[1]) + (st.flip[1] ? ' (flipped)' : '') + '</span></div>' +
          '<p class="small muted">' + (dat[0].snapshot || dat[1].snapshot ? (isZ ? '' : 'For ' + P.filter(function (p, i) { return dat[i].snapshot; }).map(PID).join(' and ') + ', which has no simulation yet, values are closeness in the starting snapshot and cannot be compared with contact times. ') : '') + m[1] + ': ' + m[2] + (pr.weak ? '. The two sequences share too little to align, so each chain is spread over the full width, numbered by ' + PID(a) + ' chain ' + esc(st.ch[0]) + '.</p>' : '. Residues are placed along the sequence alignment below (' + Math.round(100 * pr.same / Math.max(1, pr.both)) + '% identical over ' + num(pr.both) + ' aligned residues), numbered by ' + PID(a) + ' chain ' + esc(st.ch[0]) + '; gaps break the lines.</p>');
      }
      /* the same way up? judged by how deep each residue sits in both */
      function upsideDown() {
        var A = rowsOf(0), Bv = rowsOf(1), pr = pair(), x = [], y = []; if (!pr || pr.weak) return false;
        pr.al.forEach(function (q) { if (q[0] < 0 || q[1] < 0) return; var u = parseFloat(A[q[0]].z), v = parseFloat(Bv[q[1]].z); if (isFinite(u) && isFinite(v)) { x.push(u); y.push(v); } });
        if (x.length < 30) return false;
        var mean = function (v) { return v.reduce(function (s, q) { return s + q; }, 0) / v.length; }, mx = mean(x), my = mean(y);
        return x.reduce(function (s, q, i) { return s + (q - mx) * (y[i] - my); }, 0) < 0;
      }
      function porePanel() {
        var L = st.lum.map(function (d) { return d.pore; }); if (!L[0] || !L[1]) return '';
        var turned = upsideDown(), fl = [st.flip[0], turned ? !st.flip[1] : st.flip[1]], pr = pair(), miss = '';
        /* do the residues that narrow one pore exist in the other? */
        var lo = L[0].min <= L[1].min ? 0 : 1, hi = 1 - lo;
        if (L[hi].min - L[lo].min >= 0.5 && pr && !pr.weak) {
          var rs = rowsOf(lo), at = {}; pr.al.forEach(function (q) { if (q[lo] >= 0) at[q[lo]] = q[hi]; });
          var gone = (L[lo].line || []).filter(function (l) { var x = l.split(' '); return rs.some(function (r, i) { return r.resSeq === x[1] && r.resName === String(x[0]).toUpperCase() && at[i] === -1; }); });
          if (gone.length) miss = '<p><b>This may not be an opening.</b> ' + esc(gone.join(', ')) + ', which narrow' + (gone.length > 1 ? '' : 's') + ' the path of ' + PID(P[lo]) + ', ' + (gone.length > 1 ? 'are' : 'is') + ' missing from ' + PID(P[hi]) + '.</p>';
        }
        var starts = [0, 1].map(function (i) { var n = rowsOf(i).map(function (r) { return parseInt(r.resSeq, 10); }).filter(function (x) { return x > 0; }); return n.length ? Math.min.apply(null, n) : 0; });
        if (!miss && L[hi].min - L[lo].min >= 0.5 && pr && !pr.weak && starts[lo] + 5 < starts[hi] && starts[hi] <= 60)
          miss = '<p><b>This may not be an opening.</b> The chain of ' + PID(P[hi]) + ' starts at residue ' + starts[hi] + ', and in some channels the residues before that line the pore. ' + PID(P[lo]) + ' starts at ' + starts[lo] + '.</p>';
        function state(q) { return q.min < 1.4 ? 'too narrow for water' : q.dewet && q.dewet.dry ? 'wide enough for water, but too greasy to let it in' : 'wide enough for water'; }
        return '<section class="panel stack" id="cmp-pores"><h2>Permeation paths</h2><ul class="stack">' + P.map(function (p, i) {
          var q = L[i], z = q.at * (fl[i] ? -1 : 1);
          return '<li><i class="cmp-k' + (i ? 'b' : 'a') + '"></i> <b>' + PID(p) + '</b>: ' + (q.min < 0.05 ? 'closes completely' : 'narrows to a radius of <b>' + q.min.toFixed(1) + ' Å</b>') + ' at ' + esc((q.line || []).join(', ')) + ', ' + (Math.abs(z) < 1 ? 'at the membrane’s centre' : Math.abs(z).toFixed(0) + ' Å ' + (z > 0 ? 'above' : 'below') + ' the membrane’s centre') + '. ' + state(q).replace(/^./, function (c) { return c.toUpperCase(); }) + '.</li>'; }).join('') + '</ul>' + miss +
          poreBoth(P, L, fl) + '<p class="small"><a href="' + href('compare') + '">All open and closed channels</a></p>' + more('<p>MemPore. The radius of each path, drawn either side of its middle, against depth in Å from the membrane’s centre. ' + (turned ? PID(b) + ' sits the other way up in its membrane, so its path is turned over here. ' : '') +
          'Any selectivity filter is drawn but left out of the narrowest radius. A width shows whether water would fit, not which state the authors assigned.</p>') + '</section>';
      }
      /* the two chosen chains aligned by sequence, once per choice of chains and flips */
      function pair() {
        var k = st.ch.join('|') + '|' + st.flip.join('|');
        if (!st.pairs[k]) { var A = rowsOf(0), Bv = rowsOf(1); st.pairs[k] = A.length && Bv.length ? pairData(P, st.ch, [A, Bv], [thOf(0), thOf(1)]) : null; }
        return st.pairs[k];
      }
      function views() {
        var v = [['topo', 'Topology']], tmOk = [0, 1].some(function (i) { var rr = rowsOf(i); return rr.length && tmSpans(rr, thOf(i)).some(function (t) { return !t.half; }); });
        if (tmOk) v.push(['snake', 'Snake plot'], ['wheel', 'Top view']);
        if (!v.some(function (x) { return x[0] === st.view; })) st.view = 'topo';
        return v;
      }
      function plot(i) {
        var rows = rowsOf(i), thi = thOf(i), ovk = OVERLAYS[st.ov][1], svg = '';
        if (st.view === 'topo') { var ct = null; try { ct = rows.length ? topoBuild(rows, thi && thi.bulk_mid != null ? +thi.bulk_mid : 0) : null; } catch (e) { ct = null; } if (ct && ct.segments && ct.segments.length) svg = topoSvg(ct, rows, thi, ovk, null); }
        else if (rows.length && tmSpans(rows, thi).some(function (t) { return !t.half; })) svg = st.view === 'snake' ? snakeSvg(rows, thi, ovk, null) : wheelSvg(rows, ovk, null, thi);
        return '<h3>' + PID(P[i]) + ' chain ' + esc(st.ch[i]) + (dat[i] && dat[i].snapshot ? ' <span class="small muted">(starting snapshot: colours show closeness, not contact over time)</span>' : '') + (st.flip[i] ? ' <span class="small muted">(flipped)</span>' : '') + '</h3>' + (svg ? '<div class="topo-box scroll" data-cmpbox="' + i + '">' + svg + '</div>' : '<p class="small muted">No ' + (st.view === 'topo' ? 'topology' : 'membrane-spanning elements') + ' for this chain.</p>');
      }
      /* each plot: zoom, a download menu and residue cards */
      function wirePlots() {
        var pop = document.getElementById('res-pop');
        if (!pop) { pop = document.createElement('div'); pop.id = 'res-pop'; pop.className = 'res-pop'; pop.setAttribute('role', 'status'); document.body.appendChild(pop); }
        pop.hidden = true;
        Array.prototype.forEach.call(host.querySelectorAll('[data-cmpbox]'), function (box) {
          var i = +box.getAttribute('data-cmpbox'), rows = rowsOf(i), spans = tmSpans(rows, thOf(i)), svgEl = box.querySelector('svg');
          zoomBox(box, st.zoom[st.view + i] || (st.zoom[st.view + i] = {}));
          var zc = box.previousElementSibling;
          if (svgEl && zc && zc.classList.contains('zoom-ctl')) {
            var vname = { topo: 'Topology', snake: 'Snake plot', wheel: 'Top view' }[st.view], oname = OVERLAYS[st.ov][0], ovk = OVERLAYS[st.ov][1];
            var meta = { title: PID(P[i]) + ' chain ' + st.ch[i] + ' \u00b7 ' + vname, sub: (PROPS[ovk] ? 'Coloured by ' + PROPS[ovk].text : ovk ? 'Coloured by ' + oname.toLowerCase() + ' contact' : 'Coloured by secondary structure') + (st.view === 'wheel' ? ' \u00b7 viewed from the upper leaflet' : '') + ' \u00b7 MemProtMD coarse-grained simulation in a DPPC bilayer',
              url: 'stansfeldlab.github.io/memprotmd/#/ref/PDB/' + P[i] + '/chain/' + st.ch[i], file: P[i] + '_' + st.ch[i] + '_' + slug(vname) + '_' + slug(oname), key: PROPS[ovk] ? ovk : ovk ? 'heat' : (st.view === 'topo' ? null : 'ss'), keyLabel: PROPS[ovk] ? oname : ovk ? oname + ' contact' : '', read: st.view === 'topo' ? 0.2 : 0.16 };
            var lay = plotLayout(svgEl, true, meta.read), items = [['Plot as SVG', function () { plotSvgFile(svgEl, meta); }], ['Plot as PDF, one A4 page', function () { return plotPdfFile(svgEl, meta, false); }]];
            if (lay.n > 1) items.push(['Plot as PDF, ' + lay.n + ' A4 pages at a readable size', function () { return plotPdfFile(svgEl, meta, true); }]);
            var w = document.createElement('div'); w.innerHTML = dlMenu(items); zc.insertBefore(w.firstChild, zc.firstChild); dlWire(zc, items);
          }
          Array.prototype.forEach.call(box.querySelectorAll('.sn-r'), function (e) {
            e.addEventListener('mouseenter', function () {
              var k = +e.getAttribute('data-res').split('-')[0], c = e.querySelector('circle').getBoundingClientRect(); rows[k]._i = k;
              pop.innerHTML = resCard(rows[k], spans, dat[i] && dat[i].snapshot); pop.hidden = false;
              var pw = pop.offsetWidth, ph = pop.offsetHeight, x = c.left + c.width / 2 - pw / 2, y = c.top - ph - 8; if (y < 8) y = c.bottom + 8;
              pop.style.left = Math.max(8, Math.min(x, innerWidth - pw - 8)) + 'px'; pop.style.top = y + 'px';
            });
            e.addEventListener('mouseleave', function () { pop.hidden = true; });
          });
        });
      }
      function chainSel(i) { return ids[i].length > 1 ? '<label class="small">' + PID(P[i]) + ' chain <select class="field" data-cmpch="' + i + '">' + ids[i].map(function (c) { return '<option' + (c === st.ch[i] ? ' selected' : '') + '>' + esc(c) + '</option>'; }).join('') + '</select></label>' : ''; }
      function paint() {
        host = document.getElementById('cmp-body'); if (!host) return;
        host.innerHTML = '<div class="stack-lg"><section class="panel stack"><h2>At a glance</h2>' + metricsTable() + '</section>' + porePanel() +
          '<section class="panel stack"><h2>Along the chain</h2><div class="cmp-tools">' + chainSel(0) + chainSel(1) + '<div class="seg" role="group" aria-label="Measure">' + CMP_METRICS.map(function (m, k) { return '<button type="button" data-cmpm="' + k + '" aria-pressed="' + (k === st.metric) + '">' + m[1] + '</button>'; }).join('') + '</div></div>' + lineChart() + '</section>' +
          (pair() ? alignPanel(pair(), st) : '') +
          '<section class="panel stack"><h2>Plots</h2>' + (function () { var v = views(); return v.length > 1 ? '<div class="seg" role="group" aria-label="View">' + v.map(function (x) { return '<button type="button" data-cmpv="' + x[0] + '" aria-pressed="' + (x[0] === st.view) + '">' + x[1] + '</button>'; }).join('') + '</div>' : ''; })() +
          '<div class="seg" role="group" aria-label="Overlay">' + OVERLAYS.map(function (o, k) { return '<button type="button" data-cmpo="' + k + '" aria-pressed="' + (k === st.ov) + '">' + o[0] + '</button>'; }).join('') + '</div>' +
          (OVERLAYS[st.ov][1] && (st.view !== 'topo' || PROPS[OVERLAYS[st.ov][1]]) ? ovKey(OVERLAYS[st.ov][1], ['0%', '100%']) : '') + plot(0) + plot(1) + '</section></div>';
        if (pair()) alignWire(pair(), st, function () { var y = window.scrollY; paint(); window.scrollTo(0, y); });
        wirePlots();
        var lc = host.querySelector('.cmp-chart');
        if (lc) { var lmeta = { title: PID(a) + ' chain ' + st.ch[0] + ' and ' + PID(b) + ' chain ' + st.ch[1] + ' \u00b7 ' + CMP_METRICS[st.metric][1], sub: CMP_METRICS[st.metric][2] + ', along the sequence alignment \u00b7 blue: ' + PID(a) + ', orange: ' + PID(b), url: 'stansfeldlab.github.io/memprotmd/#/compare/' + a + '/' + b, file: 'memprotmd_' + a + '_vs_' + b + '_' + slug(CMP_METRICS[st.metric][1]), key: null };
          var litems = [['Chart as SVG', function () { plotSvgFile(lc, lmeta); }], ['Chart as PDF, one A4 page', function () { return plotPdfFile(lc, lmeta, false); }]], lw = document.createElement('div');
          lw.className = 'cmp-dl'; lw.innerHTML = dlMenu(litems); lc.parentNode.parentNode.insertBefore(lw, lc.parentNode); dlWire(lw, litems); }
        each('[data-cmpv]', function (x) { x.addEventListener('click', function () { st.view = x.getAttribute('data-cmpv'); var y = window.scrollY; paint(); window.scrollTo(0, y); }); });
        each('[data-cmpm]', function (x) { x.addEventListener('click', function () { st.metric = +x.getAttribute('data-cmpm'); var y = window.scrollY; paint(); window.scrollTo(0, y); }); });
        each('[data-cmpo]', function (x) { x.addEventListener('click', function () { st.ov = +x.getAttribute('data-cmpo'); var y = window.scrollY; paint(); window.scrollTo(0, y); }); });
        each('[data-cmpch]', function (x) { x.addEventListener('change', function () { st.ch[+x.getAttribute('data-cmpch')] = x.value; var y = window.scrollY; paint(); window.scrollTo(0, y); }); });
      }
      paint();
      var pc = document.getElementById('cmp-pore');
      if (pc && (showPore(0) || showPore(1))) {
        document.getElementById('cmp-pore-l').hidden = false;
        pc.addEventListener('change', function () { st.pore = pc.checked; [0, 1].forEach(function (i) { if (CMPV[i] && CMPV[i].src) cmpPaint(CMPV[i], st.flip[i], showPore(i)); }); });
      }
      var lk = document.getElementById('cmp-link'); if (lk) lk.addEventListener('change', function () { st.link = lk.checked; });
      each('[data-cmp3d]', function (x) {
        x.addEventListener('click', function () {
          var i = +x.getAttribute('data-cmp3d'); if (st.d3[i]) return;
          st.d3[i] = true; x.disabled = true;
          cmpOpen(i, P[i], document.getElementById('cmp-mol-' + i), function () { return st.flip[i]; }, function () { return st.link; }, function () { return showPore(i); });
        });
      });
      each('[data-cmpflip]', function (x) {
        x.addEventListener('click', function () {
          var i = +x.getAttribute('data-cmpflip'); if (st.busy) return; st.busy = true;
          var fig = document.getElementById('cmp-mol-' + i).parentNode, body = document.getElementById('cmp-body');
          /* only this entry's picture and 3D view turn; in the plots, its line and topology tip over */
          var boxes = body ? body.querySelectorAll('.topo-box svg') : [];
          if (boxes.length === 2) boxes[i].classList.add('tipping');
          if (st.metric === 0 && body) Array.prototype.forEach.call(body.querySelectorAll('.cmp-chart .cmp-' + (i ? 'b' : 'a')), function (e) { e.classList.add('tipping'); });
          flipAnim(fig, function () {
            st.flip[i] = !st.flip[i]; setFlip(P[i], st.flip[i]); x.setAttribute('aria-pressed', String(st.flip[i])); st.busy = false;
            if (CMPV[i]) cmpPaint(CMPV[i], st.flip[i], showPore(i)).then(function () { unturn(fig); }); else unturn(fig);
            var y = window.scrollY; paint(); window.scrollTo(0, y);
          });
        });
      });
    });
  }
  function sameProtein(p) {
    var out = [], seen = {}; seen[p] = 1;
    (DB.cols.UniProt || []).forEach(function (c) { var m = c[5].split(' '); if (m.indexOf(p) >= 0 && m.length < 400) m.forEach(function (x) { if (!seen[x] && byId[x]) { seen[x] = 1; out.push(x); } }); });
    return out.sort(function (x, y) { return String(byId[y][5] || '').localeCompare(String(byId[x][5] || '')); });
  }

  function notFound(what) { show(null, '<div class="stack nf"><figure class="mascot small"><img src="mr-membrane-protein.svg" alt="Mr Membrane Protein" width="1932" height="1740"></figure><h1>Not found</h1><p>There is no MemProtMD record for <b>' + esc(what) + '</b>.</p><p><a class="btn" href="' + href('home') + '">Back to home</a></p></div>', 'Not found'); }

  /* ---------- router ---------- */
  /* page views for GoatCounter: the views change in the address after '#', which it does not see by itself */
  function gcCount(path) {
    if (gcCount.last === path) return; gcCount.last = path;
    (function t(n) { var g = window.goatcounter; if (g && g.count) g.count({ path: path }); else if (n < 40) setTimeout(function () { t(n + 1); }, 250); })(0);
  }
  function route() {
    var h = location.hash.replace(/^#/, ''), p = h.charAt(0) === '/' ? h.slice(1) : dec(h), m, qi = p.indexOf('?');
    route.query = qi >= 0 ? p.slice(qi + 1) : '';
    p = (qi >= 0 ? p.slice(0, qi) : p).replace(/\/+$/, '');
    if (!p) p = window.MPM_ROUTE || 'home';
    gcCount('/memprotmd/' + (p === 'home' ? '' : p));
    /* an entry asked for by its other ID form is shown at the address of the form the database uses */
    var q2 = p.split('/'), ix = q2[0] === 'ref' && q2[1] === 'PDB' ? [2] : q2[0] === 'compare' ? [1, 2] : [];
    if (DB) ix.forEach(function (i) { if (q2[i]) q2[i] = canonId(q2[i]); });
    if (q2.join('/') !== p) { p = q2.join('/'); history.replaceState(null, '', href(p) + (route.query ? '?' + route.query : '')); }
    route.current = p;
    var mp = p.match(/^ref\/PDB\/((?:pdb_[0-9a-z]{8}|[0-9a-z]{4,7}))/i);
    if (MOL.pdb && (!mp || mp[1].toLowerCase() !== MOL.pdb)) molReset();
    cmpDispose();
    if (DYN && (!mp || mp[1].toLowerCase() !== DYN.pdb)) dynDispose();
    if (p === 'home') pageHome();
    else if (p === 'search/text') pageSearch();
    else if (p === 'search/sequence') pageSeqSearch();
    else if (p === 'stats') pageStats();
    else if (p === 'compare') pagePairs();
    else if ((m = p.match(/^compare\/((?:pdb_[0-9a-z]{8}|[0-9a-z]{4,7}))(?:\/((?:pdb_[0-9a-z]{8}|[0-9a-z]{4,7})))?$/i))) pageCompare(m[1], m[2]);
    else if ((m = p.match(/^authors(?:\/(.+))?$/))) pageAuthors(m[1] ? (function (x) { try { return decodeURIComponent(x); } catch (e) { return x; } })(m[1]) : null);
    else if (p === 'about' || p === 'api' || p === 'data' || p === 'methods' || p === 'learn') pageStatic(p, p, { about: 'About', api: 'API', data: 'Data files', methods: 'Methods', learn: 'Learn to use MemProtMD' }[p]);
    else if (p === 'status') pageStatus();
    else if (p === 'news') pageNews();
    else if ((m = p.match(/^ref\/PDB\/((?:pdb_[0-9a-z]{8}|[0-9a-z]{4,7}))(?:\/chain\/(\w+))?$/i))) pageEntry(m[1].toLowerCase(), m[2] || null);
    else if ((m = p.match(/^ref\/([A-Za-z]+)\/(.+)$/))) pageCollection(m[1], m[2]);
    else notFound(p);
    var key = p.replace(/\/chain\/.*/, '');
    if (route.last !== key) window.scrollTo(0, 0);
    route.last = key;
  }
  document.addEventListener('mousedown', function (e) { var qs = document.getElementById('qs'), pop = document.getElementById('qs-pop'); if (qs && pop && !qs.contains(e.target)) pop.hidden = true; });
  app.innerHTML = '<p style="padding:2rem">Loading MemProtMD…</p>';
  load().then(function () { window.addEventListener('hashchange', route); route(); setTimeout(function () { loadAuthors().catch(function () {}); loadNames(); }, 1200); })
    .catch(function () { app.innerHTML = '<p style="padding:2rem">Could not load the MemProtMD index. Reload the page to try again.</p>'; });
})();
