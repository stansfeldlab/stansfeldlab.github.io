/* A random MemProtMD entry on the home page: its picture straight away, then, on wide screens once the page has
   loaded, the same structure in 3D (Mol*, as on MemProtMD). Phones and data-saver browsers keep the picture. */
(function () {
  'use strict';
  var box = document.getElementById('mpm-random');
  if (!box || !window.fetch) return;
  var STORE = 'https://memprotmd.bioch.ox.ac.uk/data/memprotmd/';
  var MOLSTAR = 'https://cdn.jsdelivr.net/npm/molstar@5.13.1/build/viewer/';
  var AA = 'ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL HSD HSE HSP HID CYX MSE'.split(' ').reduce(function (o, k) { o[k] = 1; return o; }, {});

  function esc(s) { return String(s).replace(/[&<>"]/g, function (c) { return { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]; }); }
  function code(id) { var m = /^pdb_0000([0-9a-z]{4})$/.exec(id); return m ? m[1].toUpperCase() : id; }
  function title(t) { return /[a-z]/.test(t) ? t : t.charAt(0) + t.slice(1).toLowerCase(); }

  fetch('memprotmd/data/random.json').then(function (r) { return r.ok ? r.json() : null; }).then(function (d) {
    if (!d || !d.e || !d.e.length) return;
    var e = d.e[Math.floor(Math.random() * d.e.length)], id = e[0], ox = e[1], link = 'memprotmd/#/ref/PDB/' + id;
    box.innerHTML = '<div class="mpm-well"><a class="mpm-logo" href="memprotmd/" aria-label="MemProtMD"><img src="memprotmd/logo.svg" alt=""></a><a class="mpm-pic" href="' + link + '"><img src="' + STORE + 'databases/PDB/thumbs/' + ox + '.jpg" onerror="this.onerror=null;this.src=\'memprotmd/thumbs/pdb/' + id + '.jpg\'" alt="PDB ' + code(id) + ' in its simulated lipid bilayer"></a></div>' +
      '<figcaption><span>Random MemProtMD entry</span><a href="' + link + '"><b>' + code(id) + '</b> ' + esc(title(e[2])) + '</a></figcaption>';
    var wide = window.matchMedia && window.matchMedia('(min-width: 900px)').matches;
    var save = navigator.connection && navigator.connection.saveData;
    if (!wide || save) {
      /* phones: the picture, which opens in 3D when clicked or with the button */
      var well = box.querySelector('.mpm-well'), btn = document.createElement('button');
      btn.type = 'button'; btn.className = 'mpm-btn'; btn.textContent = '3D view';
      var open = function (ev) {
        if (ev) ev.preventDefault();
        if (btn.disabled) return;
        btn.disabled = true; btn.textContent = 'Loading…'; show3d(well, id, ox, function () { btn.disabled = false; btn.textContent = '3D view'; });
      };
      btn.addEventListener('click', open);
      /* clicking the picture opens the entry here in 3D; the caption links to its MemProtMD page */
      box.querySelector('.mpm-pic').addEventListener('click', open);
      well.appendChild(btn);
      return;
    }
    var go = function () { (window.requestIdleCallback || function (f) { setTimeout(f, 300); })(function () { show3d(box.querySelector('.mpm-well'), id, ox); }); };
    if (document.readyState === 'complete') go(); else window.addEventListener('load', go);
  }).catch(function () {});

  function loadMolstar() {
    if (window.molstar && window.molstar.Viewer) return Promise.resolve(window.molstar);
    return new Promise(function (ok, no) {
      var l = document.createElement('link'); l.rel = 'stylesheet'; l.href = MOLSTAR + 'theme/light.css'; document.head.appendChild(l);
      var s = document.createElement('script'); s.src = MOLSTAR + 'molstar.js'; s.async = true;
      s.onload = function () { window.molstar && window.molstar.Viewer ? ok(window.molstar) : no(); };
      s.onerror = no; document.head.appendChild(s);
    });
  }

  /* as on MemProtMD: leave out lipids more than 10 Å beyond their leaflet's phosphate plane, and colour helices and
     strands from the file's HELIX and SHEET records, which are then dropped so Mol* draws the cartoon itself */
  function prepare(t) {
    var L = t.split('\n'), res = [], cur = null, key = null, px = 0, py = 0, pn = 0, ss = { h: [], s: [] };
    L.forEach(function (l, i) {
      var k = l.slice(0, 6), b, f;
      if (k === 'HELIX ') { b = parseInt(l.substr(21, 4), 10); f = parseInt(l.substr(33, 4), 10); if (b <= f) ss.h.push({ beg_auth_seq_id: b, end_auth_seq_id: f }); return; }
      if (k === 'SHEET ') { b = parseInt(l.substr(22, 4), 10); f = parseInt(l.substr(33, 4), 10); if (b <= f) ss.s.push({ beg_auth_seq_id: b, end_auth_seq_id: f }); return; }
      if (k !== 'ATOM  ' && k !== 'HETATM') { key = null; return; }
      var x = +l.substr(30, 8), y = +l.substr(38, 8), z = +l.substr(46, 8);
      if (AA[l.substr(17, 3)]) { px += x; py += y; pn++; key = null; return; }
      var kk = l.substr(17, 10);
      if (kk !== key) { cur = { a: i, b: i, p: null }; res.push(cur); key = kk; }
      cur.b = i; if (/^P(O4|\d*)$/.test(l.substr(12, 4).trim())) cur.p = [x, y, z];
    });
    var drop = {}, lp = res.filter(function (r) { return r.p; });
    if (lp.length >= 40 && pn) {
      var cx = px / pn, cy = py / pn, med = function (v) { v = v.slice().sort(function (p, q) { return p - q; }); return v[v.length >> 1]; };
      lp.forEach(function (r) { r.d = Math.hypot(r.p[0] - cx, r.p[1] - cy); });
      var dm = med(lp.map(function (r) { return r.d; })), zs = lp.filter(function (r) { return r.d > dm; }).map(function (r) { return r.p[2]; });
      var zm = med(zs), up = med(zs.filter(function (z) { return z > zm; })), lo = med(zs.filter(function (z) { return z <= zm; }));
      if (up - lo > 25) lp.forEach(function (r) { if (r.p[2] > up + 10 || r.p[2] < lo - 10) for (var i = r.a; i <= r.b; i++) drop[i] = 1; });
    }
    t = L.filter(function (l, i) { return !drop[i] && l.slice(0, 5) !== 'HELIX' && l.slice(0, 5) !== 'SHEET'; }).join('\n');
    return { url: URL.createObjectURL(new Blob([t], { type: 'text/plain' })), ss: ss };
  }

  function tree(s) {
    var rep = { kind: 'representation', params: { type: 'cartoon' }, children: [{ kind: 'color', params: { color: s.ss.h.length || s.ss.s.length ? '#dfe4ec' : '#2f6fd0' } }] };
    if (s.ss.h.length) rep.children.push({ kind: 'color', params: { selector: s.ss.h, color: '#2f6fd0' } });
    if (s.ss.s.length) rep.children.push({ kind: 'color', params: { selector: s.ss.s, color: '#17946b' } });
    return { metadata: { version: '1' }, root: { kind: 'root', children: [{ kind: 'canvas', params: { background_color: '#ffffff' } },
      { kind: 'download', params: { url: s.url }, children: [{ kind: 'parse', params: { format: 'pdb' }, children: [{ kind: 'structure', params: { type: 'model' }, children: [
        { kind: 'component', params: { selector: 'protein' }, children: [rep, { kind: 'focus', params: { direction: [0, 1, 0], up: [0, 0, 1], radius_factor: 1.15 } }] },
        { kind: 'component', params: { selector: ['DPPC', 'DPP'].map(function (n) { return { label_comp_id: n, type_symbol: 'P' }; }) }, children: [{ kind: 'representation', params: { type: 'spacefill', size_factor: 0.85 }, children: [{ kind: 'color', params: { color: '#e0a526' } }] }] }
      ] }] }] }] } };
  }

  function show3d(well, id, ox, failed) {
    if (!well) return;
    var src;
    Promise.all([loadMolstar(), fetch(STORE + 'simulations/' + ox + '_default_dppc/files/structures/web_vis.pdb').then(function (r) { if (!r.ok) throw 0; return r.text(); })]).then(function (r) {
      if (!/\n(ATOM|HETATM)/.test('\n' + r[1])) throw 0;
      src = prepare(r[1]);
      var host = document.createElement('div'); host.className = 'mpm-3d'; host.setAttribute('role', 'img'); host.setAttribute('aria-label', 'Interactive 3D view of PDB ' + code(id) + ' in its simulated lipid bilayer');
      well.appendChild(host);
      return r[0].Viewer.create(host, {
        layoutIsExpanded: false, layoutShowControls: false, layoutShowRemoteState: false, layoutShowSequence: false, layoutShowLog: false, layoutShowLeftPanel: false,
        viewportShowExpand: false, viewportShowSelectionMode: false, viewportShowAnimation: false, viewportShowTrajectoryControls: false, viewportShowSettings: false,
        viewportShowControls: false, viewportBackgroundColor: '#ffffff', collapseLeftPanel: true
      }).then(function (vw) {
        var cam = function () { try { vw.plugin.canvas3d.setProps({ camera: { mode: 'orthographic', helper: { axes: { name: 'off', params: {} } } } }); } catch (e) {} }; cam();
        return vw.loadMvsData(JSON.stringify(tree(src)), 'mvsj', { doNotReportErrors: true }).then(function () { cam(); well.classList.add('is-3d'); });
      });
    }).catch(function () { var h = well.querySelector('.mpm-3d'); if (h) h.remove(); if (failed) failed(); });
  }
})();
