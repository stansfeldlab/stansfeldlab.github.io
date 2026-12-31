const AA = new Set('ALA ARG ASN ASP CYS GLN GLU GLY HIS HSD HSE HSP HIE HID CYX ILE LEU LYS MET MSE PHE PRO SER THR TRP TYR VAL'.split(' '));

/* ---------- cleaning, ported from app.js ---------- */

export function strayLipids(t) {
  const L = t.split('\n'), res = [], prot = [0, 0, 0];
  let cur = null, key = null;
  L.forEach((l, i) => {
    const k = l.slice(0, 6);
    if (k !== 'ATOM  ' && k !== 'HETATM') { key = null; return; }
    const rn = l.substr(17, 3), x = +l.substr(30, 8), y = +l.substr(38, 8), z = +l.substr(46, 8);
    if (AA.has(rn)) { prot[0] += x; prot[1] += y; prot[2]++; key = null; return; }
    const kk = l.substr(17, 10);
    if (kk !== key) { cur = { a: i, b: i, p: null, n: l.substr(22, 4).trim() }; res.push(cur); key = kk; }
    cur.b = i;
    if (/^P(O4|\d*)$/.test(l.substr(12, 4).trim())) cur.p = [x, y, z];
  });
  const lp = res.filter(r => r.p);
  if (lp.length < 40 || !prot[2]) return { L, out: [], all: lp };
  const cx = prot[0] / prot[2], cy = prot[1] / prot[2];
  lp.forEach(r => { r.d = Math.hypot(r.p[0] - cx, r.p[1] - cy); });
  const med = v => { v = v.slice().sort((p, q) => p - q); return v[v.length >> 1]; };
  const dm = med(lp.map(r => r.d)), zs = lp.filter(r => r.d > dm).map(r => r.p[2]);
  const zm = med(zs), up = med(zs.filter(z => z > zm)), lo = med(zs.filter(z => z <= zm));
  if (!(up - lo > 25)) return { L, out: [], all: lp };
  return { L, all: lp, out: lp.filter(r => r.p[2] > up + 10 || r.p[2] < lo - 10) };
}

export function dropStray(t) {
  const s = strayLipids(t);
  if (!s.out.length) return t;
  const drop = new Set();
  s.out.forEach(r => { for (let i = r.a; i <= r.b; i++) drop.add(i); });
  return s.L.filter((l, i) => !drop.has(i)).join('\n');
}

function fixChain(l) {
  const k = l.slice(0, 6);
  if ((k === 'ATOM  ' || k === 'HETATM') && l.charAt(21) === ' ' && AA.has(l.substr(17, 3))) return l.slice(0, 21) + 'A' + l.slice(22);
  if (k === 'HELIX ') return (l.charAt(19) === ' ' ? l.slice(0, 19) + 'A' + l.slice(20) : l).replace(/^(.{31}) /, '$1A');
  if (k === 'SHEET ') return (l.charAt(21) === ' ' ? l.slice(0, 21) + 'A' + l.slice(22) : l).replace(/^(.{32}) /, '$1A');
  return l;
}

// STRAY: leave out lipids away from the bilayer, as a simulation can have. A CCD2MD system has none, and in two membranes
// or a curved one the rule would take whole leaflets
export function prepare(raw, stray = true) {
  let t = stray ? dropStray(raw) : raw;
  if (/\nATOM  .{15} /.test('\n' + t)) t = t.split('\n').map(fixChain).join('\n');
  const ss = { h: [], s: [] };
  for (const l of t.split('\n')) {
    const k = l.slice(0, 5);
    if (k === 'HELIX') {
      const b = parseInt(l.substr(21, 4), 10), e = parseInt(l.substr(33, 4), 10);
      if (b <= e) ss.h.push({ beg_auth_seq_id: b, end_auth_seq_id: e });
    } else if (k === 'SHEET') {
      const b = parseInt(l.substr(22, 4), 10), e = parseInt(l.substr(33, 4), 10);
      if (b <= e) ss.s.push({ beg_auth_seq_id: b, end_auth_seq_id: e });
    }
  }
  t = t.split('\n').filter(l => l.slice(0, 5) !== 'HELIX' && l.slice(0, 5) !== 'SHEET').join('\n');
  return { pdb: t, ss };
}

/* ---------- the scene: the site's default view, as MolViewSpec ---------- */

export function sceneFor(url, ss, lipidNames, flip) {
  const colour = [{ kind: 'color', params: { color: ss.h.length || ss.s.length ? '#dfe4ec' : '#1f499e' } }];
  if (ss.h.length) colour.push({ kind: 'color', params: { selector: ss.h, color: '#2f6fd0' } });
  if (ss.s.length) colour.push({ kind: 'color', params: { selector: ss.s, color: '#17946b' } });
  const names = [];
  for (const n of lipidNames) for (const x of [n.toUpperCase(), n.toUpperCase().slice(0, 3)]) if (!names.includes(x)) names.push(x);
  const kids = [];
  if (flip) kids.push({ kind: 'transform', params: { rotation: [-1, 0, 0, 0, 1, 0, 0, 0, -1] } });
  kids.push({
    kind: 'component', params: { selector: 'protein' }, children: [
      { kind: 'representation', params: { type: 'cartoon' }, children: colour },
      { kind: 'focus', params: { direction: [0, 1, 0], up: [0, 0, 1], radius_factor: 1.15 } },
    ],
  });
  kids.push({
    kind: 'component', params: { selector: names.map(n => ({ label_comp_id: n, type_symbol: 'P' })) }, children: [
      { kind: 'representation', params: { type: 'spacefill', size_factor: 0.85 }, children: [{ kind: 'color', params: { color: '#e0a526' } }] },
    ],
  });
  return {
    metadata: { version: '1' },
    root: {
      kind: 'root', children: [
        { kind: 'canvas', params: { background_color: '#ffffff' } },
        { kind: 'download', params: { url }, children: [{ kind: 'parse', params: { format: 'pdb' }, children: [{ kind: 'structure', params: { type: 'model' }, children: kids }] }] },
      ],
    },
  };
}
