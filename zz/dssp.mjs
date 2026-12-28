/* Secondary structure from the coordinates of an all-atom PDB file, by DSSP's rules (Kabsch & Sander 1983): backbone
   hydrogen bonds by energy, helices from repeated turns, strands from ladders of bridges. Used where there is no
   MemProtMD snapshot to take helices and strands from (a baseline entry's CCD2MD system), by the 3D view (app.js) and
   by the pictures (tools/memprotmd-thumbnail). Only residues with N, CA, C and O count, so lipids are left out. */

/* the protein's residues, in file order: { ch, n, N, CA, C, O, pro, cut } (cut: not bonded to the one before) */
/* the full number of each residue in turn, from the four digits a PDB file has room for: 9999 is followed by 0, meaning
   10000. After a jump (chains out of order) it is the first number with those digits that the chain has not used */
export function fullNumbers() {
  const used = new Map();
  let last = null;
  return (ch, raw) => {
    if (!used.has(ch)) used.set(ch, new Set());
    const own = used.get(ch);
    let n = raw;
    if (last !== null && raw === (last + 1) % 10000 && last >= 9999) n = last + 1;
    else while (own.has(n)) n += 10000;
    own.add(n);
    return (last = n);
  };
}

/* full: give residues past 9999 their full numbers */
export function backbone(text, full) {
  const out = [], count = fullNumbers();
  let r = null, key = null;
  const done = () => { if (r && r.N && r.CA && r.C && r.O) out.push(r); r = null; };
  for (const l of text.split('\n')) {
    if (!l.startsWith('ATOM') && !l.startsWith('HETATM')) continue;
    const k = l.slice(17, 27);
    if (k !== key) { done(); key = k; r = { ch: l.charAt(21), n: full && l.startsWith('ATOM') ? count(l.charAt(21), parseInt(l.slice(22, 26), 10)) : parseInt(l.slice(22, 26), 10), pro: l.slice(17, 20) === 'PRO' }; }
    let a = l.slice(12, 16).trim();
    if (a === 'O1' || a === 'OT1' || a === 'OC1' || a === 'OXT') a = 'O';       // the last residue's carboxylate
    if ((a === 'N' || a === 'CA' || a === 'C' || a === 'O') && !r[a]) r[a] = [+l.slice(30, 38), +l.slice(38, 46), +l.slice(46, 54)];
  }
  done();
  out.forEach((x, i) => { x.cut = !i || dist(out[i - 1].C, x.N) > 2.5; });
  return out;
}

function dist(a, b) { return Math.hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]); }

/* one letter per residue: H, G, I, E, B or a space */
export function assign(res) {
  const n = res.length, seg = new Int32Array(n);
  for (let i = 1; i < n; i++) seg[i] = seg[i - 1] + (res[i].cut ? 1 : 0);
  const H = res.map((r, i) => {                                                 // the amide hydrogen, 1 A along O=C of the residue before
    if (r.cut || r.pro) return null;
    const p = res[i - 1], d = dist(p.C, p.O);
    return [0, 1, 2].map(k => r.N[k] + (p.C[k] - p.O[k]) / d);
  });
  const S = 9, grid = new Map(), cell = p => p.map(v => Math.floor(v / S));     // residues within 9 A, by CA
  res.forEach((r, i) => { const k = cell(r.CA).join(); if (grid.has(k)) grid.get(k).push(i); else grid.set(k, [i]); });
  const near = i => {
    const c = cell(res[i].CA), o = [];
    for (let x = -1; x < 2; x++) for (let y = -1; y < 2; y++) for (let z = -1; z < 2; z++)
      for (const j of grid.get([c[0] + x, c[1] + y, c[2] + z].join()) || []) if (j !== i && dist(res[i].CA, res[j].CA) < S) o.push(j);
    return o;
  };
  const nb = res.map((r, i) => near(i));
  /* each N-H's two best acceptors and each C=O's two best donors, below -0.5 kcal/mol */
  const acc = res.map(() => []), don = res.map(() => []);
  const best = (list, x) => { list.push(x); list.sort((a, b) => a[1] - b[1]); if (list.length > 2) list.pop(); };
  for (let i = 0; i < n; i++) if (H[i]) for (const j of nb[i]) {
    if (j === i - 1 && !res[i].cut) continue;
    const a = res[j], e = 27.89 * (1 / dist(res[i].N, a.O) + 1 / dist(H[i], a.C) - 1 / dist(H[i], a.O) - 1 / dist(res[i].N, a.C));
    if (e < -0.5) { best(acc[i], [j, e]); best(don[j], [i, e]); }
  }
  const hb = (i, j) => i >= 0 && j >= 0 && i < n && j < n && (acc[i].some(x => x[0] === j) || don[j].some(x => x[0] === i));   // N-H of i to C=O of j
  const ss = new Array(n).fill(' ');

  /* bridges between residues whose neighbours are both bonded to them, joined into ladders */
  const inner = i => i > 0 && i < n - 1 && seg[i - 1] === seg[i + 1];
  const bridges = [];
  for (let i = 1; i < n - 1; i++) if (inner(i)) for (const j of nb[i]) {
    if (j <= i || !inner(j) || (seg[i] === seg[j] && j - i < 3)) continue;
    if ((hb(i + 1, j) && hb(j, i - 1)) || (hb(j + 1, i) && hb(i, j - 1))) bridges.push([i, j, 1]);
    else if ((hb(i + 1, j - 1) && hb(j + 1, i - 1)) || (hb(j, i) && hb(i, j))) bridges.push([i, j, -1]);
  }
  bridges.sort((a, b) => a[0] - b[0] || a[1] - b[1]);
  const at = new Map(); bridges.forEach(b => { if (at.has(b[0])) at.get(b[0]).push(b); else at.set(b[0], [b]); });
  for (const [i, j] of bridges) { ss[i] = ss[i] === 'E' ? 'E' : 'B'; ss[j] = ss[j] === 'E' ? 'E' : 'B'; }
  for (const [i, j, t] of bridges) for (let di = 1; di <= 5; di++) for (const [i2, j2, t2] of at.get(i + di) || []) {
    const dj = (j2 - j) * t;
    /* the next bridge of the ladder, or one across a bulge: up to one extra residue on one strand and four on the other */
    if (t2 !== t || seg[i2] !== seg[i] || seg[j2] !== seg[j] || dj < 1 || !((di <= 2 && dj <= 5) || (dj <= 2 && di <= 5))) continue;
    for (let k = i; k <= i2; k++) ss[k] = 'E';
    for (let k = Math.min(j, j2); k <= Math.max(j, j2); k++) ss[k] = 'E';
  }

  /* helices: two turns in a row, alpha first, then 3-10 and pi where nothing else is */
  const turn = (i, k) => i >= 0 && i + k < n && seg[i] === seg[i + k] && hb(i + k, i);
  for (let i = 1; i < n; i++) if (turn(i, 4) && turn(i - 1, 4)) for (let k = i; k < i + 4; k++) ss[k] = 'H';
  for (const [k, c] of [[3, 'G'], [5, 'I']]) for (let i = 1; i < n; i++) if (turn(i, k) && turn(i - 1, k)) {
    let free = true;
    for (let m = i; m < i + k; m++) if (ss[m] !== ' ' && ss[m] !== c) free = false;
    if (free) for (let m = i; m < i + k; m++) ss[m] = c;
  }
  return ss;
}

/* { h: [...], s: [...] }: the residue ranges of helices and strands, as MolViewSpec selectors */
export function secondary(text, full) {
  const res = backbone(text, full), ss = assign(res), out = { h: [], s: [] };
  const kind = c => c === 'H' || c === 'G' || c === 'I' ? 'h' : c === 'E' ? 's' : '';
  for (let i = 0, j; i < res.length; i = j) {
    const k = kind(ss[i]);
    for (j = i + 1; j < res.length && kind(ss[j]) === k && !res[j].cut && res[j].ch === res[i].ch && res[j].n === res[j - 1].n + 1; j++);
    if (k) out[k].push(Object.assign(res[i].ch.trim() ? { auth_asym_id: res[i].ch } : {}, { beg_auth_seq_id: res[i].n, end_auth_seq_id: res[j - 1].n }));
  }
  return out;
}
