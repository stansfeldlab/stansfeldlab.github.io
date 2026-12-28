/* PDB files hold four digits of residue number, so after residue 9999 the numbers start again from 0 and a colouring by
   residue number no longer finds its residues. Files that long are rewritten here as mmCIF, in the browser, with the
   protein (one run from 1 over all its chains, as the per-residue tables count) and the MemPrOD surface beads (from 1)
   numbered in full. Anything shorter is left as it is. */

import { fullNumbers } from './dssp.mjs?v=20261228';

const LIMIT = 9999;
const PROTEIN = new Set(('ALA ARG ASN ASP CYS GLN GLU GLY HIS HSD HSE HSP HID HIE HIP ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL ' +
  'CYM CYX ASH GLH LYN LSN MSE').split(' '));

/* the atoms with their residue's full number: { l, res, ch, n, protein }, or null for a file within the limit */
function numbered(text) {
  const out = [];
  let key = null, res = '', ch = '', n = 0, protein = false, over = false, lipid = 0;
  const count = fullNumbers();
  const beads = {};
  for (const l of text.split('\n')) {
    if (!l.startsWith('ATOM') && !l.startsWith('HETATM')) continue;
    const k = l.slice(17, 27);
    if (k !== key) {
      key = k; res = l.slice(17, 21).trim(); ch = l.charAt(21).trim() || 'A';
      protein = PROTEIN.has(res) || PROTEIN.has(l.slice(17, 20));
      if (protein) { res = l.slice(17, 20).trim(); n = count(l.charAt(21), parseInt(l.slice(22, 26), 10)); } else if (res === 'DUM') n = beads[ch] = (beads[ch] || 0) + 1; else n = ++lipid;
      if ((protein || res === 'DUM') && n > LIMIT) over = true;
    }
    out.push({ l, res, ch, n, protein });
  }
  return over ? out : null;
}

/* mmCIF text for a file past the limit, else null */
export function toCif(text) {
  const atoms = numbered(text);
  if (!atoms) return null;
  const entity = new Map(), rows = [];
  const quote = s => (/^[A-Za-z0-9][A-Za-z0-9*+-]*$/.test(s) ? s : s.includes('"') ? "'" + s + "'" : '"' + s + '"');
  atoms.forEach((a, i) => {
    const l = a.l, what = a.protein ? 'protein' : a.res, name = l.slice(12, 16).trim();
    if (!entity.has(what)) entity.set(what, entity.size + 1);
    const asym = a.protein ? a.ch : a.res + (a.res === 'DUM' ? a.ch : '');
    const el = l.slice(76, 78).trim() || name.replace(/[^A-Za-z]/g, '').charAt(0) || 'X';
    rows.push([l.startsWith('ATOM') ? 'ATOM' : 'HETATM', i + 1, el.toUpperCase(), quote(name), a.res, asym, entity.get(what),
      a.protein ? a.n : '.', l.slice(30, 38).trim(), l.slice(38, 46).trim(), l.slice(46, 54).trim(), l.slice(60, 66).trim() || '0',
      a.n, a.ch, 1].join(' '));
  });
  return 'data_system\n#\nloop_\n_entity.id\n_entity.type\n' +
    [...entity].map(([k, i]) => i + (k === 'protein' ? ' polymer' : ' non-polymer')).join('\n') + '\n#\n' +
    (entity.has('protein') ? 'loop_\n_entity_poly.entity_id\n_entity_poly.type\n' + entity.get('protein') + ' polypeptide(L)\n#\n' : '') +
    'loop_\n' + ['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_comp_id', 'label_asym_id', 'label_entity_id', 'label_seq_id',
      'Cartn_x', 'Cartn_y', 'Cartn_z', 'B_iso_or_equiv', 'auth_seq_id', 'auth_asym_id', 'pdbx_PDB_model_num'].map(x => '_atom_site.' + x).join('\n') +
    '\n' + rows.join('\n') + '\n#\n';
}
