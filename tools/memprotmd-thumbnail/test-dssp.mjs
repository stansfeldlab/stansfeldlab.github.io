// DSSP (memprotmd/dssp.mjs) on ideal geometry: an alpha helix is found end to end, an extended chain has nothing.
import assert from 'node:assert/strict';
import { secondary } from '../../memprotmd/dssp.mjs';

const rad = d => d * Math.PI / 180, sub = (a, b) => a.map((v, i) => v - b[i]), add = (a, b) => a.map((v, i) => v + b[i]);
const mul = (a, k) => a.map(v => v * k), unit = a => mul(a, 1 / Math.hypot(...a));
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
function place(a, b, c, r, angle, torsion) {          // the atom r from c, at an angle to b and a torsion to a
  const bc = unit(sub(c, b)), n = unit(cross(sub(b, a), bc)), m = cross(n, bc), t = rad(angle), p = rad(torsion);
  return add(c, add(add(mul(bc, -r * Math.cos(t)), mul(m, r * Math.sin(t) * Math.cos(p))), mul(n, r * Math.sin(t) * Math.sin(p))));
}
function chain(n, phi, psi) {
  let N = [0, 0, 0], CA = [1.458, 0, 0], C = place([0, 1, 0], N, CA, 1.525, 111, phi), out = '', s = 0;
  for (let i = 1; i <= n; i++) {
    const N2 = place(N, CA, C, 1.329, 117.2, psi), CA2 = place(CA, C, N2, 1.458, 121.7, 180), C2 = place(C, N2, CA2, 1.525, 111, phi);
    const O = place(N, CA, C, 1.231, 120.1, psi + 180);
    for (const [name, p] of [['N', N], ['CA', CA], ['C', C], ['O', O]]) {
      out += 'ATOM  ' + String(++s).padStart(5) + '  ' + name.padEnd(3) + ' ALA B' + String(i).padStart(4) + '    ' + p.map(v => v.toFixed(3).padStart(8)).join('') + '\n';
    }
    [N, CA, C] = [N2, CA2, C2];
  }
  return out;
}
const helix = secondary(chain(20, -60, -45));
assert.deepEqual(helix, { h: [{ auth_asym_id: 'B', beg_auth_seq_id: 2, end_auth_seq_id: 19 }], s: [] });
assert.deepEqual(secondary(chain(20, -140, 135)), { h: [], s: [] });
assert.deepEqual(secondary('ATOM      1  P   DPPCL   1       0.000   0.000   0.000\n'), { h: [], s: [] });
console.log('dssp.mjs: ok');
