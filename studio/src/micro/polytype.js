// SiC Growth Studio: SiC polytype structures from their stacking sequences (ideal tetrahedral geometry).
// Lattice constants: a, c at room temperature (4H a = 3.0730, c = 10.053 Å; 6H 3.0806 / 15.117; 3C a_cub = 4.3596 → a_hex 3.0827,
// c(3 bilayers) 7.551; 15R 3.079 / 37.70; 2H 3.076 / 5.048). Bilayer: Si and C planes 0.63 Å apart (three tilted bonds,
// d/4, different stacking letters), bilayers joined by one vertical Si–C bond (3d/4 ≈ 1.89 Å, same letter). Si-face (0001) up: C below Si in each bilayer, so the
// top atom is Si with its dangling bond along +c. C-face (000-1): mirrored.
(function (root) {
'use strict';
const POLY = {
  '2H': { seq: 'AB', a: 3.076, c: 5.048, note: 'wurtzite; 100 % hexagonal sites' },
  '3C': { seq: 'ABC', a: 3.0827, c: 7.551, note: 'zinc blende (β-SiC); all sites cubic' },
  '4H': { seq: 'ABCB', a: 3.0730, c: 10.053, note: 'ABCB: half hexagonal (h), half cubic (k); power-device polytype' },
  '6H': { seq: 'ABCACB', a: 3.0806, c: 15.117, note: 'ABCACB: one third h, two thirds k' },
  '15R': { seq: 'ABCACBCABACABCB', a: 3.079, c: 37.70, note: 'rhombohedral, 15 bilayers per hexagonal cell; 40 % h' },
};
const OFF = { A: [0, 0], B: [1 / 3, 1 / 3], C: [2 / 3, 2 / 3] };
// h if the bilayers above and below share a letter, k otherwise (Jagodzinski)
function hk(seq) { const n = seq.length; return [...seq].map((c, k) => seq[(k + n - 1) % n] === seq[(k + 1) % n] ? 'h' : 'k'); }
function build(name, { nx = 3, ny = 3, cells = 1, face = 'Si', bilayers = null } = {}) {
  const P = POLY[name], n = P.seq.length, d = P.c / n, a = P.a, lab = hk(P.seq), atoms = [], bonds = [];
  const nb = bilayers || n * cells, a1 = [a, 0], a2 = [a / 2, a * Math.sqrt(3) / 2];
  for (let k = 0; k < nb; k++) {
    // upper plane at the bilayer's letter X_k; lower plane at X_{k-1} (joined to the upper plane of bilayer k-1 below by
    // the vertical bond, 3d/4), so the tilted in-bilayer bonds link different letters (a/√3 in-plane, d/4 vertical)
    const L = P.seq[k % n], Lb = P.seq[(k - 1 + n) % n], z0 = k * d;
    const lower = face === 'Si' ? 'C' : 'Si', upper = face === 'Si' ? 'Si' : 'C';
    for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) for (const [el, LL, z] of [[lower, Lb, z0], [upper, L, z0 + d / 4]]) {
      const [fx, fy] = OFF[LL], u = i + fx, v = j + fy;
      atoms.push({ el, x: u * a1[0] + v * a2[0], y: u * a1[1] + v * a2[1], z, k, letter: L, site: lab[k % n] });
    }
  }
  // bonds: Si–C pairs at ≈1.89 Å
  const Lx = nx, Ly = ny, cut = 1.98;
  for (let p = 0; p < atoms.length; p++) for (let q = p + 1; q < atoms.length; q++) {
    const A = atoms[p], B = atoms[q]; if (A.el === B.el || Math.abs(A.z - B.z) > 2.0) continue;
    const dx = B.x - A.x, dy = B.y - A.y, dz = B.z - A.z;
    if (dx * dx + dy * dy + dz * dz < cut * cut) bonds.push([p, q]);
  }
  return { name, atoms, bonds, a, c: P.c, d, seq: P.seq, hk: lab, note: P.note, hexagonality: lab.filter(s => s === 'h').length / n, nx: Lx, ny: Ly };
}
const API = { POLY, build, hk };
if (typeof module !== 'undefined' && module.exports) module.exports = API; else root.SiCPoly = API;
})(typeof self !== 'undefined' ? self : this);
