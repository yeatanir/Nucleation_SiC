// SiC Growth Studio — surface-to-surface radiation in the growth cavity (port of sic_pvt/reactor/radiation.py).
(function (root) {
'use strict';
const PH = (typeof module !== 'undefined' && module.exports) ? require('./physics.js') : root.SiCPhys;
const GE = (typeof module !== 'undefined' && module.exports) ? require('./geometry.js') : root.SiCGeom;

function halton(i, b) { let f = 1, r = 0; while (i > 0) { f = f / b; r = r + f * (i % b); i = Math.floor(i / b); } return r; }

function enclosureFaces(cav, NR, NZ, rf, zf, material, active) {
  const faces = [];
  [[0, 1], [0, -1], [1, 0], [-1, 0]].forEach(([dj, di], d) => {
    for (let j = 0; j < NZ; j++) for (let i = 0; i < NR; i++) {
      if (!cav[j * NR + i]) continue; const jj = j + dj, ii = i + di;
      if (jj < 0 || jj >= NZ || ii < 0 || ii >= NR || cav[jj * NR + ii]) continue;
      const area = d <= 1 ? 2 * Math.PI * (d === 0 ? rf[i + 1] : rf[i]) * (zf[j + 1] - zf[j]) : Math.PI * (rf[i + 1] ** 2 - rf[i] ** 2);
      const m = material[jj * NR + ii], eps = active[jj * NR + ii] && PH.MATERIALS[m].kind !== 'gas' ? PH.MATERIALS[m].eps : 1;
      if (area > 0) faces.push({ j, i, jn: jj, in: ii, d, area, eps });
    }
  });
  return faces;
}

function viewFactors(cav, NR, NZ, rf, zf, faces, nRays = 192, stepFrac = 0.3, maxSteps = 4000) {
  const n = faces.length, key = new Map(), NN = NR * NZ;
  faces.forEach((f, q) => key.set((f.j * NR + f.i) * NN + (f.jn * NR + f.in), q));
  const counts = new Float64Array(n * n); let lost = 0;
  const cellAt = (x, y, z) => { const r = Math.sqrt(x * x + y * y), i = GE.searchsorted(rf, r, true) - 1, j = GE.searchsorted(zf, z, true) - 1; const inside = i >= 0 && i < NR && j >= 0 && j < NZ; const ic = Math.min(NR - 1, Math.max(0, i)), jc = Math.min(NZ - 1, Math.max(0, j)); return [jc, ic, inside && cav[jc * NR + ic] === 1, inside]; };
  for (let q = 0; q < n; q++) {
    const f = faces[q], d = f.d, vert = d <= 1, r0 = rf[f.i], r1 = rf[f.i + 1], z0 = zf[f.j], z1 = zf[f.j + 1];
    const nx = d === 0 ? -1 : d === 1 ? 1 : 0, nz = d === 2 ? -1 : d === 3 ? 1 : 0;
    for (let s = 0; s < nRays; s++) {
      const g = q * nRays + s + 1, u1 = halton(g, 2), u2 = halton(g, 3), u3 = halton(g, 5);
      const rpos = vert ? (d === 0 ? r1 : r0) : Math.sqrt(r0 * r0 + u1 * (r1 * r1 - r0 * r0)), zpos = vert ? z0 + u1 * (z1 - z0) : (d === 2 ? z1 : z0);
      const phi = 2 * Math.PI * u2, st = Math.sqrt(u3), ct = Math.sqrt(1 - u3);
      const dx = vert ? nx * ct + 0 : st * Math.cos(phi), dy = vert ? st * Math.cos(phi) : st * Math.sin(phi), dz = vert ? st * Math.sin(phi) : nz * ct;
      const x0 = rpos + nx * 1e-9, y0 = 0, zz0 = zpos + nz * 1e-9, at = t => cellAt(x0 + t * dx, y0 + t * dy, zz0 + t * dz);
      let t = 0, c = at(0), h = stepFrac * Math.min(rf[c[1] + 1] - rf[c[1]], zf[c[0] + 1] - zf[c[0]]), hit = -1, done = false;
      for (let k = 0; k < maxSteps && !done; k++) {
        const tn = t + h, cn = at(tn);
        if (cn[2]) { t = tn; h = stepFrac * Math.min(rf[cn[1] + 1] - rf[cn[1]], zf[cn[0] + 1] - zf[cn[0]]); continue; }
        done = true; let a = at(t), b = cn, ok = cn[3];
        if (ok && Math.abs(a[0] - b[0]) + Math.abs(a[1] - b[1]) !== 1) {
          let lo = t, hi = tn; for (let it = 0; it < 14; it++) { const mid = 0.5 * (lo + hi); if (at(mid)[2]) lo = mid; else hi = mid; }
          a = at(lo); b = at(hi); ok = b[3];
        }
        if (!ok) break;
        const A = a[0] * NR + a[1], B = b[0] * NR + b[1]; let qq = key.get(A * NN + B);
        if (qq === undefined && Math.abs(a[0] - b[0]) + Math.abs(a[1] - b[1]) === 2) for (const C of [a[0] * NR + b[1], b[0] * NR + a[1]]) { const v = key.get(A * NN + C); if (v !== undefined && qq === undefined) qq = v; }
        if (qq !== undefined) hit = qq;
      }
      if (hit >= 0) counts[q * n + hit] += 1; else lost++;
    }
  }
  for (let k = 0; k < counts.length; k++) counts[k] /= nRays;
  return { F: counts, lost: lost / (n * nRays) };
}

function solveDense(A, B, n) {   // A X = B (n×n, row-major), partial pivoting; returns X
  const M = Float64Array.from(A), X = Float64Array.from(B);
  for (let c = 0; c < n; c++) {
    let p = c; for (let r = c + 1; r < n; r++) if (Math.abs(M[r * n + c]) > Math.abs(M[p * n + c])) p = r;
    if (p !== c) for (let k = 0; k < n; k++) { let t = M[c * n + k]; M[c * n + k] = M[p * n + k]; M[p * n + k] = t; t = X[c * n + k]; X[c * n + k] = X[p * n + k]; X[p * n + k] = t; }
    const d = M[c * n + c];
    for (let r = c + 1; r < n; r++) { const f = M[r * n + c] / d; if (f === 0) continue; for (let k = c; k < n; k++) M[r * n + k] -= f * M[c * n + k]; for (let k = 0; k < n; k++) X[r * n + k] -= f * X[c * n + k]; }
  }
  for (let c = n - 1; c >= 0; c--) { const d = M[c * n + c]; for (let k = 0; k < n; k++) { let v = X[c * n + k]; for (let r = c + 1; r < n; r++) v -= M[c * n + r] * X[r * n + k]; X[c * n + k] = v / d; } }
  return X;
}

function buildEnclosure(cav, NR, NZ, rf, zf, material, active, nRays = 192) {
  const faces = enclosureFaces(cav, NR, NZ, rf, zf, material, active), n = faces.length; if (n < 3) return null;
  const { F, lost } = viewFactors(cav, NR, NZ, rf, zf, faces, nRays), A = faces.map(f => f.area), E = faces.map(f => Math.min(1, Math.max(1e-6, f.eps)));
  const G = new Float64Array(n * n), target = new Float64Array(n), dv = new Float64Array(n).fill(1), Fr = new Float64Array(n * n);
  for (let i = 0; i < n; i++) { let row = 0; for (let j = 0; j < n; j++) { row += F[i * n + j]; G[i * n + j] = 0.5 * (A[i] * F[i * n + j] + A[j] * F[j * n + i]); } target[i] = A[i] * row; }
  for (let it = 0; it < 40; it++) { const nd = new Float64Array(n); for (let i = 0; i < n; i++) { let gd = 0; for (let j = 0; j < n; j++) gd += G[i * n + j] * dv[j]; const row = dv[i] * gd; nd[i] = dv[i] * Math.sqrt(row > 0 ? target[i] / Math.max(row, 1e-300) : 1); } dv.set(nd); }
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) Fr[i * n + j] = dv[i] * G[i * n + j] * dv[j] / A[i];
  const L = new Float64Array(n * n), R = new Float64Array(n * n);   // L = I − (I − E)F, R = E
  for (let i = 0; i < n; i++) { for (let j = 0; j < n; j++) L[i * n + j] = (i === j ? 1 : 0) - (1 - E[i]) * Fr[i * n + j]; R[i * n + i] = E[i]; }
  const Y = solveDense(L, R, n), S = new Float64Array(n * n);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) { let v = 0; for (let k = 0; k < n; k++) v += ((i === k ? 1 : 0) - Fr[i * n + k]) * Y[k * n + j]; S[i * n + j] = i === j ? 0 : -A[i] * v; }
  const N = NR * NZ, owner = faces.map(f => f.jn * NR + f.in), agg = new Map();
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) { const v = Math.max(0, 0.5 * (S[i * n + j] + S[j * n + i])); if (v > 0 && owner[i] !== owner[j]) { const lo = Math.min(owner[i], owner[j]), hi = Math.max(owner[i], owner[j]), k = lo * (N + 1) + hi; agg.set(k, (agg.get(k) || 0) + v); } }
  const keys = [...agg.keys()].sort((x, y) => x - y);
  return { faces, lost, links: { a: Int32Array.from(keys, k => Math.floor(k / (N + 1))), b: Int32Array.from(keys, k => k % (N + 1)), c: Float64Array.from(keys, k => agg.get(k)) } };
}
const API = { halton, enclosureFaces, viewFactors, buildEnclosure };
if (typeof module !== 'undefined' && module.exports) module.exports = API; else root.SiCRad = API;
})(typeof self !== 'undefined' ? self : this);
