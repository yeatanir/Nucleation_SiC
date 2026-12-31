// SiC Growth Studio: registry-resolved 2D-island nucleation on a (0001) terrace (lattice-gas KMC).
//
// The terrace below has stacking letter X. A new bilayer unit can sit in one of the two hollow registries of the
// layer below (the third, "on top", is not a tetrahedral site):
//   correct registry  → continues 4H  (…ABCB|A: the B underneath stays cubic, k)
//   faulted registry  → stacking fault (…ABCB|C: the B becomes hexagonal, h); the seed of a 6H/3C/15R inclusion
// The two hollow registries interleave into a honeycomb. An adatom hops between neighbouring hollows (a/√3,
// which changes its registry), and a site excludes the three nearest sites of the other registry. Same-registry
// nearest neighbours (distance a) bond with energy E_b. A close-packed step then costs E_b per site, so E_b is
// the edge energy of the surface-kinetics model. Each faulted site pays ε_f = Ω₂·Δσ (stacking-fault excess).
// Rates obey detailed balance against the half-crystal (kink) position, n = 3:
//   adsorption on an allowed empty site      p_a = q·exp[β(Δμ − 3E_b)]
//   desorption of a unit with n bonds        p_d = q·exp[β(ε_r − n E_b)]
//   hop to a neighbouring hollow             p_h = q_h·exp[−β(E_m + n E_b + max(0, ε_t − ε_s))]
// The clock is in attempts (null-event KMC), so read regimes, not seconds.
(function (root) {
'use strict';
const KB_EV = 8.617333262e-5;
function createIsland(cfg = {}) {
  const L = cfg.L || 40, N = 2 * L * L;           // registry 0 = correct (4H), 1 = faulted
  const occ = new Uint8Array(N), id = (r, i, j) => (r * L + ((j + L) % L)) * L + ((i + L) % L);
  const NN = new Int32Array(N * 6), X = new Int32Array(N * 3);
  // lattice: a1 = (1, 0), a2 = (½, √3/2); registry r sits at fractional offset (1+r)/3·(1, 1)
  const S6 = [[1, 0], [-1, 0], [0, 1], [0, -1], [1, -1], [-1, 1]];
  for (let r = 0; r < 2; r++) for (let j = 0; j < L; j++) for (let i = 0; i < L; i++) {
    const s = id(r, i, j); S6.forEach(([di, dj], n) => { NN[s * 6 + n] = id(r, i + di, j + dj); });
    // other-registry sites within a/√3: offsets of the three nearest hollows of the other kind
    const o = r === 0 ? [[0, 0], [-1, 0], [0, -1]] : [[0, 0], [1, 0], [0, 1]];
    o.forEach(([di, dj], n) => { X[s * 3 + n] = id(1 - r, i + di, j + dj); });
  }
  const W = { L, N, occ, t: 0, attempts: 0, nucleated: [0, 0] };
  let P = null;
  W.setParams = function (p) {
    P = Object.assign({ T: 2500, dmu_kT: 0.1, Eb: 0.6, Em: 0.9, eps_f: 0.0047, q: 1, qh: 30 }, p);
    const b = 1 / (KB_EV * P.T);
    P.pa = Math.exp(P.dmu_kT - 3 * b * P.Eb);
    P.pd = [0, 1, 2, 3, 4, 5, 6].map(n => [Math.exp(-n * b * P.Eb), Math.exp(b * P.eps_f - n * b * P.Eb)]);
    P.ph = [0, 1, 2, 3, 4, 5, 6].map(n => Math.exp(-b * (P.Em + n * P.Eb)));
    P.pf = Math.exp(-b * P.eps_f);
    const m = Math.max(P.pa, P.pd[0][1], P.qh * P.ph[0]);
    P.norm = 1 / m;
  };
  const bonds = s => { let n = 0; for (let k = 0; k < 6; k++) n += occ[NN[s * 6 + k]]; return n; };
  const free = (s, except = -1) => { if (occ[s]) return false; for (let k = 0; k < 3; k++) { const q = X[s * 3 + k]; if (q !== except && occ[q]) return false; } return true; };
  W.reset = function () { occ.fill(0); W.t = 0; W.attempts = 0; W.nucleated = [0, 0]; };
  W.run = function (n) {
    const pn = P.norm;
    for (let e = 0; e < n; e++) {
      const s = (Math.random() * N) | 0, r = s >= L * L ? 1 : 0;
      if (occ[s]) {
        const nb = bonds(s), u = Math.random();
        const pd = P.pd[nb][r] * pn, ph = P.qh * P.ph[nb] * pn;
        if (u < pd) occ[s] = 0;
        else if (u < pd + ph) {
          const t = X[s * 3 + ((Math.random() * 3) | 0)], rt = 1 - r;
          if (free(t, s)) { const pen = rt === 1 && r === 0 ? P.pf : 1; if (Math.random() < pen) { occ[s] = 0; occ[t] = 1; } }
        }
      } else if (free(s) && Math.random() < P.pa * pn) occ[s] = 1;
      W.attempts++;
    }
    W.t += n / N;
  };
  // islands: connected same-registry clusters (≥ size); returns [{reg, size, cx, cy}]
  W.islands = function (minSize = 3) {
    const seen = new Uint8Array(N), out = [];
    for (let s = 0; s < N; s++) if (occ[s] && !seen[s]) {
      const st = [s]; seen[s] = 1; let n = 0, sx = 0, sy = 0;
      while (st.length) { const q = st.pop(); n++; const i = q % L, j = ((q / L) | 0) % L; sx += i; sy += j; for (let k = 0; k < 6; k++) { const w = NN[q * 6 + k]; if (occ[w] && !seen[w]) { seen[w] = 1; st.push(w); } } }
      if (n >= minSize) out.push({ reg: s >= L * L ? 1 : 0, size: n, cx: sx / n, cy: sy / n });
    }
    return out;
  };
  W.coverage = () => { let a = 0, b = 0; for (let s = 0; s < N; s++) if (occ[s]) { if (s >= L * L) b++; else a++; } return [a / (L * L), b / (L * L)]; };
  // fractional (x, y) in units of a for site s
  W.pos = s => { const r = s >= L * L ? 1 : 0, i = s % L, j = ((s / L) | 0) % L, f = (1 + r) / 3; return [i + f + 0.5 * (j + f), Math.sqrt(3) / 2 * (j + f)]; };
  W.setParams(cfg.params || {}); W.reset();
  return W;
}
// CNT view of the same model: critical island size N* and barrier for a disk island, edge energy E_b per site
function cntIsland(dmu_kT, T, Eb, eps_f = 0) {
  const kT = KB_EV * T, a = 3.073e-10, om = a * a * Math.sqrt(3) / 2, beta = Eb / a, dmu = dmu_kT * kT - eps_f;   // eV, eV/m
  if (!(dmu > 0)) return { nstar: Infinity, dg_kT: Infinity, rstar_nm: Infinity };
  return { nstar: Math.PI * beta * beta * om / (dmu * dmu), dg_kT: Math.PI * beta * beta * om / dmu / kT, rstar_nm: beta * om / dmu * 1e9 };
}
const API = { createIsland, cntIsland };
if (typeof module !== 'undefined' && module.exports) module.exports = API; else root.SiCIsland = API;
})(typeof self !== 'undefined' ? self : this);
