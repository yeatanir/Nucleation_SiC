// SiC Growth Studio: wafer-resolved 2D-nucleation risk. Line-for-line port of sic_pvt/reactor/nucleation_map.py
// (local vicinal angle, Brice-type lagging facet, spiral-spaced facet terraces, (r, φ) polytype hazard,
// facet nucleation margin, Yang-type seed-edge guardrail).
(function (root) {
'use strict';
const isNode = typeof module !== 'undefined' && module.exports;
const PH = isNode ? require('./physics.js') : root.SiCPhys;
const BL = 1.0053e-9 / 4, KB = 1.380649e-23, VSIC = 40.0962e-3 / 3210.0 / 6.02214076e23;
const EDGE_J0 = 1e30, EDGE_ONSET_S = 1.43, EDGE_ONSET_T = 2700.0, EDGE_ONSET_J = 1 / 3600;
const EDGE_FG3 = (() => { const kT = KB * EDGE_ONSET_T, n = Math.log(EDGE_J0 / EDGE_ONSET_J); return n * 3 * kT ** 3 * Math.log(EDGE_ONSET_S) ** 2 / (16 * Math.PI * VSIC ** 2); })();
const omega = p => p.a * p.a * Math.sqrt(3) / 2;

function edgeRate(S, T) {
  if (!(S > 1)) return 0;
  const kT = KB * T, lnS = Math.log(Math.max(S, 1 + 1e-12)), dg = 16 * Math.PI * EDGE_FG3 * VSIC ** 2 / (3 * kT * kT * lnS * lnS);
  return EDGE_J0 * Math.exp(-Math.min(dg / kT, 700));
}
const phiGrid = n => Array.from({ length: n }, (_, k) => (k + 0.5) * 2 * Math.PI / n);
// numpy.gradient(h, r): second order inside (non-uniform), first order at the ends
function frontSlope(rIn, hIn) {
  // faces can share a radius (stepped front): average them first, like np.unique + bincount in Python
  const m = new Map(); rIn.forEach((v, i) => { const e = m.get(v) || [0, 0]; e[0] += hIn[i]; e[1]++; m.set(v, e); });
  const r = [...m.keys()].sort((a, b) => a - b), h = r.map(v => m.get(v)[0] / m.get(v)[1]);
  const gu = slopeUnique(r, h), at = new Map(r.map((v, i) => [v, gu[i]]));
  return rIn.map(v => at.get(v));
}
function slopeUnique(r, h) {
  const n = r.length, g = new Array(n).fill(0); if (n < 2) return g;
  g[0] = (h[1] - h[0]) / (r[1] - r[0]); g[n - 1] = (h[n - 1] - h[n - 2]) / (r[n - 1] - r[n - 2]);
  for (let i = 1; i < n - 1; i++) { const hs = r[i] - r[i - 1], hd = r[i + 1] - r[i]; g[i] = (hs * hs * h[i + 1] + (hd * hd - hs * hs) * h[i] - hd * hd * h[i - 1]) / (hs * hd * (hd + hs)); }
  return g;
}
function spiralSpacing(sig, T, p) { const dmu = KB * T * Math.log1p(Math.max(sig, -0.999999)); return dmu > 0 ? 19 * PH.beta(p, T) * omega(p) / dmu : Infinity; }
const sigma1 = (T, p) => 19 * PH.beta(p, T) * omega(p) / (2 * PH.xsAt(p, T) * KB * T);
function facetSigma(sig, T, p) { const s = Math.max(sig, 0), s1 = sigma1(T, p); return s < s1 ? Math.sqrt(s * s1) : s; }

function terraceMap(r, h, sigIn, T, offcut, p, nPhi = 36, tsd = 1e3, Rseed = null, gT = 2, dsdT = 0.01) {
  const n = r.length, sig = sigIn.map(v => Math.max(v, 0)), s = frontSlope(r, h), t0 = Math.tan(offcut * Math.PI / 180), ph = phiGrid(nPhi);
  const tl = [], hc = []; let hmax = -Infinity, hmin = Infinity;
  for (let i = 0; i < n; i++) { const a = [], b = []; for (let k = 0; k < nPhi; k++) { const c = Math.cos(ph[k]), sn = Math.sin(ph[k]); a.push(Math.sqrt((t0 - s[i] * c) ** 2 + (s[i] * sn) ** 2)); const v = h[i] - t0 * r[i] * c; b.push(v); hmax = Math.max(hmax, v); hmin = Math.min(hmin, v); } tl.push(a); hc.push(b); }
  const sf = sig.map((v, i) => facetSigma(v, T[i], p));
  const dsf = n && sig[0] > 1e-4 ? sf[0] - sig[0] : 0;
  const delta = dsf > 0 ? dsf / Math.max(dsdT * Math.max(gT, 1e-3), 1e-9) : 0;
  const facet = hc.map(row => row.map(v => delta > 0 && hmax - hmin > 0 && v >= hmax - delta));
  const R = Rseed != null ? Rseed : (n > 1 ? r[n - 1] + 0.5 * (r[n - 1] - r[n - 2]) : 1);
  const edges = [0]; for (let i = 1; i < n; i++) edges.push(0.5 * (r[i] + r[i - 1])); edges.push(R);
  const dA = []; for (let i = 0; i < n; i++) { const v = Math.PI * ((edges[i + 1] * 1e-3) ** 2 - (edges[i] * 1e-3) ** 2) / nPhi; dA.push(new Array(nPhi).fill(v)); }
  let aF = 0; for (let i = 0; i < n; i++) for (let k = 0; k < nPhi; k++) if (facet[i][k]) aF += dA[i][k];
  const nT = aF * tsd * 1e4, L = [], sigMap = [];
  for (let i = 0; i < n; i++) { const lam = spiralSpacing(sf[i], T[i], p), Lr = [], sr = [];
    for (let k = 0; k < nPhi; k++) { const Lv = tl[i][k] > 0 ? BL / tl[i][k] : Infinity; let v = facet[i][k] ? lam : Lv; if (nT > 0 && nT < 1 && facet[i][k]) v = Math.sqrt(aF / Math.PI); Lr.push(Math.min(v, 1e-3)); sr.push(facet[i][k] ? sf[i] : sig[i]); }
    L.push(Lr); sigMap.push(sr); }
  let cx = NaN, cy = NaN;
  if (aF > 0) { let sx = 0, sy = 0, sw = 0; for (let i = 0; i < n; i++) for (let k = 0; k < nPhi; k++) if (facet[i][k]) { sx += r[i] * Math.cos(ph[k]) * dA[i][k]; sy += r[i] * Math.sin(ph[k]) * dA[i][k]; sw += dA[i][k]; } cx = sx / sw; cy = sy / sw; }
  let smax = 0; for (const v of s) smax = Math.max(smax, Math.abs(v));
  const stats = { facet_area_mm2: aF * 1e6, facet_diameter_mm: 2 * Math.sqrt(aF / Math.PI) * 1e3, facet_center_mm: [cx, cy], facet_tsd_count: nT, facet_lag_mm: delta,
    sigma_facet: n ? sf[0] : 0, grad_T_K_mm: gT, max_front_slope_deg: n ? Math.atan(smax) * 180 / Math.PI : 0 };
  return { L, tl, facet, dA, sigMap, stats };
}

function createNucleationMap(p, offcut, polys = ['4H', '6H', '3C'], nPhi = 36, tsd = 1e3, edgeWindow = 10) {
  const M = { H: null, Hf: Object.fromEntries(polys.map(a => [a, 0])), Hs: {}, r: null, dA: null, seen: null, hist: [], marginMax: {},
    edge: { S_max: 1, T_at_S_max: null, where: null, expected_edge_nuclei: 0, hours_above_onset: 0 } };
  M.step = function (t, dt, stage, r, h, sigIn, T, Rseed, walls, frontEdge, gT = 2, dsdT = 0.01) {
    const sig = sigIn.map(v => Math.max(v, 0)), tm = terraceMap(r, h, sig, T, offcut, p, nPhi, tsd, Rseed, gT, dsdT), { L, facet, dA, sigMap, stats } = tm, n = r.length;
    if (!M.H || M.H[polys[0]].length !== n) { M.H = Object.fromEntries(polys.map(a => [a, Array.from({ length: n }, () => new Array(nPhi).fill(0))])); M.seen = Array.from({ length: n }, () => new Array(nPhi).fill(false)); }
    const nucl = Object.fromEntries(polys.map(a => [a, 0])); let sFac = 0, Lmin = Infinity, Lmax = -Infinity, Lc = 0;
    for (let i = 0; i < n; i++) for (let k = 0; k < nPhi; k++) {
      const lk = PH.localKinetics(sigMap[i][k], T[i], L[i][k], p, polys);
      for (const a of polys) { const inc = lk.rates[a] * dt; M.H[a][i][k] += inc; nucl[a] += inc * dA[i][k]; if (facet[i][k]) M.Hf[a] += inc * dA[i][k]; }
      if (facet[i][k]) { sFac = Math.max(sFac, lk.smax); M.seen[i][k] = true; }
      Lmin = Math.min(Lmin, L[i][k]); Lmax = Math.max(Lmax, L[i][k]); if (i === 0) Lc += L[i][k] / nPhi;
    }
    M.Hs[stage] = (M.Hs[stage] || 0) + polys.reduce((s, a) => s + nucl[a], 0);
    M.r = r; M.dA = dA;
    Object.assign(stats, { t_h: t, L_center_nm: Lc * 1e9, L_min_nm: Lmin * 1e9, L_max_nm: Lmax * 1e9, sigma_s_max_facet: sFac });
    const margin = {};
    if (stats.facet_area_mm2 > 0 && stats.sigma_facet > 0) {
      let fi = -1, fk = -1; for (let i = 0; i < n && fi < 0; i++) for (let k = 0; k < nPhi; k++) if (facet[i][k]) { fi = i; fk = k; break; }
      const target = 1 / Math.max(stats.facet_area_mm2 * 1e-6, 1e-8) / 3600;
      for (const a of polys) { const so = PH.onsetSigma(T[fi], L[fi][fk], p, target, a); margin[a] = isFinite(so) && so > 0 ? stats.sigma_facet / so : 0; M.marginMax[a] = Math.max(M.marginMax[a] || 0, margin[a]); }
    }
    stats.nucleation_margin = margin;
    M.hist.push(stats);
    const edgeNow = walls && walls.length ? M.edgeStep(walls, frontEdge, dt) : null;
    return { stats, edgeNow, L, facet, sigMap };
  };
  M.edgeStep = function (walls, [re, ze], dt) {
    const near = walls.filter(w => Math.hypot(w.r_mm - re, w.z_mm - ze) <= edgeWindow); if (!near.length) return null;
    let k = 0, Jk = 0; for (let q = 0; q < near.length; q++) { const S = 1 + near[q].sigma, J = edgeRate(S, near[q].T_K); M.edge.expected_edge_nuclei += J * near[q].area_m2 * dt; if (S > 1 + near[k].sigma) k = q; }
    const Sk = 1 + near[k].sigma; Jk = edgeRate(Sk, near[k].T_K);
    if (Sk > M.edge.S_max) Object.assign(M.edge, { S_max: Sk, T_at_S_max: near[k].T_K, where: [near[k].r_mm, near[k].z_mm] });
    if (Sk >= EDGE_ONSET_S) M.edge.hours_above_onset += dt / 3600;
    return { S_max: Sk, T_K: near[k].T_K, r_mm: near[k].r_mm, z_mm: near[k].z_mm, J_m2_s: Jk };
  };
  M.result = function () {
    if (!M.H) return { r_mm: [], phi_deg: [], hazard_per_m2: {}, expected_nuclei: {}, facet_nuclei: {}, by_stage: {}, margin_max: {}, facet_mask: [], facet_history: [], edge: M.edge };
    const exp = {}; for (const a of polys) { let s = 0; for (let i = 0; i < M.r.length; i++) for (let k = 0; k < nPhi; k++) s += M.H[a][i][k] * M.dA[i][k]; exp[a] = s; }
    return { r_mm: M.r, phi_deg: phiGrid(nPhi).map(v => v * 180 / Math.PI), hazard_per_m2: M.H, expected_nuclei: exp, facet_nuclei: Object.assign({}, M.Hf), by_stage: Object.assign({}, M.Hs),
      margin_max: Object.assign({}, M.marginMax), facet_mask: M.seen.map(row => row.map(v => +v)), facet_history: M.hist, edge: M.edge, edge_onset_S: EDGE_ONSET_S, edge_gamma_eff_J_m2: Math.cbrt(EDGE_FG3) };
  };
  return M;
}
const API = { BL, EDGE_ONSET_S, edgeRate, frontSlope, phiGrid, spiralSpacing, sigma1, facetSigma, terraceMap, createNucleationMap };
if (isNode) module.exports = API; else root.SiCNucl = API;
})(typeof self !== 'undefined' ? self : this);
