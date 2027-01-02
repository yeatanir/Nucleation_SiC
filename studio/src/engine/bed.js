// SiC Growth Studio — reacting source bed (graphitization / recrystallization), porous graphite plate and
// parasitic polycrystal deposits. Ports of reactor/source_bed.py and reactor/poly_deposit.py (same order of operations).
(function (root) {
'use strict';
const isNode = typeof module !== 'undefined' && module.exports;
const NU = isNode ? require('./nucleation.js') : root.SiCNucl;
const M_SIC = 40.0962e-3, RHO_SIC = 3210, M_C = 12.011e-3, RHO_GRAPHITE = 1850, SIG = 5.670374419e-8;
const BED_DEFAULTS = { source_grain_mm: 1.0, source_area_factor: 0.8, source_sticking: 0.012, source_porosity: 0.65, residue_density: 550, residue_k: 3.0, plate_pore_mm: 0.05, pore_close: 0.35 };
function bedParams(proc) { const p = Object.assign({}, BED_DEFAULTS); for (const k of Object.keys(BED_DEFAULTS)) if (proc && proc[k] !== undefined) p[k] = +proc[k]; return p; }

// Chen's porous graphite plate: cavity gas cells in [z_source_top + gap, + thickness] become porous graphite, role 'plate'
function addPorousPlate(spec, c, cs) {
  const pp = (spec.process || {}).porous_plate; if (!pp) return false;
  const NR = c.NR; let jtop = -1, anyCav = false;
  for (let k = 0; k < c.N; k++) { if (cs.role[k] === 'source' && c.active[k]) jtop = Math.max(jtop, (k / NR) | 0); if (cs.role[k] === 'growth_cavity' && c.gas[k]) anyCav = true; }
  if (jtop < 0 || !anyCav) return false;
  const z0 = c.zf[jtop + 1] + (pp.gap_mm ?? 10) * 1e-3, z1 = z0 + (pp.thickness_mm ?? 3) * 1e-3; let any = false;
  for (let k = 0; k < c.N; k++) { const j = (k / NR) | 0; if (c.zc[j] > z0 && c.zc[j] < z1 && cs.role[k] === 'growth_cavity' && c.gas[k]) { cs.material[k] = 'porous_graphite'; cs.role[k] = 'plate'; any = true; } }
  return any;
}

function createBed(F) {
  const c = F.case, cs = F.cs, N = c.N, proc = F.spec.process || {}, p = bedParams(proc);
  const src = new Uint8Array(N), plate = new Uint8Array(N), mask = new Uint8Array(N), V = new Float64Array(N), rhoRes = new Float64Array(N), rg = new Float64Array(N);
  const e0 = p.source_porosity, ep = ((proc.porous_plate || {}).porosity ?? 0.4);
  const NSiC = new Float64Array(N), NC = new Float64Array(N), NSi = new Float64Array(N);
  for (let k = 0; k < N; k++) {
    const pgIn = cs.role[k] === 'source' && cs.material[k] === 'porous_graphite';   // porous graphite drawn in the source: a plate, not powder
    src[k] = cs.role[k] === 'source' && !pgIn && c.active[k] ? 1 : 0; plate[k] = (cs.role[k] === 'plate' || pgIn) && c.active[k] ? 1 : 0; mask[k] = src[k] | plate[k];
    V[k] = mask[k] ? c.vol[k] : 0; rhoRes[k] = plate[k] ? RHO_GRAPHITE : p.residue_density; rg[k] = (plate[k] ? 0.5 * p.plate_pore_mm : 0.5 * p.source_grain_mm) * 1e-3;
    NSiC[k] = src[k] ? (1 - e0) * V[k] * RHO_SIC / M_SIC : 0; NC[k] = plate[k] ? (1 - ep) * V[k] * RHO_GRAPHITE / M_C : 0;
  }
  const B = { p, src, plate, mask, V, rhoRes, rg, NSiC, NC, NSi, NSiC0: Float64Array.from(NSiC), NC0: Float64Array.from(NC), recryst: 0, sublimed: 0 };
  B.fractions = function () {
    const fs = new Float64Array(N), fr = new Float64Array(N), e = new Float64Array(N);
    for (let k = 0; k < N; k++) { if (!mask[k]) { e[k] = 1; continue; } fs[k] = NSiC[k] * M_SIC / RHO_SIC / V[k]; fr[k] = NC[k] * M_C / rhoRes[k] / V[k]; e[k] = Math.min(0.98, Math.max(0.02, 1 - fs[k] - fr[k])); }
    return [fs, fr, e];
  };
  B.exchangeArea = function () {
    const [fs, fr, e] = B.fractions(), as = new Float64Array(N), ad = new Float64Array(N), den = Math.max(e0 - p.pore_close, 1e-6);
    for (let k = 0; k < N; k++) { const kk = p.source_area_factor * 3 / rg[k], op = Math.min(1, Math.max(0, (e[k] - p.pore_close) / den)); as[k] = kk * fs[k] * op; ad[k] = kk * (fs[k] + fr[k]) * op; }
    return [as, ad];
  };
  B.hasCarbon = k => mask[k] && NC[k] > 1e-9 * Math.max(B.NSiC0[k], B.NC0[k]) + 1e-30;
  B.graphitized = function () { const [fs, fr] = B.fractions(), g = new Float64Array(N); for (let k = 0; k < N; k++) { const t = fs[k] + fr[k]; g[k] = mask[k] && t > 0 ? fr[k] / Math.max(t, 1e-30) : 0; } return g; };
  B.conductivity = function (k, T, kSiC, kAr, kGr, fr3) {   // mixture conductivity of one bed cell
    const [fs, fr, e] = fr3, rad = 8 / 3 * 0.9 * SIG * T * T * T * 2 * rg[k], kRes = plate[k] ? 0.45 * kGr / 0.6 : p.residue_k;
    return fs[k] * kSiC + fr[k] * kRes + e[k] * (kAr + rad);
  };
  B.update = function (siOut, cOut, dt) {
    if (dt <= 0) return;
    for (let k = 0; k < N; k++) {
      const siT = NSiC[k] + NSi[k], cT = NSiC[k] + NC[k], dsi = -siOut[k] * dt, dc = -cOut[k] * dt; let f = 1;
      if (dsi < 0 && siT + dsi < 0) f = Math.min(f, siT / Math.max(-dsi, 1e-300));
      if (dc < 0 && cT + dc < 0) f = Math.min(f, cT / Math.max(-dc, 1e-300));
      const siN = Math.max(siT + f * dsi, 0), cN = Math.max(cT + f * dc, 0), sN = Math.min(siN, cN);
      if (src[k]) { const dS = sN - NSiC[k]; if (dS < 0) B.sublimed -= dS; else B.recryst += dS; }
      if (mask[k]) { NSiC[k] = sN; NC[k] = cN - sN; NSi[k] = siN - sN; } else { NSiC[k] = 0; NC[k] = 0; NSi[k] = 0; }
    }
  };
  B.stats = function () {
    let m0 = 0, ms = 0, mc = 0, Vs = 0, gv = 0, g50 = 0, emin = Infinity, csmax = -Infinity, sil = 0; const g = B.graphitized(), [fs, , e] = B.fractions();
    for (let k = 0; k < N; k++) { if (!src[k]) continue; m0 += B.NSiC0[k]; ms += NSiC[k]; mc += NC[k]; Vs += V[k]; gv += g[k] * V[k]; if (g[k] > 0.5) g50 += V[k]; emin = Math.min(emin, e[k]); sil += NSi[k];
      const siT = NSiC[k] + NSi[k]; if (siT > 0.01 * B.NSiC0[k]) csmax = Math.max(csmax, (NSiC[k] + NC[k]) / Math.max(siT, 1e-30)); }
    m0 *= M_SIC; ms *= M_SIC; mc *= M_C;
    const out = { source_SiC_left_frac: m0 > 0 ? ms / m0 : 0, source_graphitized_frac: gv / Math.max(Vs, 1e-30), source_graphitized_vol_frac_gt50: g50 / Math.max(Vs, 1e-30),
      source_carbon_g: mc * 1e3, source_SiC_g: ms * 1e3, source_utilization: m0 > 0 ? (B.sublimed - B.recryst) * M_SIC / m0 : 0, source_recryst_g: B.recryst * M_SIC * 1e3,
      source_porosity_min: Number.isFinite(emin) ? emin : 0, source_C_Si_max: Number.isFinite(csmax) ? csmax : 1, source_Si_liquid_g: sil * 28.0855e-3 * 1e3 };
    let Vp = 0, sp = 0, epv = 0; for (let k = 0; k < N; k++) if (plate[k]) { Vp += V[k]; sp += fs[k] * V[k]; epv += e[k] * V[k]; }
    if (Vp > 0) { out.plate_SiC_frac = sp / Vp; out.plate_porosity = epv / Vp; }
    return out;
  };
  B.snapshot = function () {
    const [, , e] = B.fractions(), g = B.graphitized(), NR = c.NR, out = { j: [], i: [], graphitized: [], porosity: [], dSiC: [], C_Si: [], plate: [] }, r4 = v => Math.round(v * 1e4) / 1e4;
    for (let k = 0; k < N; k++) { if (!mask[k]) continue; const siT = NSiC[k] + NSi[k];
      out.j.push((k / NR) | 0); out.i.push(k % NR); out.graphitized.push(r4(g[k])); out.porosity.push(r4(e[k]));
      out.dSiC.push(r4(src[k] && B.NSiC0[k] > 0 ? NSiC[k] / Math.max(B.NSiC0[k], 1e-30) - 1 : 0)); out.C_Si.push(Math.round(Math.min(siT > 1e-30 ? (NSiC[k] + NC[k]) / siT : 0, 99) * 1e3) / 1e3); out.plate.push(plate[k]); }
    return out;
  };
  return B;
}

// parasitic polycrystal: siliconization dose → passivation, nucleation gate, stoichiometric growth, cell filling
function createPoly(F, edgeWindow = 10) {
  const c = F.case, cs = F.cs, NR = c.NR, d0 = ((F.spec.process || {}).wall_passivation_um ?? 30) * 1e-6;
  F._polyNucleated = new Set(); F._polyActive = new Set(); F._wallDose = new Map();
  const P = { H: new Map(), h: new Map(), gasOf: new Map(), vol: 0, cells: [], first: null, zoneH: { seed_edge: 0, walls: 0 }, zoneA: { seed_edge: 0, walls: 0 } };
  const zone = (r, z, fe) => Math.hypot(r - fe[0], z - fe[1]) <= edgeWindow ? 'seed_edge' : 'walls';
  P.step = function (tr, dt, tH, fe) {
    const nuc = F._polyNucleated, act = F._polyActive, dose = F._wallDose;
    for (const w of tr.walls) {
      if (w.J_Si > 0) dose.set(w.key, (dose.get(w.key) || 0) + w.J_Si * dt);
      if (nuc.has(w.key)) { if (w.sigma > 0) act.add(w.key); continue; }   // bare again after etching: regrows once supersaturated
      if (!w.cavity) continue;
      const k = w.key; P.H.set(k, (P.H.get(k) || 0) + NU.edgeRate(1 + w.sigma, w.T_K) * dt);
      const sil = (dose.get(k) || 0) * M_SIC / RHO_SIC >= d0;
      if (P.H.get(k) * w.area_m2 >= 1 || (sil && w.sigma > 0)) { nuc.add(k); act.add(k); if (P.first === null) P.first = tH; }
    }
    let changed = false; const zv = { seed_edge: 0, walls: 0 }, za = { seed_edge: 0, walls: 0 }, cellV = new Map(); let live = 0;
    for (const p of tr.poly) {   // deposit volume growing into each gas cell (all its faces)
      const k = p.key, gk = p.gas[0] * NR + p.gas[1]; let hn;
      if (nuc.has(k)) { hn = Math.max(0, (P.h.get(k) || 0) + p.rate_m_s * dt); if (hn <= 0 && p.rate_m_s <= 0) act.delete(k); }   // film on graphite
      else { const size = +k.split(',')[2] <= 1 ? c.dr[p.gas[1]] : c.dz[p.gas[0]]; hn = Math.max(-size, (P.h.get(k) || 0) + p.rate_m_s * dt); }   // face of a filled cell
      const v = hn * p.area_m2;
      P.h.set(k, hn); P.gasOf.set(k, gk); cellV.set(gk, (cellV.get(gk) || 0) + v); live += v;
      const zn = zone(p.r_mm, p.z_mm, fe); zv[zn] += v; za[zn] += p.area_m2;
    }
    for (const [gk, v] of cellV) {   // a gas cell fills once its deposits reach its volume
      if (v >= c.vol[gk] && cs.role[gk] === 'growth_cavity' && c.gas[gk]) { cs.material[gk] = 'sic_poly'; cs.role[gk] = 'poly'; live -= v;
        for (const [kk, gg] of [...P.gasOf]) if (gg === gk) { P.h.delete(kk); P.gasOf.delete(kk); }
        P.cells.push([(gk / NR) | 0, gk % NR, Math.round(tH * 1e3) / 1e3]); changed = true; }
    }
    let filled = 0; for (const [j, i] of P.cells) { zv[zone(c.rc[i] * 1e3, c.zc[j] * 1e3, fe)] += c.vol[j * NR + i]; filled += c.vol[j * NR + i]; }
    P.vol = filled + live;
    for (const zn of Object.keys(zv)) { P.zoneH[zn] = za[zn] > 0 ? zv[zn] / za[zn] : 0; P.zoneA[zn] = za[zn]; }
    if (changed) F.geometryChanged();
    return changed;
  };
  P.stats = () => ({ poly_mass_g: P.vol * RHO_SIC * 1e3, poly_cells: P.cells.length, poly_faces_nucleated: F._polyNucleated.size, poly_first_nucleation_h: P.first,
    poly_seed_edge_mm: P.zoneH.seed_edge * 1e3, poly_walls_mm: P.zoneH.walls * 1e3, poly_seed_edge_area_cm2: P.zoneA.seed_edge * 1e4, poly_walls_area_cm2: P.zoneA.walls * 1e4 });
  P.snapshot = function () { const faces = []; for (const [k, h] of P.h) { if (h <= 0) continue; const [a, b, d] = k.split(',').map(Number); faces.push([a, b, d, Math.round(h * 1e7) / 1e4]); } return { faces, cells: P.cells.map(([j, i]) => [j, i]) }; };
  return P;
}

const API = { BED_DEFAULTS, bedParams, addPorousPlate, createBed, createPoly, M_SIC, RHO_SIC };
if (isNode) module.exports = API; else root.SiCBed = API;
})(typeof self !== 'undefined' ? self : this);
