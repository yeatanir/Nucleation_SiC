// SiC Growth Studio — vapour transport, boule growth and the end-to-end run (port of reactor/transport.py + pipeline.py).
(function (root) {
'use strict';
const isNode = typeof module !== 'undefined' && module.exports;
const PH = isNode ? require('./physics.js') : root.SiCPhys;
const GE = isNode ? require('./geometry.js') : root.SiCGeom;
const FU = isNode ? require('./furnace.js') : root.SiCFurnace;
const SPECIES = ['Si', 'Si2C', 'SiC2'], M_SIC = 40.0962e-3, RHO_SIC = 3210, BL = 2.51325e-10, POLYS = ['4H', '6H', '3C'];

function bandChol(A, N, W) { // in-place banded Cholesky, A[k*(W+1)+(k-m)] = A_km (m<=k)
  for (let k = 0; k < N; k++) { const rk = k * (W + 1);
    for (let m = Math.max(0, k - W); m <= k; m++) { const rm = m * (W + 1); let v = A[rk + k - m]; for (let q = Math.max(0, k - W, m - W); q < m; q++) v -= A[rk + k - q] * A[rm + m - q];
      if (m === k) A[rk] = Math.sqrt(Math.max(v, 1e-300)); else A[rk + k - m] = v / A[rm]; } }
}
function bandSolve(A, N, W, b) {
  const x = Float64Array.from(b);
  for (let k = 0; k < N; k++) { const rk = k * (W + 1); let v = x[k]; for (let q = Math.max(0, k - W); q < k; q++) v -= A[rk + k - q] * x[q]; x[k] = v / A[rk]; }
  for (let k = N - 1; k >= 0; k--) { let v = x[k]; for (let i = k + 1; i <= Math.min(N - 1, k + W); i++) v -= A[i * (W + 1) + i - k] * x[i]; x[k] = v / A[k * (W + 1)]; }
  return x;
}

function solveTransport(F, alphaIn, picard = 3) {
  const c = F.case, cs = F.cs, NR = c.NR, NZ = c.NZ, T = F.T, P = Math.max(F.pressure, 1);
  const proc = F.spec.process || {}, a = alphaIn ?? proc.condensation_coefficient ?? 0.1, wallEq = proc.wall_condition === 'equilibrium';
  const cav = new Uint8Array(c.N); let any = false, i0 = NR, i1 = -1, j0 = NZ, j1 = -1;
  for (let k = 0; k < c.N; k++) if (cs.role[k] === 'growth_cavity' && c.gas[k]) { cav[k] = 1; any = true; const j = (k / NR) | 0, i = k - j * NR; i0 = Math.min(i0, i); i1 = Math.max(i1, i); j0 = Math.min(j0, j); j1 = Math.max(j1, j); }
  if (!any) return null;
  const srcCell = k => cs.role[k] === 'source' && c.active[k], xtal = k => cs.material[k] === 'sic_crystal' && c.active[k];
  const faces = [];
  for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) { const k = j * NR + i; if (!cav[k]) continue;
    for (const [dj, di, d] of [[0, 1, 'e'], [0, -1, 'w'], [1, 0, 'n'], [-1, 0, 's']]) {
      const jj = j + dj, ii = i + di; if (jj < 0 || jj >= NZ || ii < 0 || ii >= NR) continue; const kk = jj * NR + ii; if (cav[kk]) continue;
      const kind = srcCell(kk) ? 'source' : xtal(kk) ? 'crystal' : (c.active[kk] ? 'wall' : 'none');
      if (kind === 'none' || (kind === 'wall' && !wallEq)) continue;
      const area = d === 'e' || d === 'w' ? 2 * Math.PI * (d === 'e' ? c.rf[i + 1] : c.rf[i]) * c.dz[j] : Math.PI * (c.rf[i + 1] ** 2 - c.rf[i] ** 2);
      faces.push({ k, j, i, kk, area, half: d === 'e' || d === 'w' ? c.dr[i] / 2 : c.dz[j] / 2, kind, d });
    } }
  const nr = i1 - i0 + 1, nz = j1 - j0 + 1, n = nr * nz, W = nr, sub = (j, i) => (j - j0) * nr + (i - i0);
  const xv = new Float64Array(c.N); for (let k = 0; k < c.N; k++) if (cav[k]) { const pe = PH.peq(T[k]); xv[k] = Math.min(0.9, Math.max(0, (pe.Si + pe.Si2C + pe.SiC2) / P)); }
  let p = {}, flux = {};
  for (let it = 0; it < Math.max(1, picard); it++) {
    p = {}; flux = {};
    for (const s of SPECIES) {
      const g = new Float64Array(c.N); for (let k = 0; k < c.N; k++) if (cav[k]) g[k] = PH.diffAr(s, T[k], P) / Math.max(1e-3, 1 - xv[k]) / (PH.RG * T[k]);
      const A = new Float64Array(n * (W + 1)), rhs = new Float64Array(n);
      for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) { const k = j * NR + i, q = sub(j, i); if (!cav[k]) { A[q * (W + 1)] = 1; continue; }
        if (i < i1 && cav[k + 1]) { const G = 2 * Math.PI * c.rf[i + 1] * c.dz[j] / (c.dr[i] / (2 * g[k]) + c.dr[i + 1] / (2 * g[k + 1])); A[q * (W + 1)] += G; A[(q + 1) * (W + 1)] += G; A[(q + 1) * (W + 1) + 1] -= G; }
        if (j < j1 && cav[k + NR]) { const G = Math.PI * (c.rf[i + 1] ** 2 - c.rf[i] ** 2) / (c.dz[j] / (2 * g[k]) + c.dz[j + 1] / (2 * g[k + NR])); A[q * (W + 1)] += G; A[(q + nr) * (W + 1)] += G; A[(q + nr) * (W + 1) + nr] -= G; } }
      const bf = faces.map(f => { const Ts = T[f.kk], kHK = a / Math.sqrt(2 * Math.PI * PH.MOLAR[s] * PH.RG * Ts), pe = PH.peq(Ts)[s], gi = g[f.k] / f.half, Gb = f.area / (1 / gi + 1 / kHK), q = sub(f.j, f.i); A[q * (W + 1)] += Gb; rhs[q] += Gb * pe; return { q, Gb, pe, gi, kHK }; });
      for (let q = 0; q < n; q++) A[q * (W + 1)] += 1e-30;
      bandChol(A, n, W); const x = bandSolve(A, n, W, rhs);
      const field = new Float64Array(c.N).fill(NaN); for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) if (cav[j * NR + i]) field[j * NR + i] = x[sub(j, i)];
      p[s] = field; flux[s] = bf.map(b => [b.Gb * (x[b.q] - b.pe), (x[b.q] * b.gi + b.kHK * b.pe) / (b.gi + b.kHK)]);
    }
    for (let k = 0; k < c.N; k++) if (cav[k]) xv[k] = 0.5 * xv[k] + 0.5 * Math.min(0.9, Math.max(0, (p.Si[k] + p.Si2C[k] + p.SiC2[k]) / P));
  }
  let srcTot = 0, depTot = 0; const front = [];
  faces.forEach((f, q) => {
    const J = {}, pf = {}; for (const s of SPECIES) { J[s] = flux[s][q][0] / f.area; pf[s] = flux[s][q][1]; }
    const JC = J.Si2C + 2 * J.SiC2;
    if (f.kind === 'source') srcTot -= JC * f.area;
    else if (f.kind === 'crystal') { depTot += JC * f.area;
      if (f.d === 'n') { const Ts = T[f.kk], pe = PH.peq(Ts), S = (pf.Si2C + 2 * pf.SiC2) / (pe.Si2C + 2 * pe.SiC2);
        front.push({ r_mm: c.rc[f.i] * 1e3, z_mm: c.zf[f.j + 1] * 1e3, T_K: Ts, p_face: pf, J, J_C: JC, sigma_v: S - 1, rate_mm_h: JC * M_SIC / RHO_SIC * 1e3 * 3600, i: f.i, area_m2: f.area }); } }
  });
  front.sort((x, y) => x.r_mm - y.r_mm);
  return { p, front, source_flux_mol_s: srcTot, deposit_flux_mol_s: depTot };
}

function createBoule(F) {
  const c = F.case, cs = F.cs, cols = [], zSeed = {};
  for (let i = 0; i < c.NR; i++) { let jm = -1; for (let j = 0; j < c.NZ; j++) if (cs.role[j * c.NR + i] === 'seed') { jm = j; break; } if (jm >= 0) { cols.push(i); zSeed[i] = c.zf[jm]; } }
  const th = new Float64Array(c.NR);
  return { cols, zSeed, th, seedRadius: () => cols.length ? c.rf[Math.max(...cols) + 1] * 1e3 : 0,
    grow(rates, dt) { let changed = false;
      for (const [is, v] of Object.entries(rates)) { const i = +is; if (!(i in zSeed)) continue; th[i] += Math.max(0, v) * dt; const zf = zSeed[i] - th[i];
        for (let j = c.NZ - 1; j >= 0; j--) { const k = j * c.NR + i; if (cs.role[k] === 'growth_cavity' && c.gas[k] && c.zc[j] > zf && c.zc[j] < zSeed[i]) { cs.material[k] = 'sic_crystal'; cs.role[k] = 'boule'; changed = true; } } }
      if (changed) F.geometryChanged(); return changed; } };
}

function prepare(spec) { const cs = GE.resolve(spec, PH.MATERIALS); return { cs, F: FU.createFurnace(spec, cs) }; }

function fieldSnapshot(F, tr) {
  const c = F.case, T = new Float32Array(c.N), Q = new Float32Array(c.N);
  for (let k = 0; k < c.N; k++) { T[k] = (c.active[k] || c.cold[k]) ? F.T[k] : 0; Q[k] = c.active[k] ? F.P * F.ind.weights[k] / c.vol[k] : 0; }
  const s = { t_h: F.t, T_K: Array.from(T, v => Math.round(v * 10) / 10), Q_W_m3: Array.from(Q, v => Math.round(v)) };
  if (tr) { s.p_Pa = {}; for (const sp of SPECIES) s.p_Pa[sp] = Array.from(tr.p[sp], v => Number.isFinite(v) ? Math.round(v * 1000) / 1000 : 0); }
  return s;
}
function geometryPayload(F) {
  const cs = F.cs, mats = [...new Set(cs.material)].sort(), code = new Map(mats.map((m, k) => [m, k]));
  return { rf_mm: Array.from(cs.grid.rf), zf_mm: Array.from(cs.grid.zf), NR: cs.grid.NR, NZ: cs.grid.NZ, materials: mats, material_index: cs.material.map(m => code.get(m)), region: Array.from(cs.grid.region), roles: Object.fromEntries(cs.regionRole), region_material: Object.fromEntries(cs.regionMaterial) };
}

function runCase(spec, opts = {}, onProgress) {
  const t0 = Date.now(), { cs, F } = prepare(spec), proc = spec.process || {};
  const kin = PH.kinParams(opts.kinetics || proc.kinetics_js), offcut = proc.offcut_deg ?? 4, terrace = BL / Math.tan(Math.max(offcut, 0.05) * Math.PI / 180) * (opts.terrace_multiplier || 1);
  const boule = createBoule(F), total = opts.hours ?? FU.recipeDuration(F.recipe), every = opts.output_every_h ?? 0.25, nOut = Math.max(1, Math.round(total / every));
  const series = [], profiles = [], snaps = [], hazard = {}; let rFront = null, peak = null, lastField = -1e9;
  const fieldsEvery = opts.fields_every_h ?? 2;
  for (let kk = 0; kk < nOut; kk++) {
    F.advance(every, opts.dt_s ?? 180);
    const rc = FU.recipeAt(F.recipe, F.t), row = F.record(rc);
    let s = 0, n = 0; for (let k = 0; k < F.case.N; k++) if (cs.role[k] === 'seed') { s += F.T[k]; n++; } row.seed_T_K = n ? s / n : 0;
    let tr = null; if (row.seed_T_K - 273.15 >= (opts.transport_above_C ?? 1700)) tr = solveTransport(F);
    if (tr && tr.front.length) {
      const fr = tr.front, dt = every * 3600, sig = fr.map(f => f.sigma_v), r = fr.map(f => f.r_mm), Ts = fr.map(f => f.T_K), rate = fr.map(f => f.rate_mm_h), smax = [];
      fr.forEach((f, q) => { const lk = PH.localKinetics(Math.max(0, sig[q]), Ts[q], terrace, kin, POLYS); smax.push(lk.smax); for (const al of POLYS) { if (!hazard[al] || hazard[al].length !== fr.length) hazard[al] = new Array(fr.length).fill(0); hazard[al][q] += lk.rates[al] * dt; } });
      rFront = r; peak = !peak || peak.length !== sig.length ? sig.slice() : peak.map((v, q) => Math.max(v, sig[q]));
      boule.grow(Object.fromEntries(fr.map(f => [f.i, f.rate_mm_h / 3.6e6])), dt);
      const wsum = fr.reduce((a, f) => a + f.area_m2, 0);
      Object.assign(row, { sigma_v_center: sig[0], sigma_v_edge: sig[sig.length - 1], sigma_v_max: Math.max(...sig), rate_center_mm_h: rate[0], rate_mean_mm_h: fr.reduce((a, f) => a + f.rate_mm_h * f.area_m2, 0) / wsum, sigma_terrace_max: Math.max(...smax), thickness_center_mm: boule.cols.length ? boule.th[Math.min(...boule.cols)] * 1e3 : 0, source_flux_mol_s: tr.source_flux_mol_s });
      profiles.push({ t_h: F.t, r_mm: r, T_K: Ts, sigma_v: sig, rate_mm_h: rate, sigma_terrace_max: smax, p_face: Object.fromEntries(SPECIES.map(sp => [sp, fr.map(f => f.p_face[sp])])) });
    }
    if (F.t - lastField >= fieldsEvery - 1e-9 || kk === nOut - 1) { snaps.push(fieldSnapshot(F, tr)); lastField = F.t; }
    series.push(row);
    if (onProgress) onProgress(F.t / total, row);
  }
  const nuclei = {}; let totalN = 0;
  if (rFront) { const edges = [0]; for (let q = 1; q < rFront.length; q++) edges.push((rFront[q] + rFront[q - 1]) / 2); edges.push(boule.seedRadius());
    for (const al of POLYS) { let s = 0; for (let q = 0; q < rFront.length; q++) s += hazard[al][q] * Math.PI * ((edges[q + 1] * 1e-3) ** 2 - (edges[q] * 1e-3) ** 2); nuclei[al] = s; totalN += s; } }
  const minC = boule.cols.length ? Math.min(...boule.cols) : 0, maxC = boule.cols.length ? Math.max(...boule.cols) : 0;
  return {
    schema: 'sic_pvt.reactor_result.v1', engine: 'browser',
    summary: { furnace: spec.name, duration_h: F.t, seed_diameter_mm: 2 * boule.seedRadius(), offcut_deg: offcut, terrace_width_nm: terrace * 1e9,
      final_thickness_center_mm: boule.th[minC] * 1e3, final_thickness_edge_mm: boule.th[maxC] * 1e3, peak_sigma_v: peak ? Math.max(...peak) : 0,
      expected_2D_nuclei: nuclei, expected_2D_nuclei_total: totalN, foreign_polytype_fraction: totalN > 0 ? ((nuclei['6H'] || 0) + (nuclei['3C'] || 0)) / totalN : 0,
      P_step_flow_only: Math.exp(-totalN), max_generator_kW: Math.max(...series.map(r => r.generator_W)) / 1e3, problems: cs.problems, runtime_s: (Date.now() - t0) / 1e3 },
    series, seed_profiles: profiles, fields: snaps, geometry: geometryPayload(F),
    nucleation: { r_mm: rFront || [], hazard_per_m2: hazard, peak_sigma_v: peak || [] },
    boule: { r_mm: Array.from(F.case.rc, v => v * 1e3), thickness_mm: Array.from(boule.th, v => v * 1e3), seed_columns: boule.cols },
  };
}
function steadyCase(spec, TsetC, Pa) {
  const { F } = prepare(spec); F.steady(TsetC, Pa); const tr = solveTransport(F);
  return { power_W: F.P, generator_W: F.P / F.eff, pyrometers: Object.fromEntries(Object.keys(F.case.pyro).map(k => [k, F.pyrometer(k)])), fields: fieldSnapshot(F, tr), geometry: geometryPayload(F), front: tr ? tr.front : [], deposit_flux_mol_s: tr ? tr.deposit_flux_mol_s : 0 };
}
const API = { SPECIES, solveTransport, runCase, steadyCase, prepare, geometryPayload };
if (isNode) module.exports = API; else root.SiCEngine = API;
})(typeof self !== 'undefined' ? self : this);
