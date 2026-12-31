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

const SI_AT = { Si: 1, Si2C: 2, SiC2: 1 }, C_AT = { Si: 0, Si2C: 1, SiC2: 2 }, EXPO = { Si: -1, Si2C: -1, SiC2: 1 };
const REACTIVE = new Set(['graphite', 'porous_graphite', 'graphite_felt', 'rigid_felt']);
const pSiLiq = T => 101325 * Math.exp(-384e3 / PH.RG * (1 / T - 1 / 3538));
function rayleighAr(Tm, dT, L, P) { const mu = 2.1e-5 * Math.pow(Tm / 300, 0.7), rho = P * 0.039948 / (PH.RG * Tm), k = 0.0177 * Math.pow(Tm / 300, 0.72); return 9.81 / Tm * dT * L ** 3 / ((mu / rho) * (k / (rho * 520))); }
// Port of reactor/transport.py: Hertz–Knudsen coupled to Si/C activities (stoichiometric crystal faces), reactive + leaking graphite walls.
function solveTransport(F, alphaIn, maxIter = 80, tol = 3e-6) {
  const c = F.case, cs = F.cs, NR = c.NR, NZ = c.NZ, T = F.T, P = Math.max(F.pressure, 1), proc = F.spec.process || {};
  const a = alphaIn ?? proc.condensation_coefficient ?? 0.1, wallMode = proc.wall_condition || 'reactive';
  const aWall = wallMode === 'equilibrium' ? a : (proc.wall_sticking ?? 0.02), kLeak = wallMode !== 'inert' ? (proc.wall_permeance_m_s ?? 1e-3) : 0, stoich = proc.surface_model !== 'carbon_limited';
  const cav = new Uint8Array(c.N); let any = false, i0 = NR, i1 = -1, j0 = NZ, j1 = -1;
  for (let k = 0; k < c.N; k++) if (cs.role[k] === 'growth_cavity' && c.gas[k]) { cav[k] = 1; any = true; const j = (k / NR) | 0, i = k - j * NR; i0 = Math.min(i0, i); i1 = Math.max(i1, i); j0 = Math.min(j0, j); j1 = Math.max(j1, j); }
  if (!any) return null;
  const srcCell = k => cs.role[k] === 'source' && c.active[k], xtal = k => cs.material[k] === 'sic_crystal' && c.active[k], wallOk = k => c.active[k] && !cav[k] && !srcCell(k) && !xtal(k) && REACTIVE.has(cs.material[k]);
  // faces in the Python order: direction blocks e, w, n, s; within each, cavity cells in row-major order
  const faces = [];
  for (const [dj, di, d] of [[0, 1, 0], [0, -1, 1], [1, 0, 2], [-1, 0, 3]])
    for (let j = 0; j < NZ; j++) for (let i = 0; i < NR; i++) { const k = j * NR + i; if (!cav[k]) continue; const jj = j + dj, ii = i + di; if (jj < 0 || jj >= NZ || ii < 0 || ii >= NR) continue; const kk = jj * NR + ii; if (cav[kk]) continue;
      const kind = srcCell(kk) ? 0 : xtal(kk) ? 1 : wallOk(kk) ? 2 : -1; if (kind < 0 || (kind === 2 && wallMode === 'inert')) continue;
      const area = d <= 1 ? 2 * Math.PI * (d === 0 ? c.rf[i + 1] : c.rf[i]) * c.dz[j] : Math.PI * (c.rf[i + 1] ** 2 - c.rf[i] ** 2), half = d <= 1 ? c.dr[i] / 2 : c.dz[j] / 2, Ts = T[kk], pe = PH.peq(Ts);
      const f = { k, j, i, d, kind, area, half, Ts, peq: SPECIES.map(s => pe[s]), aCmin: kind === 1 ? pe.Si / pSiLiq(Ts) : 1, aC: 1, xW: 1, GR: [], GL: [], gi: [0, 0, 0], pc: [0, 0, 0] };
      SPECIES.forEach((s, q) => { const kHK = 1 / Math.sqrt(2 * Math.PI * PH.MOLAR[s] * PH.RG * Ts); f.GR[q] = (kind === 2 ? aWall : a) * kHK; f.GL[q] = kind === 2 ? kLeak / (PH.RG * Ts) : 0; });
      faces.push(f); }
  const xEq = new Float64Array(c.N); for (let k = 0; k < c.N; k++) if (cav[k]) { const pe = PH.peq(T[k]); xEq[k] = Math.min(0.9, Math.max(0, (pe.Si + pe.Si2C + pe.SiC2) / P)); }
  let xv = Float64Array.from(xEq); const st = F._transportState;
  if (st && st.xv.length === c.N) { for (const f of faces) { const v = st.aC.get(`${f.j},${f.i},${f.d}`); f.aC = Math.min(1, Math.max(f.aCmin, v ?? 1)); const w = st.xW ? st.xW.get(`${f.j},${f.i},${f.d}`) : undefined; f.xW = Math.min(1, Math.max(1e-12, w ?? 1)); } for (let k = 0; k < c.N; k++) if (cav[k] && st.xv[k] > 0) xv[k] = Math.min(0.9, Math.max(0, st.xv[k] * Math.min(1, st.P / P))); }
  const nr = i1 - i0 + 1, nz = j1 - j0 + 1, n = nr * nz, W = nr, sub = (j, i) => (j - j0) * nr + (i - i0);
  const p = {}; let it = 0;
  const solveSpecies = () => SPECIES.forEach((s, q) => {
      const g = new Float64Array(c.N); for (let k = 0; k < c.N; k++) if (cav[k]) g[k] = PH.diffAr(s, T[k], P, proc.diffusivity) / Math.max(1e-3, 1 - xv[k]) / (PH.RG * T[k]);
      const A = new Float64Array(n * (W + 1)), rhs = new Float64Array(n);
      for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) { const k = j * NR + i, u = sub(j, i); if (!cav[k]) { A[u * (W + 1)] = 1; continue; }
        if (i < i1 && cav[k + 1]) { const G = 2 * Math.PI * c.rf[i + 1] * c.dz[j] / (c.dr[i] / (2 * g[k]) + c.dr[i + 1] / (2 * g[k + 1])); A[u * (W + 1)] += G; A[(u + 1) * (W + 1)] += G; A[(u + 1) * (W + 1) + 1] -= G; }
        if (j < j1 && cav[k + NR]) { const G = Math.PI * (c.rf[i + 1] ** 2 - c.rf[i] ** 2) / (c.dz[j] / (2 * g[k]) + c.dz[j + 1] / (2 * g[k + NR])); A[u * (W + 1)] += G; A[(u + nr) * (W + 1)] += G; A[(u + nr) * (W + 1) + nr] -= G; } }
      for (const f of faces) { const gi = g[f.k] / f.half, GR = f.GR[q], GL = f.GL[q], den = gi + GR + GL, ps = f.peq[q] * (f.kind === 1 ? f.aC ** EXPO[s] : f.kind === 2 ? f.xW ** SI_AT[s] : 1), u = sub(f.j, f.i); f.gi[q] = gi; A[u * (W + 1)] += f.area * gi * (GR + GL) / den; rhs[u] += f.area * gi * GR * ps / den; }
      for (let u = 0; u < n; u++) A[u * (W + 1)] += 1e-30;
      bandChol(A, n, W); const x = bandSolve(A, n, W, rhs);
      const fld = new Float64Array(c.N).fill(NaN); for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) if (cav[j * NR + i]) fld[j * NR + i] = x[sub(j, i)];
      p[s] = fld; for (const f of faces) f.pc[q] = fld[f.k];
    });
  for (it = 1; it <= maxIter; it++) {
    solveSpecies();
    let dx = 0; for (let k = 0; k < c.N; k++) if (cav[k]) { const xn = Math.min(0.9, Math.max(0, (p.Si[k] + p.Si2C[k] + p.SiC2[k]) / P)); dx = Math.max(dx, Math.abs(xn - xv[k])); xv[k] = 0.5 * xv[k] + 0.5 * xn; }
    let da = 0;
    if (stoich) for (const f of faces) if (f.kind === 1) { const an = stoichAC(f), la = 0.3 * Math.log(f.aC) + 0.7 * Math.log(an); da = Math.max(da, Math.abs(la - Math.log(f.aC))); f.aC = Math.exp(la); }
    for (const f of faces) if (f.kind === 2) { const xn = wallXSi(f), lw = 0.3 * Math.log(f.xW) + 0.7 * Math.log(xn); da = Math.max(da, Math.abs(lw - Math.log(f.xW))); f.xW = Math.exp(lw); }
    if (it >= 3 && dx < tol && da < tol) break;
  }
  solveSpecies();   // final pass consistent with the converged a_C and x_v
  F._transportState = { aC: new Map(faces.filter(f => f.kind === 1).map(f => [`${f.j},${f.i},${f.d}`, f.aC])), xW: new Map(faces.filter(f => f.kind === 2).map(f => [`${f.j},${f.i},${f.d}`, f.xW])), xv: Float64Array.from(xv), P };
  const budget = { Si: { source: 0, crystal: 0, wall: 0, leak: 0 }, C: { source: 0, crystal: 0, wall: 0, leak: 0 } }, front = [];
  for (const f of faces) {
    const pf = {}, Jw = {}; let jsi = 0, jc = 0, lsi = 0, lc = 0;
    SPECIES.forEach((s, q) => { const ps = f.peq[q] * (f.kind === 1 ? f.aC ** EXPO[s] : f.kind === 2 ? f.xW ** SI_AT[s] : 1), v = (f.gi[q] * f.pc[q] + f.GR[q] * ps) / (f.gi[q] + f.GR[q] + f.GL[q]); pf[s] = v; Jw[s] = f.GR[q] * (v - ps); jsi += SI_AT[s] * Jw[s]; jc += C_AT[s] * Jw[s]; lsi += SI_AT[s] * f.GL[q] * v; lc += C_AT[s] * f.GL[q] * v; });
    const key = f.kind === 0 ? 'source' : f.kind === 1 ? 'crystal' : 'wall', sg = f.kind === 0 ? -1 : 1;
    budget.Si[key] += sg * jsi * f.area; budget.C[key] += sg * jc * f.area; if (f.kind === 2) { budget.Si.leak += lsi * f.area; budget.C.leak += lc * f.area; }
    if (f.kind === 1 && f.d === 2) {
      const pe = { Si: f.peq[0], Si2C: f.peq[1], SiC2: f.peq[2] }, sig = Math.sqrt(Math.max(pf.Si, 0) * Math.max(pf.SiC2, 0) / (pe.Si * pe.SiC2)) - 1;
      let regime = 'stoichiometric'; if (stoich && f.aC >= 1 - 1e-9 && jc > jsi * (1 + 1e-6)) regime = 'C-rich'; else if (stoich && f.aC <= f.aCmin * (1 + 1e-9) && jsi > jc * (1 + 1e-6)) regime = 'Si-rich';
      front.push({ r_mm: c.rc[f.i] * 1e3, z_mm: c.zf[f.j + 1] * 1e3, T_K: f.Ts, p_face: pf, J: Jw, J_C: jc, J_Si: jsi, sigma_v: sig, sigma_carrier: (pf.Si2C + 2 * pf.SiC2) / (pe.Si2C + 2 * pe.SiC2) - 1,
        a_C: f.aC, a_Si: f.aCmin / f.aC, C_Si_vapour: (pf.Si2C + 2 * pf.SiC2) / Math.max(pf.Si + 2 * pf.Si2C + pf.SiC2, 1e-30), regime, excess_C: Math.max(jc - jsi, 0), excess_Si: Math.max(jsi - jc, 0),
        rate_mm_h: Math.min(jsi, jc) * M_SIC / RHO_SIC * 1e3 * 3600, i: f.i, area_m2: f.area });
    }
  }
  front.sort((x, y) => x.r_mm - y.r_mm);
  let tmin = Infinity, tmax = -Infinity, ts = 0, nc = 0, jlo = NZ, jhi = -1; for (let k = 0; k < c.N; k++) if (cav[k]) { tmin = Math.min(tmin, T[k]); tmax = Math.max(tmax, T[k]); ts += T[k]; nc++; const j = (k / NR) | 0; jlo = Math.min(jlo, j); jhi = Math.max(jhi, j); }
  let dzm = 0; for (let j = 0; j < NZ; j++) dzm += c.dz[j]; dzm /= NZ;
  const Ra = rayleighAr(ts / nc, tmax - tmin, c.zc[jhi] - c.zc[jlo] + dzm, P);
  return { p, front, source_flux_mol_s: budget.C.source, deposit_flux_mol_s: budget.C.crystal, balance: budget, rayleigh: Ra, iterations: it };
}
function wallXSi(f) {   // bare graphite: zero net Si exchange; x = 1 (SiC + C) where Si would deposit
  const S_ = [1, 2, 1], Aq = [0, 1, 2].map(q => f.GR[q] * f.gi[q] * f.pc[q] / (f.gi[q] + f.GR[q] + f.GL[q])), Bq = [0, 1, 2].map(q => f.GR[q] * (f.gi[q] + f.GL[q]) * f.peq[q] / (f.gi[q] + f.GR[q] + f.GL[q]));
  const fn = x => { let s = 0; for (let q = 0; q < 3; q++) s += (Aq[q] - Bq[q] * x ** S_[q]) * S_[q]; return s; };
  if (fn(1) >= 0) return 1;
  let lo = Math.log(1e-12), hi = 0; for (let k = 0; k < 60; k++) { const m = 0.5 * (lo + hi); if (fn(Math.exp(m)) > 0) lo = m; else hi = m; }
  return Math.exp(0.5 * (lo + hi));
}
function stoichAC(f) {
  const Wt = [0, 1, 2].map(q => f.gi[q] * f.GR[q] / (f.gi[q] + f.GR[q])), D = [1, 1, -1], E = [-1, -1, 1];
  const fn = aC => { let s = 0; for (let q = 0; q < 3; q++) s += (f.pc[q] - f.peq[q] * aC ** E[q]) * Wt[q] * D[q]; return s; };
  if (fn(1) <= 0) return 1; if (fn(f.aCmin) >= 0) return f.aCmin;
  let lo = Math.log(f.aCmin), hi = 0; for (let k = 0; k < 60; k++) { const m = 0.5 * (lo + hi); if (fn(Math.exp(m)) > 0) hi = m; else lo = m; }
  return Math.exp(0.5 * (lo + hi));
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

function fieldSnapshot(F, tr, boule) {
  const c = F.case, T = new Float32Array(c.N), Q = new Float32Array(c.N);
  for (let k = 0; k < c.N; k++) { T[k] = (c.active[k] || c.cold[k]) ? F.T[k] : 0; Q[k] = c.active[k] ? F.P * F.ind.weights[k] / c.vol[k] : 0; }
  const s = { t_h: F.t, T_K: Array.from(T, v => Math.round(v * 10) / 10), Q_W_m3: Array.from(Q, v => Math.round(v)), power_W: F.P };
  if (boule) s.boule_mm = Array.from(boule.th, v => Math.round(v * 1e7) / 1e4);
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
  const chem = { aCmin: Infinity, aCmax: -Infinity, aSimax: -Infinity, hC: 0, hS: 0, siWall: 0, siLeak: 0, Ra: 0 };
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
      const edgesNow = [0]; for (let q = 1; q < r.length; q++) edgesNow.push((r[q] + r[q - 1]) / 2); edgesNow.push(boule.seedRadius());
      let nucNow = 0; for (const al of POLYS) for (let q = 0; q < r.length; q++) nucNow += hazard[al][q] * Math.PI * ((edgesNow[q + 1] * 1e-3) ** 2 - (edgesNow[q] * 1e-3) ** 2);
      Object.assign(row, { sigma_v_center: sig[0], sigma_v_edge: sig[sig.length - 1], sigma_v_max: Math.max(...sig), rate_center_mm_h: rate[0], rate_edge_mm_h: rate[rate.length - 1], expected_nuclei_so_far: nucNow, rate_mean_mm_h: fr.reduce((a, f) => a + f.rate_mm_h * f.area_m2, 0) / wsum, sigma_terrace_max: Math.max(...smax), thickness_center_mm: boule.cols.length ? boule.th[Math.min(...boule.cols)] * 1e3 : 0, source_flux_mol_s: tr.source_flux_mol_s });
      const aC = fr.map(f => f.a_C), aSi = fr.map(f => f.a_Si), reg = fr.map(f => f.regime), nC = reg.filter(x => x === 'C-rich').length, nS = reg.filter(x => x === 'Si-rich').length;
      Object.assign(row, { a_C_center: aC[0], a_C_edge: aC[aC.length - 1], a_C_max: Math.max(...aC), a_Si_max: Math.max(...aSi), C_Si_center: fr[0].C_Si_vapour, faces_C_rich: nC, faces_Si_rich: nS, Si_wall_uptake_mol_s: tr.balance.Si.wall, Si_leak_mol_s: tr.balance.Si.leak, rayleigh: tr.rayleigh });
      chem.aCmin = Math.min(chem.aCmin, ...aC); chem.aCmax = Math.max(chem.aCmax, ...aC); chem.aSimax = Math.max(chem.aSimax, ...aSi); chem.hC += every * (nC > 0); chem.hS += every * (nS > 0); chem.siWall += tr.balance.Si.wall * dt; chem.siLeak += tr.balance.Si.leak * dt; chem.Ra = Math.max(chem.Ra, tr.rayleigh);
      profiles.push({ t_h: F.t, r_mm: r, T_K: Ts, sigma_v: sig, rate_mm_h: rate, sigma_terrace_max: smax, a_C: aC, a_Si: aSi, regime: reg, C_Si: fr.map(f => f.C_Si_vapour), p_face: Object.fromEntries(SPECIES.map(sp => [sp, fr.map(f => f.p_face[sp])])) });
    }
    let snapNow = null;
    if (F.t - lastField >= fieldsEvery - 1e-9 || kk === nOut - 1) { snapNow = fieldSnapshot(F, tr, boule); snaps.push(snapNow); lastField = F.t; }
    series.push(row);
    if (onProgress) onProgress(F.t / total, row, snapNow);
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
      P_step_flow_only: Math.exp(-totalN), front_a_C_range: [isFinite(chem.aCmin) ? chem.aCmin : null, isFinite(chem.aCmax) ? chem.aCmax : null], front_a_Si_max: isFinite(chem.aSimax) ? chem.aSimax : null, hours_with_C_rich_front: chem.hC, hours_with_Si_rich_front: chem.hS, Si_taken_up_by_walls_g: chem.siWall * 28.0855, Si_lost_through_walls_g: chem.siLeak * 28.0855, max_rayleigh: chem.Ra, surface_model: proc.surface_model || 'stoichiometric', wall_condition: proc.wall_condition || 'reactive', max_generator_kW: Math.max(...series.map(r => r.generator_W)) / 1e3, problems: cs.problems, runtime_s: (Date.now() - t0) / 1e3 },
    series, seed_profiles: profiles, fields: snaps, geometry: geometryPayload(F),
    nucleation: { r_mm: rFront || [], hazard_per_m2: hazard, peak_sigma_v: peak || [] },
    boule: { r_mm: Array.from(F.case.rc, v => v * 1e3), thickness_mm: Array.from(boule.th, v => v * 1e3), seed_columns: boule.cols },
  };
}
function steadyCase(spec, TsetC, Pa) {
  const { F } = prepare(spec); F.steady(TsetC, Pa); const tr = solveTransport(F);
  return { power_W: F.P, generator_W: F.P / F.eff, pyrometers: Object.fromEntries(Object.keys(F.case.pyro).map(k => [k, F.pyrometer(k)])), fields: fieldSnapshot(F, tr, createBoule(F)), geometry: geometryPayload(F), front: tr ? tr.front : [], deposit_flux_mol_s: tr ? tr.deposit_flux_mol_s : 0, rayleigh: tr ? tr.rayleigh : 0, balance: tr ? tr.balance : null };
}
const API = { SPECIES, solveTransport, runCase, steadyCase, prepare, geometryPayload };
if (isNode) module.exports = API; else root.SiCEngine = API;
})(typeof self !== 'undefined' ? self : this);
