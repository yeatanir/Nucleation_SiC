// SiC Growth Studio — vapour transport, boule growth and the end-to-end run (port of reactor/transport.py + pipeline.py).
(function (root) {
'use strict';
const isNode = typeof module !== 'undefined' && module.exports;
const PH = isNode ? require('./physics.js') : root.SiCPhys;
const GE = isNode ? require('./geometry.js') : root.SiCGeom;
const FU = isNode ? require('./furnace.js') : root.SiCFurnace;
const NU = isNode ? require('./nucleation.js') : root.SiCNucl;
const BD = isNode ? require('./bed.js') : root.SiCBed;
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
// Port of reactor/transport.py: Hertz–Knudsen coupled to Si/C activities (stoichiometric crystal and polycrystal faces),
// reactive + leaking + passivating graphite walls, and the porous source bed / plate as volumetric Hertz–Knudsen sinks.
function solveTransport(F, alphaIn, maxIter = 150, tol = 3e-6) {
  const c = F.case, cs = F.cs, NR = c.NR, NZ = c.NZ, T = F.T, P = Math.max(F.pressure, 1), proc = F.spec.process || {};
  const a = alphaIn ?? proc.condensation_coefficient ?? 0.1, wallMode = proc.wall_condition || 'reactive';
  const aWall = wallMode === 'equilibrium' ? a : (proc.wall_sticking ?? 0.02), kLeak = wallMode !== 'inert' ? (proc.wall_permeance_m_s ?? 1e-3) : 0, stoich = proc.surface_model !== 'carbon_limited';
  const cav = new Uint8Array(c.N); let any = false;
  for (let k = 0; k < c.N; k++) if (cs.role[k] === 'growth_cavity' && c.gas[k]) { cav[k] = 1; any = true; }
  if (!any) return null;
  if (!F.bed || F.bed.mask.length !== c.N) F.bed = BD.createBed(F);
  const bed = F.bed, dom = new Uint8Array(c.N); let i0 = NR, i1 = -1, j0 = NZ, j1 = -1;
  for (let k = 0; k < c.N; k++) if (cav[k] || (bed.mask[k] && c.active[k])) { dom[k] = 1; const j = (k / NR) | 0, i = k - j * NR; i0 = Math.min(i0, i); i1 = Math.max(i1, i); j0 = Math.min(j0, j); j1 = Math.max(j1, j); }
  const xtal = k => cs.material[k] === 'sic_crystal' && c.active[k], polyCell = k => cs.role[k] === 'poly' && c.active[k];
  const wallOk = k => c.active[k] && !dom[k] && !xtal(k) && !polyCell(k) && REACTIVE.has(cs.material[k]);
  const nucleated = new Set([...(F._polyNucleated || [])].filter(k => F._polyActive && F._polyActive.has(k))), dose = F._wallDose || new Map(), d0 = (proc.wall_passivation_um ?? 30) * 1e-6;
  // faces in the Python order: direction blocks e, w, n, s; within each, domain cells in row-major order
  const faces = [];
  for (const [dj, di, d] of [[0, 1, 0], [0, -1, 1], [1, 0, 2], [-1, 0, 3]])
    for (let j = 0; j < NZ; j++) for (let i = 0; i < NR; i++) { const k = j * NR + i; if (!dom[k]) continue; const jj = j + dj, ii = i + di; if (jj < 0 || jj >= NZ || ii < 0 || ii >= NR) continue; const kk = jj * NR + ii; if (dom[kk]) continue;
      let kind = xtal(kk) ? 1 : polyCell(kk) ? 3 : wallOk(kk) ? 2 : -1; const key = `${jj},${ii},${d}`;
      if (kind === 2 && cav[k] && nucleated.has(key)) kind = 3;
      if (kind < 0 || (kind === 2 && wallMode === 'inert')) continue;
      const area = d <= 1 ? 2 * Math.PI * (d === 0 ? c.rf[i + 1] : c.rf[i]) * c.dz[j] : Math.PI * (c.rf[i + 1] ** 2 - c.rf[i] ** 2), half = d <= 1 ? c.dr[i] / 2 : c.dz[j] / 2, Ts = T[kk], pe = PH.peq(Ts);
      const isX = kind === 1 || kind === 3, pas = kind === 2 && d0 > 0 ? 1 / (1 + (dose.get(key) || 0) * M_SIC / RHO_SIC / d0) : 1;
      const f = { k, j, i, d, kind, key, isX, area, half, Ts, peq: SPECIES.map(s => pe[s]), aCmin: isX ? pe.Si / pSiLiq(Ts) : 1, aC: 1, xW: 1, GR: [], GL: [], gi: [0, 0, 0], pc: [0, 0, 0] };
      SPECIES.forEach((s, q) => { const kHK = 1 / Math.sqrt(2 * Math.PI * PH.MOLAR[s] * PH.RG * Ts); f.GR[q] = (kind === 2 ? aWall * pas : a) * kHK; f.GL[q] = kind === 2 ? kLeak / (PH.RG * Ts) : 0; });
      faces.push(f); }
  // porous bed: Bruggeman diffusivity and Hertz–Knudsen exchange with the grains (Chen 2026 ESI eqs 2-6)
  const [, , epsB] = bed.fractions(), [aSub, aDep] = bed.exchangeArea(), cells = [];
  const st = F._transportState, prevB = st && st.aCB ? st.aCB : new Map();
  for (let k = 0; k < c.N; k++) { if (!(bed.mask[k] && c.active[k])) continue; const Tb = T[k], pe = PH.peq(Tb), hasC = bed.hasCarbon(k), aCmin = pe.Si / pSiLiq(Tb), j = (k / NR) | 0, i = k - j * NR;
    const b = { k, j, i, Tb, peq: SPECIES.map(s => pe[s]), KB0: SPECIES.map(s => bed.p.source_sticking * c.vol[k] / Math.sqrt(2 * Math.PI * PH.MOLAR[s] * PH.RG * Tb)), hasC, aCmin, PB: SPECIES.map(s => pe[s]) };
    b.KB = b.KB0.map(v => v * aSub[k]); b.aC = hasC ? 1 : Math.min(1, Math.max(aCmin, prevB.get(`${j},${i}`) ?? 1)); cells.push(b); }
  const porf = k => bed.mask[k] && c.active[k] ? Math.max(epsB[k], bed.p.pore_close) ** 1.5 : 1;
  const xEq = new Float64Array(c.N); for (let k = 0; k < c.N; k++) if (dom[k]) { const pe = PH.peq(T[k]); xEq[k] = Math.min(0.9, Math.max(0, (pe.Si + pe.Si2C + pe.SiC2) / P)); }
  let xv = Float64Array.from(xEq);
  if (st && st.xv.length === c.N) { for (const f of faces) { const v = st.aC.get(`${f.j},${f.i},${f.d}`); f.aC = Math.min(1, Math.max(f.aCmin, v ?? 1)); const w = st.xW ? st.xW.get(`${f.j},${f.i},${f.d}`) : undefined; f.xW = Math.min(1, Math.max(1e-12, w ?? 1)); } for (let k = 0; k < c.N; k++) if (dom[k] && st.xv[k] > 0) xv[k] = Math.min(0.9, Math.max(0, st.xv[k] * Math.min(1, st.P / P))); }
  const nr = i1 - i0 + 1, nz = j1 - j0 + 1, n = nr * nz, W = nr, sub = (j, i) => (j - j0) * nr + (i - i0);
  const pstar = (f, q, s) => f.peq[q] * (f.isX ? f.aC ** EXPO[s] : f.kind === 2 ? f.xW ** SI_AT[s] : 1);
  const p = {}; let it = 0;
  const solveSpecies = () => SPECIES.forEach((s, q) => {
      const g = new Float64Array(c.N); for (let k = 0; k < c.N; k++) if (dom[k]) g[k] = porf(k) * PH.diffAr(s, T[k], P, proc.diffusivity) / Math.max(1e-3, 1 - xv[k]) / (PH.RG * T[k]);
      const A = new Float64Array(n * (W + 1)), rhs = new Float64Array(n);
      for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) { const k = j * NR + i, u = sub(j, i); if (!dom[k]) { A[u * (W + 1)] = 1; continue; }
        if (i < i1 && dom[k + 1]) { const G = 2 * Math.PI * c.rf[i + 1] * c.dz[j] / (c.dr[i] / (2 * g[k]) + c.dr[i + 1] / (2 * g[k + 1])); A[u * (W + 1)] += G; A[(u + 1) * (W + 1)] += G; A[(u + 1) * (W + 1) + 1] -= G; }
        if (j < j1 && dom[k + NR]) { const G = Math.PI * (c.rf[i + 1] ** 2 - c.rf[i] ** 2) / (c.dz[j] / (2 * g[k]) + c.dz[j + 1] / (2 * g[k + NR])); A[u * (W + 1)] += G; A[(u + nr) * (W + 1)] += G; A[(u + nr) * (W + 1) + nr] -= G; } }
      for (const f of faces) { const gi = g[f.k] / f.half, GR = f.GR[q], GL = f.GL[q], den = gi + GR + GL, u = sub(f.j, f.i); f.gi[q] = gi; A[u * (W + 1)] += f.area * gi * (GR + GL) / den; rhs[u] += f.area * gi * GR * pstar(f, q, s) / den; }
      for (const b of cells) { const u = sub(b.j, b.i); A[u * (W + 1)] += b.KB[q]; rhs[u] += b.KB[q] * b.peq[q] * b.aC ** EXPO[s]; }
      for (let u = 0; u < n; u++) A[u * (W + 1)] += 1e-30;
      bandChol(A, n, W); const x = bandSolve(A, n, W, rhs);
      const fld = new Float64Array(c.N).fill(NaN); for (let j = j0; j <= j1; j++) for (let i = i0; i <= i1; i++) if (dom[j * NR + i]) fld[j * NR + i] = x[sub(j, i)];
      p[s] = fld; for (const f of faces) f.pc[q] = fld[f.k]; for (const b of cells) b.PB[q] = fld[b.k];
    });
  for (it = 1; it <= maxIter; it++) {
    solveSpecies();
    let dx = 0; for (let k = 0; k < c.N; k++) if (dom[k]) { const xn = Math.min(0.9, Math.max(0, (p.Si[k] + p.Si2C[k] + p.SiC2[k]) / P)); dx = Math.max(dx, Math.abs(xn - xv[k])); xv[k] = 0.5 * xv[k] + 0.5 * xn; }
    if (cells.length && it <= 20) {   // condensing cells use the full solid area (frozen after 20 sweeps)
      let ch = false; for (const b of cells) SPECIES.forEach((s, q) => { const v = b.KB0[q] * (b.PB[q] > b.peq[q] * b.aC ** EXPO[s] ? aDep[b.k] : aSub[b.k]); if (v !== b.KB[q]) { b.KB[q] = v; ch = true; } });
      if (ch) dx = Math.max(dx, 1);
    }
    let da = 0;
    for (const b of cells) if (!b.hasC) { const an = stoichAC({ gi: [1e30, 1e30, 1e30], GR: b.KB, pc: b.PB, peq: b.peq, aCmin: b.aCmin }), la = 0.3 * Math.log(b.aC) + 0.7 * Math.log(an); da = Math.max(da, Math.abs(la - Math.log(b.aC))); b.aC = Math.exp(la); }
    if (stoich) for (const f of faces) if (f.isX) { const an = stoichAC(f), la = 0.3 * Math.log(f.aC) + 0.7 * Math.log(an); da = Math.max(da, Math.abs(la - Math.log(f.aC))); f.aC = Math.exp(la); }
    for (const f of faces) if (f.kind === 2) { const xn = wallXSi(f), lw = 0.3 * Math.log(f.xW) + 0.7 * Math.log(xn); da = Math.max(da, Math.abs(lw - Math.log(f.xW))); f.xW = Math.exp(lw); }
    if (it >= 3 && dx < tol && da < tol) break;
  }
  solveSpecies();   // final pass consistent with the converged a_C and x_v
  F._transportState = { aC: new Map(faces.filter(f => f.isX).map(f => [`${f.j},${f.i},${f.d}`, f.aC])), xW: new Map(faces.filter(f => f.kind === 2).map(f => [`${f.j},${f.i},${f.d}`, f.xW])), xv: Float64Array.from(xv), P, aCB: new Map(cells.map(b => [`${b.j},${b.i}`, b.aC])) };
  const budget = { Si: { source: 0, crystal: 0, poly: 0, wall: 0, leak: 0 }, C: { source: 0, crystal: 0, poly: 0, wall: 0, leak: 0 } }, front = [], walls = [], poly = [];
  const siOut = new Float64Array(c.N), cOut = new Float64Array(c.N);
  for (const b of cells) { let rs = 0, rc = 0; SPECIES.forEach((s, q) => { const R = b.KB[q] * (b.peq[q] * b.aC ** EXPO[s] - b.PB[q]); rs += SI_AT[s] * R; rc += C_AT[s] * R; }); siOut[b.k] = rs; cOut[b.k] = rc; budget.Si.source += rs; budget.C.source += rc; }
  for (const f of faces) {
    const pf = {}, Jw = {}; let jsi = 0, jc = 0, lsi = 0, lc = 0;
    SPECIES.forEach((s, q) => { const ps = pstar(f, q, s), v = (f.gi[q] * f.pc[q] + f.GR[q] * ps) / (f.gi[q] + f.GR[q] + f.GL[q]); pf[s] = v; Jw[s] = f.GR[q] * (v - ps); jsi += SI_AT[s] * Jw[s]; jc += C_AT[s] * Jw[s]; lsi += SI_AT[s] * f.GL[q] * v; lc += C_AT[s] * f.GL[q] * v; });
    const lab = f.kind === 1 ? 'crystal' : f.kind === 3 ? 'poly' : 'wall';
    budget.Si[lab] += jsi * f.area; budget.C[lab] += jc * f.area; if (f.kind === 2) { budget.Si.leak += lsi * f.area; budget.C.leak += lc * f.area; }
    const sgw = Math.sqrt(Math.max(pf.Si, 0) * Math.max(pf.SiC2, 0) / (f.peq[0] * f.peq[2])) - 1;
    if (f.kind === 2) walls.push({ r_mm: (f.d === 0 ? c.rf[f.i + 1] : f.d === 1 ? c.rf[f.i] : c.rc[f.i]) * 1e3, z_mm: (f.d === 2 ? c.zf[f.j + 1] : f.d === 3 ? c.zf[f.j] : c.zc[f.j]) * 1e3, T_K: f.Ts,
      sigma: sgw, J_Si: jsi, area_m2: f.area, key: f.key, cavity: !!cav[f.k] });
    if (f.kind === 3) poly.push({ key: f.key, gas: [f.j, f.i], T_K: f.Ts, r_mm: (f.d === 0 ? c.rf[f.i + 1] : f.d === 1 ? c.rf[f.i] : c.rc[f.i]) * 1e3, z_mm: (f.d === 2 ? c.zf[f.j + 1] : f.d === 3 ? c.zf[f.j] : c.zc[f.j]) * 1e3, J_Si: jsi, J_C: jc, area_m2: f.area, a_C: f.aC, rate_m_s: Math.min(jsi, jc) * M_SIC / RHO_SIC, sigma: sgw });
    if (f.kind === 1 && f.d === 2) {
      const pe = { Si: f.peq[0], Si2C: f.peq[1], SiC2: f.peq[2] }, sig = sgw;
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
  return { p, front, walls, poly, bed: { si_out: siOut, c_out: cOut }, source_flux_mol_s: budget.C.source, deposit_flux_mol_s: budget.C.crystal, balance: budget, rayleigh: Ra, iterations: it };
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

function fieldSnapshot(F, tr, boule, poly) {
  const c = F.case, T = new Float32Array(c.N), Q = new Float32Array(c.N);
  for (let k = 0; k < c.N; k++) { T[k] = (c.active[k] || c.cold[k]) ? F.T[k] : 0; Q[k] = c.active[k] ? F.P * F.ind.weights[k] / c.vol[k] : 0; }
  const s = { t_h: F.t, T_K: Array.from(T, v => Math.round(v * 10) / 10), Q_W_m3: Array.from(Q, v => Math.round(v)), power_W: F.P };
  if (boule) s.boule_mm = Array.from(boule.th, v => Math.round(v * 1e7) / 1e4);
  if (tr) { s.p_Pa = {}; for (const sp of SPECIES) s.p_Pa[sp] = Array.from(tr.p[sp], v => Number.isFinite(v) ? Math.round(v * 1000) / 1000 : 0); }
  if (F.bed) s.bed = F.bed.snapshot();
  if (poly) s.poly = poly.snapshot();
  return s;
}
function geometryPayload(F) {
  const cs = F.cs, mats = [...new Set(cs.material)].sort(), code = new Map(mats.map((m, k) => [m, k]));
  return { rf_mm: Array.from(cs.grid.rf), zf_mm: Array.from(cs.grid.zf), NR: cs.grid.NR, NZ: cs.grid.NZ, materials: mats, material_index: cs.material.map(m => code.get(m)), region: Array.from(cs.grid.region), roles: Object.fromEntries(cs.regionRole), region_material: Object.fromEntries(cs.regionMaterial) };
}

function runCase(spec, opts = {}, onProgress) {
  const t0 = Date.now(), { cs, F } = prepare(spec), proc = spec.process || {};
  const kin = PH.kinParams(opts.kinetics || proc.kinetics_js), offcut = proc.offcut_deg ?? 4, terrace = BL / Math.tan(Math.max(offcut, 0.05) * Math.PI / 180) * (opts.terrace_multiplier || 1);
  const boule = createBoule(F), total = opts.hours ?? FU.recipeDuration(F.recipe), every = opts.output_every_h ?? 0.25, times = FU.outputTimes(F.recipe, total, every), nOut = times.length;
  const nmap = NU.createNucleationMap(kin, offcut, POLYS, proc.n_phi ?? 36, proc.tsd_density_cm2 ?? 1e3, proc.edge_window_mm ?? 10), gStart = FU.recipeGrowthStart(F.recipe);
  const startup = { sigma_peak_pump: 0, sigma_peak_first_hour: 0, S_edge_peak_startup: 1 }; let tPrev = 0;
  const series = [], profiles = [], snaps = [], hazard = {}; let rFront = null, peak = null, lastField = -1e9;
  const chem = { aCmin: Infinity, aCmax: -Infinity, aSimax: -Infinity, hC: 0, hS: 0, siWall: 0, siLeak: 0, Ra: 0 };
  const fieldsEvery = opts.fields_every_h ?? 2;
  const poly = BD.createPoly(F, proc.edge_window_mm ?? 10); let zSeed = 0;
  for (let j = 0; j < F.case.NZ && !zSeed; j++) for (let i = 0; i < F.case.NR; i++) if (cs.role[j * F.case.NR + i] === 'seed') { zSeed = F.case.zf[j] * 1e3; break; }
  for (let kk = 0; kk < nOut; kk++) {
    const dtOut = (times[kk] - tPrev) * 3600; F.advance(times[kk] - tPrev, opts.dt_s ?? 180); tPrev = times[kk];
    const rc = FU.recipeAt(F.recipe, F.t), row = F.record(rc);
    let s = 0, n = 0; for (let k = 0; k < F.case.N; k++) if (cs.role[k] === 'seed') { s += F.T[k]; n++; } row.seed_T_K = n ? s / n : 0;
    let tr = null; if (row.seed_T_K - 273.15 >= (opts.transport_above_C ?? 1700)) tr = solveTransport(F);
    if (tr && tr.front.length) {
      const fr = tr.front, dt = dtOut, sig = fr.map(f => f.sigma_v), r = fr.map(f => f.r_mm), Ts = fr.map(f => f.T_K), rate = fr.map(f => f.rate_mm_h), smax = [];
      fr.forEach((f, q) => { const lk = PH.localKinetics(Math.max(0, sig[q]), Ts[q], terrace, kin, POLYS); smax.push(lk.smax); for (const al of POLYS) { if (!hazard[al] || hazard[al].length !== fr.length) hazard[al] = new Array(fr.length).fill(0); hazard[al][q] += lk.rates[al] * dt; } });
      const hmm = fr.map(f => boule.th[f.i] * 1e3), [gT, dsdT] = frontGradients(F, fr);
      const nst = nmap.step(F.t, dt, rc.stage, r, hmm, sig, Ts, boule.seedRadius(), tr.walls.concat(tr.poly), [boule.seedRadius(), fr[fr.length - 1].z_mm], gT, dsdT), fst = nst.stats, edgeNow = nst.edgeNow;
      Object.assign(row, { facet_diameter_mm: fst.facet_diameter_mm, facet_offset_mm: fst.facet_area_mm2 > 0 ? Math.hypot(fst.facet_center_mm[0], fst.facet_center_mm[1]) : 0,
        front_slope_max_deg: fst.max_front_slope_deg, facet_lag_mm: fst.facet_lag_mm, sigma_facet: fst.sigma_facet, grad_T_crystal_K_mm: fst.grad_T_K_mm,
        margin_4H: fst.nucleation_margin['4H'] || 0, margin_6H: fst.nucleation_margin['6H'] || 0, margin_3C: fst.nucleation_margin['3C'] || 0,
        terrace_facet_nm: fst.L_max_nm, expected_nuclei_map_so_far: Object.values(nmap.Hs).reduce((a, b) => a + b, 0), S_edge_max: edgeNow ? edgeNow.S_max : null });
      if (rc.stage === 'Pump-down') startup.sigma_peak_pump = Math.max(startup.sigma_peak_pump, Math.max(...sig));
      if ((rc.stage === 'Pump-down' || rc.stage === 'Growth') && F.t <= gStart + 1 + 1e-9) { if (rc.stage === 'Growth') startup.sigma_peak_first_hour = Math.max(startup.sigma_peak_first_hour, Math.max(...sig)); if (edgeNow) startup.S_edge_peak_startup = Math.max(startup.S_edge_peak_startup, edgeNow.S_max); }
      rFront = r; peak = !peak || peak.length !== sig.length ? sig.slice() : peak.map((v, q) => Math.max(v, sig[q]));
      boule.grow(Object.fromEntries(fr.map(f => [f.i, f.rate_mm_h / 3.6e6])), dt);
      const wsum = fr.reduce((a, f) => a + f.area_m2, 0);
      const edgesNow = [0]; for (let q = 1; q < r.length; q++) edgesNow.push((r[q] + r[q - 1]) / 2); edgesNow.push(boule.seedRadius());
      let nucNow = 0; for (const al of POLYS) for (let q = 0; q < r.length; q++) nucNow += hazard[al][q] * Math.PI * ((edgesNow[q + 1] * 1e-3) ** 2 - (edgesNow[q] * 1e-3) ** 2);
      Object.assign(row, { sigma_v_center: sig[0], sigma_v_edge: sig[sig.length - 1], sigma_v_max: Math.max(...sig), rate_center_mm_h: rate[0], rate_edge_mm_h: rate[rate.length - 1], expected_nuclei_so_far: nucNow, rate_mean_mm_h: fr.reduce((a, f) => a + f.rate_mm_h * f.area_m2, 0) / wsum, sigma_terrace_max: Math.max(...smax), thickness_center_mm: boule.cols.length ? boule.th[Math.min(...boule.cols)] * 1e3 : 0, source_flux_mol_s: tr.source_flux_mol_s });
      const aC = fr.map(f => f.a_C), aSi = fr.map(f => f.a_Si), reg = fr.map(f => f.regime), nC = reg.filter(x => x === 'C-rich').length, nS = reg.filter(x => x === 'Si-rich').length;
      Object.assign(row, { a_C_center: aC[0], a_C_edge: aC[aC.length - 1], a_C_max: Math.max(...aC), a_Si_max: Math.max(...aSi), C_Si_center: fr[0].C_Si_vapour, faces_C_rich: nC, faces_Si_rich: nS, Si_wall_uptake_mol_s: tr.balance.Si.wall, Si_leak_mol_s: tr.balance.Si.leak, rayleigh: tr.rayleigh });
      chem.aCmin = Math.min(chem.aCmin, ...aC); chem.aCmax = Math.max(chem.aCmax, ...aC); chem.aSimax = Math.max(chem.aSimax, ...aSi); chem.hC += dt / 3600 * (nC > 0); chem.hS += dt / 3600 * (nS > 0); chem.siWall += tr.balance.Si.wall * dt; chem.siLeak += tr.balance.Si.leak * dt; chem.Ra = Math.max(chem.Ra, tr.rayleigh);
      profiles.push({ t_h: F.t, r_mm: r, T_K: Ts, sigma_v: sig, rate_mm_h: rate, sigma_terrace_max: smax, a_C: aC, a_Si: aSi, regime: reg, C_Si: fr.map(f => f.C_Si_vapour), p_face: Object.fromEntries(SPECIES.map(sp => [sp, fr.map(f => f.p_face[sp])])) });
    }
    if (tr) {   // source bed (graphitization / recrystallization) and polycrystal deposits evolve with the transport rates
      F.bed.update(tr.bed.si_out, tr.bed.c_out, dtOut);
      poly.step(tr, dtOut, F.t, [boule.seedRadius(), tr.front.length ? tr.front[tr.front.length - 1].z_mm : zSeed]);
      Object.assign(row, F.bed.stats(), poly.stats(), { Si_poly_mol_s: tr.balance.Si.poly, Si_source_mol_s: tr.balance.Si.source, Si_crystal_mol_s: tr.balance.Si.crystal });
    }
    let snapNow = null;
    if (F.t - lastField >= fieldsEvery - 1e-9 || kk === nOut - 1) { snapNow = fieldSnapshot(F, tr, boule, poly); snaps.push(snapNow); lastField = F.t; }
    series.push(row);
    if (onProgress) onProgress(F.t / total, row, snapNow, profiles.length ? profiles[profiles.length - 1] : null);
  }
  const nuclei = {}; let totalN = 0;
  if (rFront) { const edges = [0]; for (let q = 1; q < rFront.length; q++) edges.push((rFront[q] + rFront[q - 1]) / 2); edges.push(boule.seedRadius());
    for (const al of POLYS) { let s = 0; for (let q = 0; q < rFront.length; q++) s += hazard[al][q] * Math.PI * ((edges[q + 1] * 1e-3) ** 2 - (edges[q] * 1e-3) ** 2); nuclei[al] = s; totalN += s; } }
  const nm = nmap.result(), mapTot = Object.values(nm.expected_nuclei).reduce((a, b) => a + b, 0), lastF = nm.facet_history.length ? nm.facet_history[nm.facet_history.length - 1] : {};
  const minC = boule.cols.length ? Math.min(...boule.cols) : 0, maxC = boule.cols.length ? Math.max(...boule.cols) : 0;
  return {
    schema: 'sic_pvt.reactor_result.v1', engine: 'browser',
    summary: { furnace: spec.name, duration_h: F.t, seed_diameter_mm: 2 * boule.seedRadius(), offcut_deg: offcut, terrace_width_nm: terrace * 1e9,
      final_thickness_center_mm: boule.th[minC] * 1e3, final_thickness_edge_mm: boule.th[maxC] * 1e3, peak_sigma_v: peak ? Math.max(...peak) : 0,
      expected_2D_nuclei: nm.expected_nuclei, expected_2D_nuclei_total: mapTot, expected_2D_nuclei_nominal_terrace: nuclei, expected_2D_nuclei_nominal_total: totalN,
      foreign_polytype_fraction: mapTot > 0 ? ((nm.expected_nuclei['6H'] || 0) + (nm.expected_nuclei['3C'] || 0)) / mapTot : 0,
      facet_share_of_nuclei: mapTot > 0 ? Object.values(nm.facet_nuclei).reduce((a, b) => a + b, 0) / mapTot : 0, nuclei_by_stage: nm.by_stage, nucleation_margin_max: nm.margin_max,
      final_facet_diameter_mm: lastF.facet_diameter_mm ?? 0, final_facet_center_mm: lastF.facet_center_mm ?? [null, null],
      edge_S_max: nm.edge.S_max, edge_expected_nuclei: nm.edge.expected_edge_nuclei, edge_hours_above_onset: nm.edge.hours_above_onset, edge_onset_S: nm.edge_onset_S, startup,
      P_step_flow_only: Math.exp(-mapTot), front_a_C_range: [isFinite(chem.aCmin) ? chem.aCmin : null, isFinite(chem.aCmax) ? chem.aCmax : null], front_a_Si_max: isFinite(chem.aSimax) ? chem.aSimax : null, hours_with_C_rich_front: chem.hC, hours_with_Si_rich_front: chem.hS, Si_taken_up_by_walls_g: chem.siWall * 28.0855, Si_lost_through_walls_g: chem.siLeak * 28.0855, max_rayleigh: chem.Ra, surface_model: proc.surface_model || 'stoichiometric', wall_condition: proc.wall_condition || 'reactive', max_generator_kW: Math.max(...series.map(r => r.generator_W)) / 1e3, problems: cs.problems, runtime_s: (Date.now() - t0) / 1e3,
      ...(F.bed ? Object.fromEntries(Object.entries(F.bed.stats()).map(([k, v]) => ['final_' + k, v])) : {}), ...Object.fromEntries(Object.entries(poly.stats()).map(([k, v]) => ['final_' + k, v])) },
    series, seed_profiles: profiles, fields: snaps, geometry: geometryPayload(F),
    nucleation: { r_mm: rFront || [], hazard_per_m2: hazard, peak_sigma_v: peak || [] }, nucleation_map: nm,
    boule: { r_mm: Array.from(F.case.rc, v => v * 1e3), thickness_mm: Array.from(boule.th, v => v * 1e3), seed_columns: boule.cols },
  };
}
// axial gradient in the solid behind the front centre (K/mm) and dσ/dT (1/K): same as pipeline.front_gradients
function frontGradients(F, fr) {
  const c = F.case, cs = F.cs, NR = c.NR, f0 = fr[0], i = f0.i, zf = f0.z_mm * 1e-3; let jm = -1;
  for (let j = 0; j < c.NZ; j++) { const k = j * NR + i, cav = cs.role[k] === 'growth_cavity' && c.gas[k]; if (c.active[k] && !cav && c.zc[j] > zf && c.zc[j] - zf <= 0.012) jm = Math.max(jm, j); }
  let g = 2; if (jm >= 0) { const dz = (c.zc[jm] - zf) * 1e3; if (dz > 0) g = Math.max((f0.T_K - F.T[jm * NR + i]) / dz, 0.05); }
  const lp = T => { const p = PH.peq(T); return 0.5 * Math.log(p.Si * p.SiC2); };
  return [g, (lp(f0.T_K + 1) - lp(f0.T_K - 1)) / 2];
}
function steadyCase(spec, TsetC, Pa) {
  const { F } = prepare(spec); F.steady(TsetC, Pa); const tr = solveTransport(F);
  return { power_W: F.P, generator_W: F.P / F.eff, pyrometers: Object.fromEntries(Object.keys(F.case.pyro).map(k => [k, F.pyrometer(k)])), fields: fieldSnapshot(F, tr, createBoule(F)), geometry: geometryPayload(F), front: tr ? tr.front : [], deposit_flux_mol_s: tr ? tr.deposit_flux_mol_s : 0, rayleigh: tr ? tr.rayleigh : 0, balance: tr ? tr.balance : null };
}
const API = { SPECIES, solveTransport, runCase, steadyCase, prepare, geometryPayload };
if (isNode) module.exports = API; else root.SiCEngine = API;
})(typeof self !== 'undefined' ? self : this);
