// SiC Growth Studio — induction heating + transient furnace heat transfer on any resolved furnace.
// Port of sic_pvt/reactor/{induction,thermal}.py. Linear algebra: banded complex LDLᵀ (induction) and
// PCG with a lagged banded-Cholesky preconditioner (heat), both on the structured r–z grid.
(function (root) {
'use strict';
const PH = (typeof module !== 'undefined' && module.exports) ? require('./physics.js') : root.SiCPhys;
const GE = (typeof module !== 'undefined' && module.exports) ? require('./geometry.js') : root.SiCGeom;
const RA = (typeof module !== 'undefined' && module.exports) ? require('./radiation.js') : root.SiCRad;
const BD = (typeof module !== 'undefined' && module.exports) ? require('./bed.js') : root.SiCBed;
const { SIG, MATERIALS } = PH;
const MU0 = 4e-7 * Math.PI;

const RECIPE_DEFAULTS = { Tset: 2050, tHeat: 5.2, tPump: 0.5, tGrow: 19.6, Tset2: 1960, tGrow2: 4.7, tCool: 34, coolSteps: 5, Tend: 1050, Phigh: 86660, Pgrow: 267, Pcool: 13332, tRepress: 0.5, tHold: 0, pumpShape: 'log' };
function recipeAt(R0, t) {
  if (R0 && R0.points && R0.points.length) {
    const P = R0.points, last = P[P.length - 1][0], on = t <= last;
    const it = (col, log) => { if (t <= P[0][0]) return P[0][col]; if (t >= last) return P[P.length - 1][col]; let k = 0; while (P[k + 1][0] < t) k++; const f = (t - P[k][0]) / (P[k + 1][0] - P[k][0]); return log ? Math.exp(Math.log(P[k][col]) + f * (Math.log(P[k + 1][col]) - Math.log(P[k][col]))) : P[k][col] + f * (P[k + 1][col] - P[k][col]); };
    const p = it(2, true), grow = p <= (R0.growth_pressure_max_Pa || 2000);
    return { stage: !on ? 'Off' : grow ? 'Growth' : 'Ramp', Tsp: on ? it(1) + 273.15 : 300, P: p, on, grow: grow && on };
  }
  const R = Object.assign({}, RECIPE_DEFAULTS, R0 || {}), g2 = R.tGrow2 || 0;
  const t1 = R.tHeat + (R.tHold || 0), t2 = t1 + R.tPump, t3 = t2 + R.tGrow, t3b = t3 + g2, t4 = t3b + R.tCool;
  const Ts = R.Tset + 273.15, Ts2 = (R.Tset2 || R.Tset) + 273.15, Te = R.Tend + 273.15, Pc = R.Pcool || R.Phigh;
  const lr = (a, b, f) => Math.exp(Math.log(a) + (Math.log(b) - Math.log(a)) * Math.min(1, Math.max(0, f)));
  const pump = f => { f = Math.min(1, Math.max(0, f)); return R.pumpShape === 'linear' ? R.Phigh + (R.Pgrow - R.Phigh) * f : lr(R.Phigh, R.Pgrow, f); };
  if (t < R.tHeat) return { stage: 'Heat-up', Tsp: 300 + (Ts - 300) * t / R.tHeat, P: R.Phigh, on: true, grow: false };
  if (t < t1) return { stage: 'Conditioning', Tsp: Ts, P: R.Phigh, on: true, grow: false };
  if (t < t2) return { stage: 'Pump-down', Tsp: Ts, P: pump((t - t1) / R.tPump), on: true, grow: false };
  if (t < t3) return { stage: 'Growth', Tsp: Ts, P: R.Pgrow, on: true, grow: true };
  if (t < t3b) return { stage: 'Growth 2', Tsp: Ts2, P: R.Pgrow, on: true, grow: true };
  if (t < t4) { const f = (t - t3b) / R.tCool, k = Math.min(R.coolSteps - 1, Math.floor(f * R.coolSteps)); return { stage: 'Cool-down', Tsp: Ts2 - (k + 1) * (Ts2 - Te) / R.coolSteps, P: lr(R.Pgrow, Pc, (t - t3b) / R.tRepress), on: true, grow: false }; }
  return { stage: 'Off', Tsp: 300, P: Pc, on: false, grow: false };
}
function recipeDuration(R0) { if (R0 && R0.points && R0.points.length) return R0.points[R0.points.length - 1][0]; const R = Object.assign({}, RECIPE_DEFAULTS, R0 || {}); return R.tHeat + (R.tHold || 0) + R.tPump + R.tGrow + (R.tGrow2 || 0) + R.tCool; }
function recipeGrowthStart(R0) { if (R0 && R0.points && R0.points.length) return 0; const R = Object.assign({}, RECIPE_DEFAULTS, R0 || {}); return R.tHeat + (R.tHold || 0) + R.tPump; }
// output / coupling times, refined through pump-down and the first growth hour (same as thermal.output_times)
function outputTimes(R0, total, every) {
  const win = [];
  if (!(R0 && R0.points && R0.points.length)) { const R = Object.assign({}, RECIPE_DEFAULTS, R0 || {}), t1 = R.tHeat + (R.tHold || 0), t2 = t1 + R.tPump; win.push([t1, t2 + 1, Math.min(every, Math.max(R.tPump / 12, 1 / 60))]); }
  const out = []; let t = 0;
  while (t < total - 1e-9) { let step = every; for (const [a, b, st] of win) { if (a - 1e-9 <= t && t < b - 1e-9) step = Math.min(step, st); else if (t < a - 1e-9 && a - 1e-9 < t + step) step = a - t; } t = Math.min(total, t + step); out.push(t); }
  return out;
}
function diskF(a, d) { if (d <= 0) return 1; const R = a / d; if (R > 1e3) return 1; const S = 2 + 1 / (R * R); return 0.5 * (S - Math.sqrt(S * S - 4)); }

// ------------------------------------------------------------------ induction
function extend(faces, lo, hi, h0, ratio = 1.35) {
  const f = faces.slice(); let h = h0; while (f[f.length - 1] < hi) { h *= ratio; f.push(f[f.length - 1] + h); }
  h = h0; const head = []; let x = f[0]; while (x > lo) { h *= ratio; x -= h; head.push(x); }
  return head.reverse().concat(f);
}
function coilTurns(cs) {
  const g = cs.grid, out = [];
  for (const [rid, mat] of [...cs.regionMaterial.entries()].sort((a, b) => a[0] - b[0])) if (mat === 'coil') {
    const t = []; for (let j = 0; j < g.NZ; j++) for (let i = 0; i < g.NR; i++) if (g.region[j * g.NR + i] === rid) t.push([g.rf[i], g.zf[j], g.rf[i + 1], g.zf[j + 1]]); out.push(t);
  }
  return out;
}
function solveInduction(cs, T, active, freq, shift = 0) {
  const g = cs.grid, turns = coilTurns(cs); if (!turns.length) throw new Error('no coil turns');
  const rCoil = Math.max(...turns.flat().map(c => c[2])), H = g.zf[g.NZ] - g.zf[0];
  let rf = extend(g.rf, 0, Math.max(3 * rCoil, g.rf[g.NR] + 1.5 * H), g.rf[g.NR] - g.rf[g.NR - 1]).filter(v => v >= 0);
  const zf = extend(g.zf, g.zf[0] - 1.5 * H, g.zf[g.NZ] + 1.5 * H, g.zf[g.NZ] - g.zf[g.NZ - 1]);
  let i0 = 0, j0 = 0; for (let i = 0; i < rf.length; i++) if (Math.abs(rf[i] - g.rf[0]) < Math.abs(rf[i0] - g.rf[0])) i0 = i; for (let j = 0; j < zf.length; j++) if (Math.abs(zf[j] - g.zf[0]) < Math.abs(zf[j0] - g.zf[0])) j0 = j;
  const NR = rf.length - 1, NZ = zf.length - 1, N = NR * NZ, W = NR;
  const rc = new Float64Array(NR), dr = new Float64Array(NR), zc = new Float64Array(NZ), dz = new Float64Array(NZ);
  for (let i = 0; i < NR; i++) { rc[i] = (rf[i] + rf[i + 1]) / 2e3; dr[i] = (rf[i + 1] - rf[i]) * 1e-3; }
  for (let j = 0; j < NZ; j++) { zc[j] = (zf[j] + zf[j + 1]) / 2e3; dz[j] = (zf[j + 1] - zf[j]) * 1e-3; }
  const sigma = new Float64Array(N);
  for (let j = 0; j < g.NZ; j++) for (let i = 0; i < g.NR; i++) { const k = j * g.NR + i; if (active[k]) sigma[(j + j0) * NR + i + i0] = MATERIALS[cs.material[k]].sigma(T[k]); }
  const J = new Float64Array(N);
  for (const t of turns) { let A = 0; for (const c of t) A += (c[2] - c[0]) * (c[3] - c[1]) * 1e-6; for (const c of t) deposit(J, rf, zf, c[0], c[1] + shift, c[2], c[3] + shift, 1 / A); }
  const w = 2 * Math.PI * freq;
  const Dr = new Float64Array(N), Di = new Float64Array(N), E = new Float64Array(N), Nn = new Float64Array(N), b = new Float64Array(N);
  for (let j = 0; j < NZ; j++) for (let i = 0; i < NR; i++) {
    const k = j * NR + i;
    if (i < NR - 1) { const G = 2 * dz[j] / (rc[i + 1] ** 2 - rc[i] ** 2); E[k] = -G; Dr[k] += G; Dr[k + 1] += G; }
    if (j < NZ - 1) { const G = (dr[i] / rc[i]) / (zc[j + 1] - zc[j]); Nn[k] = -G; Dr[k] += G; Dr[k + NR] += G; }
    if (i === 0) Dr[k] += 2 * dz[j] / (rc[0] ** 2);
    if (i === NR - 1) Dr[k] += 2 * dz[j] / ((rf[NR] * 1e-3) ** 2 - rc[NR - 1] ** 2);
    if (j === 0) Dr[k] += (dr[i] / rc[i]) / (dz[0] / 2);
    if (j === NZ - 1) Dr[k] += (dr[i] / rc[i]) / (dz[NZ - 1] / 2);
    Di[k] = w * MU0 * sigma[k] * dr[i] * dz[j] / rc[i];
    b[k] = MU0 * J[k] * dr[i] * dz[j];
  }
  // banded complex LDLᵀ (complex symmetric, positive-definite real part: no pivoting)
  const S = W + 1, Lr = new Float64Array(N * S), Li = new Float64Array(N * S), dR = new Float64Array(N), dI = new Float64Array(N);
  const Ar = (k, m) => (m === k - 1 && (k % NR) > 0) ? E[m] : (m === k - NR ? Nn[m] : 0);
  for (let k = 0; k < N; k++) {
    const lo = Math.max(0, k - W), rowk = k * S;
    for (let m = lo; m < k; m++) {
      let sr = Ar(k, m), si = 0; const rowm = m * S, qlo = Math.max(lo, m - W);
      for (let q = qlo; q < m; q++) {
        const ar = Lr[rowk + k - q], ai = Li[rowk + k - q]; if (ar === 0 && ai === 0) continue;
        const br = Lr[rowm + m - q], bi = Li[rowm + m - q]; if (br === 0 && bi === 0) continue;
        const pr = ar * dR[q] - ai * dI[q], pi = ar * dI[q] + ai * dR[q];
        sr -= pr * br - pi * bi; si -= pr * bi + pi * br;
      }
      const den = dR[m] * dR[m] + dI[m] * dI[m];
      Lr[rowk + k - m] = (sr * dR[m] + si * dI[m]) / den; Li[rowk + k - m] = (si * dR[m] - sr * dI[m]) / den;
    }
    let sr = Dr[k], si = Di[k];
    for (let q = lo; q < k; q++) { const ar = Lr[rowk + k - q], ai = Li[rowk + k - q]; if (ar === 0 && ai === 0) continue; const l2r = ar * ar - ai * ai, l2i = 2 * ar * ai; sr -= l2r * dR[q] - l2i * dI[q]; si -= l2r * dI[q] + l2i * dR[q]; }
    dR[k] = sr; dI[k] = si;
  }
  // solve L y = b, D z = y, Lᵀ x = z
  const xr = Float64Array.from(b), xi = new Float64Array(N);
  for (let k = 0; k < N; k++) { const rowk = k * S; let sr = xr[k], si = xi[k]; for (let q = Math.max(0, k - W); q < k; q++) { const ar = Lr[rowk + k - q], ai = Li[rowk + k - q]; sr -= ar * xr[q] - ai * xi[q]; si -= ar * xi[q] + ai * xr[q]; } xr[k] = sr; xi[k] = si; }
  for (let k = 0; k < N; k++) { const den = dR[k] * dR[k] + dI[k] * dI[k], a = xr[k], c = xi[k]; xr[k] = (a * dR[k] + c * dI[k]) / den; xi[k] = (c * dR[k] - a * dI[k]) / den; }
  for (let k = N - 1; k >= 0; k--) { let sr = xr[k], si = xi[k]; for (let q = k + 1; q <= Math.min(N - 1, k + W); q++) { const ar = Lr[q * S + q - k], ai = Li[q * S + q - k]; sr -= ar * xr[q] - ai * xi[q]; si -= ar * xi[q] + ai * xr[q]; } xr[k] = sr; xi[k] = si; }
  const weights = new Float64Array(g.NR * g.NZ); let tot = 0;
  for (let j = 0; j < g.NZ; j++) for (let i = 0; i < g.NR; i++) {
    const k = j * g.NR + i; if (!active[k]) continue; const ke = (j + j0) * NR + i + i0, ie = i + i0, je = j + j0;
    const Am2 = (xr[ke] ** 2 + xi[ke] ** 2) / (rc[ie] ** 2), q = 0.5 * sigma[ke] * w * w * Am2, vol = Math.PI * ((rf[ie + 1] * 1e-3) ** 2 - (rf[ie] * 1e-3) ** 2) * dz[je];
    weights[k] = q * vol; tot += weights[k];
  }
  if (tot > 0) for (let k = 0; k < weights.length; k++) weights[k] /= tot;
  return { weights, powerPerAmp2: tot, rf, zf };
}
function deposit(J, rf, zf, r0, z0, r1, z1, val) {
  const NR = rf.length - 1;
  const iLo = Math.max(0, GE.searchsorted(rf, r0, true) - 1), iHi = Math.min(rf.length - 1, GE.searchsorted(rf, r1)), jLo = Math.max(0, GE.searchsorted(zf, z0, true) - 1), jHi = Math.min(zf.length - 1, GE.searchsorted(zf, z1));
  for (let j = jLo; j < jHi; j++) { const oz = Math.max(0, Math.min(z1, zf[j + 1]) - Math.max(z0, zf[j])); if (oz <= 0) continue;
    for (let i = iLo; i < iHi; i++) { const or = Math.max(0, Math.min(r1, rf[i + 1]) - Math.max(r0, rf[i])); if (or <= 0) continue; J[j * NR + i] += val * or * oz / ((rf[i + 1] - rf[i]) * (zf[j + 1] - zf[j])); } }
}

// ------------------------------------------------------------------ thermal case
function createCase(spec, cs) {
  const g = cs.grid, NR = g.NR, NZ = g.NZ, N = NR * NZ;
  const c = { spec, cs, NR, NZ, N, rf: g.rf.map(v => v * 1e-3), zf: g.zf.map(v => v * 1e-3) };
  c.dr = new Float64Array(NR); c.dz = new Float64Array(NZ); c.rc = new Float64Array(NR); c.zc = new Float64Array(NZ); c.vol = new Float64Array(N);
  for (let i = 0; i < NR; i++) { c.dr[i] = c.rf[i + 1] - c.rf[i]; c.rc[i] = (c.rf[i + 1] + c.rf[i]) / 2; }
  for (let j = 0; j < NZ; j++) { c.dz[j] = c.zf[j + 1] - c.zf[j]; c.zc[j] = (c.zf[j + 1] + c.zf[j]) / 2; }
  for (let j = 0; j < NZ; j++) for (let i = 0; i < NR; i++) c.vol[j * NR + i] = Math.PI * (c.rf[i + 1] ** 2 - c.rf[i] ** 2) * c.dz[j];
  c.refresh = () => refreshGeometry(c);
  c.refresh(); c.pyro = pyrometers(c);
  return c;
}
function refreshGeometry(c) {
  const { N, NR, NZ, cs } = c;
  c.kind = cs.material.map(m => MATERIALS[m].kind);
  c.active = Uint8Array.from(c.kind, k => (k === 'ambient' || k === 'coil' || k === 'cold') ? 0 : 1);
  c.outside = Uint8Array.from(c.kind, k => (k === 'ambient' || k === 'coil') ? 1 : 0);
  c.cold = Uint8Array.from(c.kind, k => k === 'cold' ? 1 : 0);
  c.gas = Uint8Array.from(c.kind, k => k === 'gas' ? 1 : 0);
  c.Lr = new Float64Array(N); c.Lz = new Float64Array(N);
  for (let j = 0; j < NZ; j++) { let i = 0; while (i < NR) { if (!c.gas[j * NR + i]) { i++; continue; } const s = i; while (i < NR && c.gas[j * NR + i]) i++; const w = c.rf[i] - c.rf[s]; for (let q = s; q < i; q++) c.Lr[j * NR + q] = s === 0 ? 2 * w : w; } }
  for (let i = 0; i < NR; i++) { let j = 0; while (j < NZ) { if (!c.gas[j * NR + i]) { j++; continue; } const s = j; while (j < NZ && c.gas[j * NR + i]) j++; const h = c.zf[j] - c.zf[s]; for (let q = s; q < j; q++) c.Lz[q * NR + i] = h; } }
  c.exterior = exteriorFaces(c);
  c.s2sCav = new Uint8Array(N); c.enclosure = null;
  const opt = Object.assign({}, PH.THERMAL_DEFAULTS, c.spec.thermal || {});
  if ((opt.cavity_radiation || 's2s') === 's2s') {
    const cav = new Uint8Array(N); let any = false; for (let k = 0; k < N; k++) if (cs.role[k] === 'growth_cavity' && c.gas[k]) { cav[k] = 1; any = true; }
    if (any) { c.enclosure = RA.buildEnclosure(cav, NR, NZ, c.rf, c.zf, cs.material, c.active, opt.s2s_rays || 192); if (c.enclosure) c.s2sCav = cav; }
  }
}
function march(c, j, i, d) {
  const { NZ, NR, outside: out, rf, zf } = c; let Fmin = 1;
  if (d === 'n' || d === 's') {
    const zFace = d === 'n' ? zf[j] : zf[j + 1], step = d === 'n' ? 1 : -1;
    for (let jj = j; jj >= 0 && jj < NZ; jj += step) {
      if (!out[jj * NR + i]) return null;
      let ia = i, ib = i; while (ia > 0 && out[jj * NR + ia - 1]) ia--; while (ib < NR - 1 && out[jj * NR + ib + 1]) ib++;
      if (ib === NR - 1) return Fmin;
      const a = ia === 0 ? rf[ib + 1] : 0.5 * (rf[ib + 1] - rf[ia]), dist = Math.abs((d === 'n' ? zf[jj + 1] : zf[jj]) - zFace);
      Fmin = Math.min(Fmin, diskF(a, dist));
    }
    return Fmin;
  }
  let rFace = d === 'e' ? rf[i] : rf[i + 1], ii = i, sgn = d === 'e' ? 1 : -1, dist0 = 0;
  for (;;) {
    if (ii < 0) { sgn = 1; ii = 0; dist0 = rFace; rFace = 0; }
    if (ii >= NR) return Fmin;
    if (!out[j * NR + ii]) return null;
    let ja = j, jb = j; while (ja > 0 && out[(ja - 1) * NR + ii]) ja--; while (jb < NZ - 1 && out[(jb + 1) * NR + ii]) jb++;
    if (ja === 0 || jb === NZ - 1) return Fmin;
    const a = 0.5 * (zf[jb + 1] - zf[ja]), dist = dist0 + Math.abs((sgn > 0 ? rf[ii + 1] : rf[ii]) - rFace);
    Fmin = Math.min(Fmin, diskF(a, dist)); ii += sgn;
  }
}
function exteriorFaces(c) {
  const { NZ, NR, spec } = c, faces = [], scale = (spec.boundary && spec.boundary.view_factor_scale) ?? 1;
  const dirs = [['e', 0, 1], ['w', 0, -1], ['n', 1, 0], ['s', -1, 0]], perp = { e: 'ns', w: 'ns', n: 'e', s: 'e' };
  for (let j = 0; j < NZ; j++) for (let i = 0; i < NR; i++) {
    const k = j * NR + i; if (!c.active[k]) continue; const eps = MATERIALS[c.cs.material[k]].eps;
    for (const [d, dj, di] of dirs) {
      const jj = j + dj, ii = i + di; if (jj < 0 || jj >= NZ || ii < 0 || ii >= NR) continue; const kk = jj * NR + ii; if (c.active[kk]) continue;
      const area = d === 'e' || d === 'w' ? 2 * Math.PI * (d === 'e' ? c.rf[i + 1] : c.rf[i]) * c.dz[j] : Math.PI * (c.rf[i + 1] ** 2 - c.rf[i] ** 2);
      const half = d === 'e' || d === 'w' ? c.dr[i] / 2 : c.dz[j] / 2;
      if (c.cold[kk]) { faces.push({ k, area, half, d, F: 1, eps, cold: true }); continue; }
      let F = march(c, jj, ii, d);
      if (F === null) { const alts = [...perp[d]].map(p => march(c, jj, ii, p)).filter(a => a !== null); F = alts.length ? 0.5 * Math.max(...alts) : 0.05; }
      faces.push({ k, area, half, d, F: Math.min(1, F * scale), eps, cold: false });
    }
  }
  return faces;
}
function pyrometers(c) {
  const out = {};
  for (const [name, p] of Object.entries(c.spec.pyrometers || {})) {
    const pt = p.point || p, look = p.look || 'down'; let [j, i] = GE.cellOf(c.cs.grid, pt[0], pt[1]);
    const dj = look === 'down' ? -1 : look === 'up' ? 1 : 0, di = look === 'in' ? -1 : look === 'out' ? 1 : 0;
    for (let s = 0; s < c.NZ + c.NR; s++) { if (j >= 0 && j < c.NZ && i >= 0 && i < c.NR && c.active[j * c.NR + i] && !c.gas[j * c.NR + i]) break; j += dj; i += di; }
    out[name] = { cell: [j, i], k: j * c.NR + i, ew: p.emissivity_window ?? 0.72, lam: p.wavelength_um ?? 0.9, control: p.control ?? (name === 'top') };
  }
  return out;
}

// ------------------------------------------------------------------ furnace
function createFurnace(spec, cs) {
  const c = createCase(spec, cs), N = c.N, NR = c.NR, W = NR;
  if (BD.addPorousPlate(spec, c, cs)) c.refresh();   // Chen 2026 porous graphite plate over the source
  const coil = spec.coil || {}, b = spec.boundary || {}, ag = spec.ageing || {}, ctl = spec.control || {};
  const F = { spec, cs, case: c, opt: Object.assign({}, PH.THERMAL_DEFAULTS, spec.thermal || {}), freq: coil.frequency_hz ?? 1e4, Pmax: coil.max_power_W ?? 49500, eff: coil.efficiency ?? 0.58, shift: coil.shift_mm ?? 0,
    Tamb: b.T_ambient_K ?? 300, Tcold: b.T_cold_K ?? 300, hContact: b.contact_htc ?? 500, hConvAtm: b.convection_htc_atm ?? 2, degRate: ag.rate_per_h ?? 0.07, degMax: ag.max ?? 1 };
  F.recipe = spec.recipe && spec.recipe.points ? spec.recipe : Object.assign({}, RECIPE_DEFAULTS, spec.recipe || {});
  F.kp = ctl.kp_W_per_K ?? 220 * F.Pmax * F.eff / 28710; F.ti = ctl.ti_s ?? 2400;
  const T = new Float64Array(N); F.T = T;
  const kr = new Float64Array(N), kz = new Float64Array(N), C = new Float64Array(N), Dg = new Float64Array(N), GEa = new Float64Array(N), GNa = new Float64Array(N), rhs = new Float64Array(N);
  const band = new Float64Array(N * (W + 1)), rr = new Float64Array(N), zz = new Float64Array(N), pp = new Float64Array(N), Ap = new Float64Array(N);
  let factAge = 1e9, factDt = -1, linkG = null; F.stats = { factorizations: 0, iters: 0 };
  F.reset = function (T0 = 300) { T.fill(T0); for (let k = 0; k < N; k++) if (c.cold[k]) T[k] = F.Tcold; F.t = 0; F.P = 0; F.I = 0; F.deg = 0; F.pressure = recipeAt(F.recipe, 0).P; F.hist = []; F.indT = null; F.Ts = null; F.updateInduction(true); };
  F.updateInduction = function (force) {
    let s = 0, n = 0; for (let k = 0; k < N; k++) if (c.active[k] && (cs.material[k] === 'graphite' || cs.material[k] === 'porous_graphite' || cs.material[k] === 'tac')) { s += T[k]; n++; }
    const Tm = n ? s / n : 300;
    if (force || F.indT === null || Math.abs(Tm - F.indT) > 150) { F.ind = solveInduction(cs, T, c.active, F.freq, F.shift); F.indT = Tm; }
  };
  F.geometryChanged = function () { c.refresh(); F.Ts = null; factAge = 1e9; F.updateInduction(true); };
  function props() {
    const o = F.opt; o.pressure_pa = F.pressure; o.felt_ageing = F.deg; const fe = 1 / (2 / o.cavity_emissivity - 1);
    for (let k = 0; k < N; k++) {
      if (!c.active[k]) { kr[k] = kz[k] = 1; C[k] = 1; continue; }
      const m = cs.material[k], t = T[k], kk = PH.conductivity(m, t, o);
      kr[k] = kk; kz[k] = kk;
      if (m === 'graphite_felt' || m === 'rigid_felt') { kr[k] *= o.felt_anisotropy_r; kz[k] *= o.felt_anisotropy_z; }
      if (c.gas[k] && !c.s2sCav[k]) { const rad = 4 * SIG * t * t * t * fe; kr[k] += rad * c.Lr[k]; kz[k] += rad * c.Lz[k]; }
      C[k] = MATERIALS[m].rho * PH.heatCapacity(m, t) * c.vol[k];
    }
    const bed = F.bed;   // reacting source / plate: conductivity and density from the current composition
    if (bed && bed.mask.length === N) {
      const fr3 = bed.fractions();
      for (let k = 0; k < N; k++) { if (!bed.mask[k] || !c.active[k]) continue; const t = T[k], kb = bed.conductivity(k, t, PH.kSiC(t), PH.kAr(t), PH.kGraph(t), fr3);
        kr[k] = kb; kz[k] = kb; if (cs.material[k] === 'graphite_felt' || cs.material[k] === 'rigid_felt') { kr[k] *= F.opt.felt_anisotropy_r; kz[k] *= F.opt.felt_anisotropy_z; }
        C[k] = (fr3[0][k] * 3210 + fr3[1][k] * bed.rhoRes[k]) * PH.heatCapacity(cs.material[k], t) * c.vol[k]; }
    }
  }
  function assemble(dt) {
    props(); Dg.fill(0); GEa.fill(0); GNa.fill(0); rhs.fill(0);
    const { NZ, dr, dz, rf } = c;
    for (let j = 0; j < NZ; j++) for (let i = 0; i < NR; i++) {
      const k = j * NR + i; if (!c.active[k]) continue;
      if (i < NR - 1 && c.active[k + 1]) { const A = 2 * Math.PI * rf[i + 1] * dz[j], G = A / (dr[i] / (2 * kr[k]) + dr[i + 1] / (2 * kr[k + 1])); GEa[k] = G; Dg[k] += G; Dg[k + 1] += G; }
      if (j < NZ - 1 && c.active[k + NR]) { const A = Math.PI * (rf[i + 1] ** 2 - rf[i] ** 2), G = A / (dz[j] / (2 * kz[k]) + dz[j + 1] / (2 * kz[k + NR])); GNa[k] = G; Dg[k] += G; Dg[k + NR] += G; }
    }
    if (!F.Ts || F.Ts.length !== c.exterior.length) F.Ts = Float64Array.from(c.exterior, f => T[f.k]);
    const hconv = F.hConvAtm * Math.min(1, F.pressure / 2e4), Ta = F.Tamb;
    c.exterior.forEach((f, q) => {
      const kk = f.d === 'e' || f.d === 'w' ? kr[f.k] : kz[f.k], R1 = f.half / kk;
      if (f.cold) { const Gb = f.area / (R1 + 1 / F.hContact); Dg[f.k] += Gb; rhs[f.k] += Gb * F.Tcold; return; }
      const Ts0 = F.Ts[q], q0 = f.eps * f.F * SIG * (Ts0 ** 4 - Ta ** 4) + hconv * (Ts0 - Ta), hp = 4 * f.eps * f.F * SIG * Ts0 ** 3 + hconv + 1e-12;
      Dg[f.k] += f.area * hp / (1 + hp * R1); rhs[f.k] += f.area * (hp * Ts0 - q0) / (1 + hp * R1);
    });
    linkG = null;
    if (c.enclosure) {
      const L = c.enclosure.links; linkG = new Float64Array(L.c.length);
      for (let q = 0; q < L.c.length; q++) { const a = L.a[q], b = L.b[q], ta = T[a], tb = T[b], G = L.c[q] * SIG * (ta * ta + tb * tb) * (ta + tb); linkG[q] = G;
        const aa = c.active[a], bb = c.active[b];
        if (aa && bb) { Dg[a] += G; Dg[b] += G; } else if (aa) { Dg[a] += G; rhs[a] += G * T[b]; linkG[q] = 0; } else if (bb) { Dg[b] += G; rhs[b] += G * T[a]; linkG[q] = 0; } else linkG[q] = 0; }
    }
    for (let k = 0; k < N; k++) {
      if (!c.active[k]) { Dg[k] = 1; rhs[k] = T[k]; continue; }
      const cv = dt ? C[k] / dt : 0; Dg[k] += cv; rhs[k] += cv * T[k] + F.P * F.ind.weights[k];
    }
  }
  function factor() {
    for (let k = 0; k < N; k++) {
      const row = k * (W + 1);
      for (let m = Math.max(0, k - W); m <= k; m++) {
        let v = m === k ? Dg[k] : (m === k - 1 && (k % NR) > 0 ? -GEa[m] : (m === k - NR ? -GNa[m] : 0));
        const lo = Math.max(0, k - W, m - W), rowm = m * (W + 1);
        for (let q = lo; q < m; q++) { const a = band[row + (k - q)]; if (a !== 0) v -= a * band[rowm + (m - q)]; }
        if (m === k) band[row] = Math.sqrt(Math.max(v, 1e-300)); else band[row + (k - m)] = v / band[rowm];
      }
    }
    F.stats.factorizations++; factAge = 0;
  }
  function precond(src, dst) {
    for (let k = 0; k < N; k++) { const row = k * (W + 1); let v = src[k]; for (let q = Math.max(0, k - W); q < k; q++) v -= band[row + (k - q)] * dst[q]; dst[k] = v / band[row]; }
    for (let k = N - 1; k >= 0; k--) { let v = dst[k]; for (let i = k + 1; i <= Math.min(N - 1, k + W); i++) v -= band[i * (W + 1) + (i - k)] * dst[i]; dst[k] = v / band[k * (W + 1)]; }
  }
  function matvec(x, y) { for (let k = 0; k < N; k++) { const i = k % NR; let v = Dg[k] * x[k]; if (i > 0) v -= GEa[k - 1] * x[k - 1]; if (i < NR - 1) v -= GEa[k] * x[k + 1]; if (k >= NR) v -= GNa[k - NR] * x[k - NR]; if (k < N - NR) v -= GNa[k] * x[k + NR]; y[k] = v; }
    if (linkG) { const L = c.enclosure.links; for (let q = 0; q < linkG.length; q++) { const G = linkG[q]; if (!G) continue; y[L.a[q]] -= G * x[L.b[q]]; y[L.b[q]] -= G * x[L.a[q]]; } } }
  F.step = function (dt) {
    assemble(dt);
    const ratio = factDt > 0 && dt ? Math.max(dt / factDt, factDt / dt) : 1e9;
    if (factAge > 40 || ratio > 4 || F.stats.iters > 10 || !dt) { factor(); factDt = dt || 1e12; } else factAge++;
    matvec(T, Ap); let bn = 0; for (let k = 0; k < N; k++) { rr[k] = rhs[k] - Ap[k]; bn += rhs[k] * rhs[k]; } bn = Math.sqrt(bn);
    precond(rr, zz); pp.set(zz); let rz = 0; for (let k = 0; k < N; k++) rz += rr[k] * zz[k]; let it = 0;
    for (; it < 60; it++) {
      matvec(pp, Ap); let pAp = 0; for (let k = 0; k < N; k++) pAp += pp[k] * Ap[k];
      const al = rz / pAp; let rn = 0; for (let k = 0; k < N; k++) { T[k] += al * pp[k]; rr[k] -= al * Ap[k]; rn += rr[k] * rr[k]; }
      if (Math.sqrt(rn) < 1e-10 * bn) break;
      precond(rr, zz); let rz2 = 0; for (let k = 0; k < N; k++) rz2 += rr[k] * zz[k]; const be = rz2 / rz; rz = rz2; for (let k = 0; k < N; k++) pp[k] = zz[k] + be * pp[k];
    }
    F.stats.iters = it + 1;
    const hconv = F.hConvAtm * Math.min(1, F.pressure / 2e4), Ta = F.Tamb;
    c.exterior.forEach((f, q) => { if (f.cold) return; const kk = f.d === 'e' || f.d === 'w' ? kr[f.k] : kz[f.k], R1 = f.half / kk, Ts0 = F.Ts[q];
      const q0 = f.eps * f.F * SIG * (Ts0 ** 4 - Ta ** 4) + hconv * (Ts0 - Ta), hp = 4 * f.eps * f.F * SIG * Ts0 ** 3 + hconv + 1e-12;
      const flux = (hp * T[f.k] + q0 - hp * Ts0) / (1 + hp * R1); F.Ts[q] = Math.max(Ta, T[f.k] - flux * R1); });
  };
  F.pyrometer = function (name) { const p = c.pyro[name], t = T[p.k]; return 1 / (1 / t - (p.lam * 1e-6 / 0.014388) * Math.log(Math.min(1, Math.max(0.05, p.ew)))); };
  F.controlPyro = () => { for (const [k, p] of Object.entries(c.pyro)) if (p.control) return k; return Object.keys(c.pyro)[0] || null; };
  F.control = function (dt, rc) {
    if (!rc.on) { F.P = 0; F.I = 0; return; }
    const nm = F.controlPyro(); let meas; if (nm) meas = F.pyrometer(nm); else { meas = 0; for (let k = 0; k < N; k++) if (c.active[k]) meas = Math.max(meas, T[k]); }
    const e = rc.Tsp - meas, u = F.kp * e + F.I;
    if (u > 0 && u < F.Pmax * F.eff) F.I += F.kp * e * dt / F.ti;
    if (e < 0 && F.I > 0 && u <= 0) F.I *= 0.98;
    F.P = Math.max(0, Math.min(F.Pmax * F.eff, u));
  };
  F.degrade = function (dt) {
    if (!F.degRate) return; let s = 0, n = 0, sh = 0, nh = 0;
    for (let k = 0; k < N; k++) { const m = cs.material[k]; if (!c.active[k] || !(m === 'graphite' || m === 'porous_graphite')) continue; sh += T[k]; nh++;
      const i = k % NR, nbF = (kk) => cs.material[kk] === 'graphite_felt' || cs.material[kk] === 'rigid_felt'; if ((i > 0 && nbF(k - 1)) || (i < NR - 1 && nbF(k + 1))) { s += T[k]; n++; } }
    const Tw = n ? s / n : sh / Math.max(1, nh), p = Math.max(50, F.pressure);
    const r = F.degRate / 3600 * Math.exp(-6.5e4 * (1 / Tw - 1 / 2500)) * Math.min(1, 267 / p) * (1 - F.deg / F.degMax); if (r > 0) F.deg += r * dt;
  };
  F.advance = function (hours, dtMax = 120, onStep) {
    let left = hours * 3600;
    while (left > 1e-6) { const dt = Math.min(left, dtMax), rc = recipeAt(F.recipe, F.t); F.pressure = rc.P; F.control(dt, rc); F.step(dt); F.degrade(dt); F.t += dt / 3600; left -= dt; F.updateInduction(false); if (onStep) onStep(F, rc); }
  };
  F.solveSteadyPower = function (P, maxSteps = 400, tol = 0.02) {
    F.P = P; let dt = 300;
    for (let s = 0; s < maxSteps; s++) {
      const T0 = Float64Array.from(T); F.step(dt); F.updateInduction(false); let d = 0; for (let k = 0; k < N; k++) if (c.active[k]) d = Math.max(d, Math.abs(T[k] - T0[k]));
      if (dt >= 2e4 && d < tol) break; dt = d < 30 ? Math.min(5e4, dt * 1.25) : Math.max(300, dt * 0.7);
    }
  };
  F.steady = function (TsetC, Pa, tolK = 0.3) {
    F.pressure = Pa; const target = TsetC + 273.15, nm = F.controlPyro(), read = () => nm ? F.pyrometer(nm) : Math.max(...T), Pm = F.Pmax * F.eff;
    let mean = 0, n = 0; for (let k = 0; k < N; k++) if (c.active[k]) { mean += T[k]; n++; } if (mean / n < 0.5 * target) for (let k = 0; k < N; k++) if (c.active[k]) T[k] = 0.8 * target;
    let P0 = 0.25 * Pm, P1 = 0.45 * Pm; F.solveSteadyPower(P0); let f0 = read() - target; F.solveSteadyPower(P1); let f1 = read() - target;
    for (let it = 0; it < 30; it++) { if (Math.abs(f1) < tolK || Math.abs(f1 - f0) < 1e-9) break; const P2 = Math.min(1.5 * Pm, Math.max(0.02 * Pm, P1 - f1 * (P1 - P0) / (f1 - f0))); P0 = P1; f0 = f1; P1 = P2; F.solveSteadyPower(P1); f1 = read() - target; }
    F.I = F.P - F.kp * (target - read()); return F;
  };
  F.record = function (rc, extra) { const row = { t_h: F.t, stage: rc.stage, Tsp_K: rc.Tsp, P_Pa: F.pressure, power_W: F.P, generator_W: F.eff ? F.P / F.eff : F.P, ageing: F.deg }; for (const nm of Object.keys(c.pyro)) row[`pyro_${nm}_K`] = F.pyrometer(nm); Object.assign(row, extra || {}); F.hist.push(row); return row; };
  F.reset();
  return F;
}
const API = { RECIPE_DEFAULTS, recipeAt, recipeDuration, recipeGrowthStart, outputTimes, diskF, solveInduction, createCase, createFurnace };
if (typeof module !== 'undefined' && module.exports) module.exports = API; else root.SiCFurnace = API;
})(typeof self !== 'undefined' ? self : this);
