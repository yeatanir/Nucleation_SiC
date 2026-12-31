// SiC Growth Studio — materials, SiC+C equilibrium, surface kinetics.
// Ports of sic_pvt/reactor/materials.py, sic_pvt/source_thermodynamics.py and sic_pvt/surface_kinetics.py.
(function (root) {
'use strict';
const SIG = 5.670374419e-8, KB = 1.380649e-23, KB_EV = 8.617333262145e-5, EV = 1.602176634e-19, RG = 8.314462618;

// ------------------------------------------------------------------ materials
const kAr = T => 0.0177 * Math.pow(T / 300, 0.72);
const kGraph = T => 125868 / (T + 165.9);
const cpGraph = T => 1950 * (1 - Math.exp(-T / 620));
const KLEIN = [0.25, 0.30, 0.35, 0.39, 0.45, 0.50, 0.67, 0.82, 0.95];
function kFeltKlein(T) { if (T <= 673) return 0.25 * Math.sqrt(Math.max(300, T) / 673); if (T >= 2273) return -0.74475 + 7.5e-4 * T; const u = Math.min(8, Math.max(0, (T - 673) / 200)), i = Math.min(7, Math.floor(u)); return KLEIN[i] + (KLEIN[i + 1] - KLEIN[i]) * (u - i); }
const kFeltChen = T => 2.16e-9 * T * T - 1.43e-5 * T + 0.367;
const kSiC = T => 451700 * Math.pow(T, -1.29);
const cpSiC = T => 1350 * (1 - Math.exp(-T / 520));
function feltPoreGasK(T, p, poreMm) { const lam = KB * T / (Math.SQRT2 * Math.PI * 1.3e-19 * Math.max(1, p)); return kAr(T) / (1 + 3.2 * lam / (poreMm * 1e-3)); }
const sigGraph = T => 1 / (13e-6 * (1 - 0.25 * Math.min(1, Math.max(0, (T - 300) / 2200))));
const MATERIALS = {
  gas: { label: 'Argon (gas)', kind: 'gas', rho: 0.5, eps: 0, color: '#f3efe6', sigma: () => 0 },
  graphite: { label: 'Graphite', kind: 'solid', rho: 1850, eps: 0.8, color: '#7c838a', sigma: sigGraph },
  porous_graphite: { label: 'Porous graphite', kind: 'porous', rho: 1250, eps: 0.8, color: '#a3a9ae', sigma: T => 0.45 * sigGraph(T) },
  graphite_felt: { label: 'Graphite felt (soft)', kind: 'porous', rho: 160, eps: 0.8, color: '#e9dcb4', sigma: () => 250 },
  rigid_felt: { label: 'Rigid felt', kind: 'porous', rho: 180, eps: 0.8, color: '#d9c79a', sigma: () => 400 },
  sic_powder: { label: 'SiC powder (source)', kind: 'porous', rho: 1500, eps: 0.9, color: '#b9cc9a', sigma: () => 10 },
  sic_crystal: { label: 'SiC crystal (seed)', kind: 'solid', rho: 3210, eps: 0.85, color: '#4fae7e', sigma: () => 2e3 },
  sic_poly: { label: 'Polycrystalline SiC deposit', kind: 'solid', rho: 3210, eps: 0.9, color: '#6f7b52', sigma: () => 2e3 },
  tac: { label: 'TaC', kind: 'solid', rho: 14500, eps: 0.6, color: '#c9a86a', sigma: () => 3e6 },
  quartz: { label: 'Quartz', kind: 'solid', rho: 2200, eps: 0.85, color: '#bfe2ef', sigma: () => 0 },
  coil: { label: 'Induction coil (Cu)', kind: 'coil', rho: 8960, eps: 0, color: '#d98b4a', sigma: () => 0 },
  cold: { label: 'Water-cooled metal', kind: 'cold', rho: 7900, eps: 0.3, color: '#c3c8cd', sigma: () => 0 },
  ambient: { label: 'Outside / chamber', kind: 'ambient', rho: 0, eps: 0, color: '#ffffff', sigma: () => 0 },
};
const THERMAL_DEFAULTS = { felt_k_scale: 0.8, felt_law: 'klein', felt_gas_fraction: 1.8, felt_pore_mm: 0.15, felt_anisotropy_r: 1, felt_anisotropy_z: 1, felt_ageing: 0, powder_porosity: 0.65, powder_grain_mm: 1, porous_plate_k_scale: 1, cavity_emissivity: 0.8, pressure_pa: 101325, cavity_radiation: 's2s', s2s_rays: 192 };
function conductivity(key, T, o) {
  switch (key) {
    case 'graphite': return kGraph(T);
    case 'porous_graphite': return (0.45 * kGraph(T) + 1.5e-10 * T * T * T) * o.porous_plate_k_scale;
    case 'graphite_felt': case 'rigid_felt': {
      const solid = key === 'graphite_felt' && o.felt_law === 'klein' ? kFeltKlein(T) : kFeltChen(T);
      return (solid - o.felt_gas_fraction * feltPoreGasK(T, 667, o.felt_pore_mm)) * o.felt_k_scale * (1 + o.felt_ageing) + o.felt_gas_fraction * feltPoreGasK(T, o.pressure_pa, o.felt_pore_mm);
    }
    case 'sic_powder': { const e = o.powder_porosity, d = o.powder_grain_mm * 1e-3; return (1 - e) * kSiC(T) + e * (kAr(T) + 8 / 3 * 0.9 * SIG * T * T * T * d); }
    case 'sic_crystal': return kSiC(T);
    case 'sic_poly': return 0.7 * kSiC(T);   // grain boundaries: ~70 % of single-crystal conductivity (assumed)
    case 'tac': return 22 + 0.008 * Math.max(0, T - 300);
    case 'quartz': return 1.4 + 1.2e-3 * Math.max(0, T - 300);
    case 'gas': return kAr(T);
    default: return 50;
  }
}
function heatCapacity(key, T) {
  if (key === 'graphite' || key === 'porous_graphite' || key === 'graphite_felt' || key === 'rigid_felt') return cpGraph(T);
  if (key === 'sic_powder' || key === 'sic_crystal' || key === 'sic_poly') return cpSiC(T);
  if (key === 'tac') return 190 + 0.03 * Math.max(0, T - 300);
  if (key === 'quartz') return 1050; if (key === 'gas') return 520; return 500;
}

// ------------------------------------------------------------------ SiC + C equilibrium (Vallejos-Burgos 2026, piecewise van't Hoff)
const TABLE = [[1500, 9.0e-6, 99.6, 0.2, 0.2], [1800, 8.98e-3, 97.4, 1.4, 1.2], [2000, 0.290, 93.1, 3.9, 2.9], [2200, 5.18, 85.6, 8.2, 5.6], [2473, 136.2, 70.67, 16.95, 10.47], [2600, 513, 62.8, 21.5, 12.7], [2800, 3396, 50.8, 28.3, 15.7], [3000, 18290, 40.1, 33.9, 17.9]];
const INV = TABLE.map(r => 1 / r[0]).reverse();
const LOGP = { Si: TABLE.map(r => Math.log(Math.max(r[1] * r[2] / 100, 1e-300))).reverse(), SiC2: TABLE.map(r => Math.log(Math.max(r[1] * r[3] / 100, 1e-300))).reverse(), Si2C: TABLE.map(r => Math.log(Math.max(r[1] * r[4] / 100, 1e-300))).reverse() };
function interp(x, xs, ys) { if (x <= xs[0]) return ys[0]; if (x >= xs[xs.length - 1]) return ys[ys.length - 1]; let k = 0; while (xs[k + 1] < x) k++; return ys[k] + (ys[k + 1] - ys[k]) * (x - xs[k]) / (xs[k + 1] - xs[k]); }
function peq(T) { const x = 1 / T; return { Si: Math.exp(interp(x, INV, LOGP.Si)), Si2C: Math.exp(interp(x, INV, LOGP.Si2C)), SiC2: Math.exp(interp(x, INV, LOGP.SiC2)) }; }
const MOLAR = { Si: 28.0855e-3, Si2C: 68.182e-3, SiC2: 52.107e-3 }, CATOMS = { Si: 0, Si2C: 1, SiC2: 2 };
const LJ = { Si: [2.910, 3036], Si2C: [4.0, 500], SiC2: [4.2, 300] };
function diffAr(sp, T, P, model) {
  if (model === 'kaldis') return 5e-6 * Math.pow(T / 273, 1.8) * (1e5 / P);
  const [s1, e1] = LJ[sp], sig = 0.5 * (s1 + 3.542), ts = T / Math.sqrt(e1 * 93.3);
  const om = 1.06036 / Math.pow(ts, 0.15610) + 0.19300 / Math.exp(0.47635 * ts) + 1.03587 / Math.exp(1.52996 * ts) + 1.76474 / Math.exp(3.89411 * ts);
  return 0.0018583 * Math.pow(T, 1.5) * Math.sqrt(1 / (MOLAR[sp] * 1e3) + 1 / 39.948) / ((P / 101325) * sig * sig * om) * 1e-4;
}

// ------------------------------------------------------------------ surface kinetics (BCF with desorption + CNT per polytype)
const KIN_DEFAULTS = { a: 3.073e-10, nu: 1e13, hop_eV: 0.96, xs_ref: 20e-9, xs_act_eV: 0, T_ref: 2319.15, d_asc: 0, d_desc: 0, theta_eq: 1e-3, edge_eV: 0.60, tsk: true, kink_frac: 0.5, excess: { '4H': 0, '6H': 0.0092, '3C': 0.0147 } };
function kinParams(o) { return Object.assign({}, KIN_DEFAULTS, o || {}, { excess: Object.assign({}, KIN_DEFAULTS.excess, (o && o.excess) || {}) }); }
const omega2d = p => p.a * p.a * Math.sqrt(3) / 2;
function beta(p, T) { if (!p.tsk) return p.edge_eV * EV / p.a; const kT = KB_EV * T, ek = p.kink_frac * p.edge_eV; const ba = p.edge_eV - kT * Math.log(1 / Math.tanh(ek / (2 * kT))); return Math.max(ba, 1e-3 * p.edge_eV) * EV / p.a; }
const xsAt = (p, T) => p.xs_ref * Math.exp(p.xs_act_eV / KB_EV * (1 / T - 1 / p.T_ref));
const hop = (p, T) => p.nu * Math.exp(-p.hop_eV / (KB_EV * T));
function bcfCoef(L, xs, dAsc, dDesc) {
  const lam = Math.min(L / xs, 60), c = Math.cosh(lam), s = Math.sinh(lam), dm = dDesc / xs, dp = dAsc / xs;
  const infM = !isFinite(dm), infP = !isFinite(dp);
  const a11 = infM ? 0 : -1, a12 = infM ? 1 : dm, r1 = infM ? 0 : 1;
  const a21 = infP ? s : -dp * s - c, a22 = infP ? c : -dp * c - s, r2 = infP ? 0 : 1;
  const det = a11 * a22 - a12 * a21;
  return { a: (r1 * a22 - a12 * r2) / det, b: (a11 * r2 - a21 * r1) / det, lam };
}
function nucRate(sig, T, p, poly) {
  const kT = KB * T, om = omega2d(p), b = beta(p, T), dmu = kT * Math.log1p(Math.max(sig, -0.999999)) - om * (p.excess[poly] || 0);
  if (!(dmu > 0)) return 0;
  const theta = p.theta_eq * (1 + Math.max(sig, 0)), n1 = theta / om, g = hop(p, T);
  const dg = Math.PI * b * b * om / dmu, nstar = Math.PI * b * b * om / (dmu * dmu), rstar = b * om / dmu;
  const z = Math.pow(dmu, 1.5) / (2 * Math.PI * b * Math.sqrt(om * kT)), wat = 2 * Math.PI * rstar / p.a * g * theta;
  const cap = n1 * 6 * g * theta, rate = n1 * wat * z * Math.exp(-dg / kT);
  return nstar < 1 ? cap : Math.min(rate, cap);
}
// terrace-averaged rates per polytype and σ_s,max for one (σ_v, T, L)
function localKinetics(sigV, T, L, p, polys = ['4H', '6H', '3C'], n = 21) {
  const xs = xsAt(p, T), { a, b, lam } = bcfCoef(L, xs, p.d_asc, p.d_desc), rates = {};
  const prof = []; for (let k = 0; k < n; k++) { const x = lam * k / (n - 1); prof.push(sigV * (1 + a * Math.cosh(x) + b * Math.sinh(x))); }
  for (const al of polys) { let s = 0; for (let k = 0; k < n; k++) { const r = nucRate(prof[k], T, p, al); s += (k === 0 || k === n - 1 ? 0.5 : 1) * r; } rates[al] = s / (n - 1); }
  const ratio = Math.min(0.999999999, Math.max(-0.999999999, -b / a)), xi = Math.min(lam, Math.max(0, Math.atanh(ratio)));
  const f = z => 1 + a * Math.cosh(z) + b * Math.sinh(z), smax = sigV * Math.max(f(0), f(lam), f(xi));
  return { rates, smax, xs };
}
// onset σ_v for a target rate (studio regime map)
function onsetSigma(T, L, p, target, poly = '4H') { let lo = -3, hi = 1.5; if (localKinetics(10 ** hi, T, L, p, [poly]).rates[poly] < target) return Infinity; for (let it = 0; it < 50; it++) { const m = (lo + hi) / 2; if (localKinetics(10 ** m, T, L, p, [poly]).rates[poly] >= target) hi = m; else lo = m; } return 10 ** hi; }

const API = { SIG, KB, RG, MATERIALS, kSiC, kAr, kGraph, THERMAL_DEFAULTS, conductivity, heatCapacity, peq, MOLAR, CATOMS, diffAr, KIN_DEFAULTS, kinParams, localKinetics, nucRate, onsetSigma, beta, xsAt };
if (typeof module !== 'undefined' && module.exports) module.exports = API; else root.SiCPhys = API;
})(typeof self !== 'undefined' ? self : this);
