// SiC Growth Studio (from Studio 4/5): rejection-free lattice KMC on a true 4H (ABCB) SiC lattice.
// Sites: two sublattices (lower/upper atom of each bilayer). Bonds: NN heteropolar (3 tilted in-bilayer + 1 vertical
// inter-bilayer), NNN same species (6 in-plane + 3 up + 3 down). Hops go to empty, supported NNN sites with
// rate ν·exp(−β[max(0,Ei−Ef) + Δx + B_I]) (Krzyżewski & Załuska-Kotur, PRB 2014 scheme). Vicinal surface via
// helical boundary (Ns single-bilayer steps). Ring buffer in the growth direction.
(function (root) {
'use strict';
const SEQ = [0, 1, 2, 1];                                   // 4H ABCB stacking letters per bilayer
const T1 = [[0, 0], [-1, 0], [0, -1]], T2 = [[-1, -1], [0, -1], [-1, 0]];
const INPLANE = [[1, 0], [-1, 0], [0, 1], [0, -1], [1, -1], [-1, 1]];
const letter = (K, sub) => SEQ[(((K + sub) % 4) + 4) % 4];
const offs = (from, to) => ((to - from + 3) % 3) === 1 ? T1 : T2;

function createKMC(cfg) {
  const Lx = cfg.Lx || 48, Ly = cfg.Ly || 20, Lz = cfg.Lz || 32, Ns = cfg.Ns || 4, K0 = 8;
  const NS = Lx * Ly * Lz * 2;
  const W = { Lx, Ly, Lz, Ns, NS };
  const occ = new Uint8Array(NS), nn = new Uint8Array(NS), nnn = new Uint8Array(NS), up = new Uint8Array(NS);
  const nnT = new Int32Array(NS * 4), nnK = new Int8Array(NS * 4), nnnT = new Int32Array(NS * 12), nnnK = new Int8Array(NS * 12);
  const rate = new Float64Array(NS), tree = new Float64Array(NS + 1), adsPos = new Int32Array(NS).fill(-1);
  const ads = [new Int32Array(NS), new Int32Array(NS)], adsN = [0, 0];
  const stamp = new Uint32Array(NS); let stampId = 1;
  const fill = new Int32Array(Lz);
  W.occ = occ; W.nn = nn;
  const idx = (i, j, kr, sub) => (((kr * Ly + j) * Lx + i) << 1) | sub;
  W.idx = idx;
  // neighbour tables (ring index + absolute layer offset incl. helical wrap)
  function wrap(i, j, dK) { let K = dK; if (i >= Lx) { i -= Lx; K += Ns; } else if (i < 0) { i += Lx; K -= Ns; } j = (j + Ly) % Ly; return [i, j, K]; }
  for (let kr = 0; kr < Lz; kr++) for (let j = 0; j < Ly; j++) for (let i = 0; i < Lx; i++) for (let sub = 0; sub < 2; sub++) {
    const s = idx(i, j, kr, sub), K = kr;                   // stacking uses K ≡ kr (mod 4); Lz % 4 == 0
    const put = (arrT, arrK, n, ii, jj, dK, ssub) => { const [a, b, d] = wrap(ii, jj, dK); arrT[n] = idx(a, b, ((kr + d) % Lz + Lz) % Lz, ssub); arrK[n] = d; };
    const L0 = letter(K, 0), L1 = letter(K, 1);
    if (sub === 0) {
      put(nnT, nnK, s * 4, i, j, -1, 1);                    // vertical bond down to upper atom of bilayer K−1
      offs(L0, L1).forEach((o, n) => put(nnT, nnK, s * 4 + 1 + n, i + o[0], j + o[1], 0, 1));
    } else {
      put(nnT, nnK, s * 4, i, j, +1, 0);                    // vertical bond up to lower atom of bilayer K+1
      offs(L0, L1).forEach((o, n) => put(nnT, nnK, s * 4 + 1 + n, i - o[0], j - o[1], 0, 0));
    }
    INPLANE.forEach((o, n) => put(nnnT, nnnK, s * 12 + n, i + o[0], j + o[1], 0, sub));
    const Lme = letter(K, sub);
    offs(Lme, letter(K + 1, sub)).forEach((o, n) => put(nnnT, nnnK, s * 12 + 6 + n, i + o[0], j + o[1], +1, sub));
    offs(Lme, letter(K - 1, sub)).forEach((o, n) => put(nnnT, nnnK, s * 12 + 9 + n, i + o[0], j + o[1], -1, sub));
  }
  let Kbase = 0;
  const kOf = s => { const kr = Math.floor((s >> 1) / (Lx * Ly)); return Kbase + ((kr - (Kbase % Lz) + Lz) % Lz); };
  const inWin = K => K >= Kbase && K < Kbase + Lz;
  // ---- parameters
  let P = null, RT = null;
  W.setParams = function (p) {
    P = Object.assign({ T: 2460, lnFD: -9, Enn: 0.75, Eup: 0.65, Elo: 0.35, dLo: 0.0, dUp: 0.3, BI: 0.5, EdesLo: 2.2, EdesUp: 4.0, ratio: 1.0, face: 'C' }, p);
    const beta = 1 / (8.617333262e-5 * P.T);
    P.beta = beta; P.F = Math.exp(P.lnFD);                   // bilayers per column per unit time (ν = 1)
    RT = new Float64Array(5 * 13 * 5 * 13 * 2 * 2);
    for (let a = 0; a < 5; a++) for (let b = 0; b < 13; b++) for (let c = 0; c < 5; c++) for (let d = 0; d < 13; d++) for (let sub = 0; sub < 2; sub++) for (let isb = 0; isb < 2; isb++) {
      const En = sub ? P.Eup : P.Elo, Ei = a * P.Enn + b * En, Ef = c * P.Enn + d * En;
      RT[((((a * 13 + b) * 5 + c) * 13 + d) * 2 + sub) * 2 + isb] = Math.exp(-beta * (Math.max(0, Ei - Ef) + (sub ? P.dUp : P.dLo) + (isb ? P.BI : 0)));
    }
    DT = new Float64Array(5 * 13 * 2);
    for (let a = 0; a < 5; a++) for (let b = 0; b < 13; b++) for (let sub = 0; sub < 2; sub++) DT[(a * 13 + b) * 2 + sub] = Math.exp(-beta * (a * P.Enn + b * (sub ? P.Eup : P.Elo) + (sub ? P.EdesUp : P.EdesLo)));
    if (W.ready) for (let s = 0; s < NS; s++) if (occ[s]) setRate(s, atomRate(s));
  };
  // ---- Fenwick tree
  function tadd(i, d) { for (i++; i <= NS; i += i & -i) tree[i] += d; }
  function setRate(s, r) { const d = r - rate[s]; if (d !== 0) { rate[s] = r; tadd(s, d); } }
  function tsum() { let s = 0, i = NS; while (i > 0) { s += tree[i]; i -= i & -i; } return s; }
  const LOG = Math.ceil(Math.log2(NS + 1));
  function tfind(x) { let pos = 0; for (let b = 1 << LOG; b > 0; b >>= 1) { const n = pos + b; if (n <= NS && tree[n] <= x) { pos = n; x -= tree[n]; } } return Math.min(NS - 1, pos); }
  // ---- rates
  function validTarget(s, n) {
    const t = nnnT[s * 12 + n], K = kOf(s) + nnnK[s * 12 + n];
    if (K < Kbase || K >= Kbase + Lz - 2 || occ[t] || nn[t] === 0) return -1;
    return t;
  }
  function hopRate(s, t, n) {
    const sub = s & 1, isb = (nnnK[s * 12 + n] === 0 && ((up[s] > 0) !== (up[t] > 0))) ? 1 : 0;
    return RT[((((nn[s] * 13 + nnn[s]) * 5 + nn[t]) * 13 + (nnn[t] - 1)) * 2 + sub) * 2 + isb];
  }
  let DT = null;
  function desRate(s) { return DT[(nn[s] * 13 + nnn[s]) * 2 + (s & 1)]; }
  function atomRate(s) {
    if (!occ[s] || nn[s] === 4) return 0;
    let r = 0;
    for (let n = 0; n < 12; n++) { const t = validTarget(s, n); if (t >= 0) r += hopRate(s, t, n); }
    return r + desRate(s);
  }
  // ---- adsorption site lists (empty, supported, in window)
  function adsUpdate(s) {
    const want = !occ[s] && nn[s] > 0 && inWin(kOf(s)) && kOf(s) < Kbase + Lz - 2, sub = s & 1, have = adsPos[s] >= 0;
    if (want && !have) { adsPos[s] = adsN[sub]; ads[sub][adsN[sub]++] = s; }
    else if (!want && have) { const p = adsPos[s], last = ads[sub][--adsN[sub]]; ads[sub][p] = last; adsPos[last] = p; adsPos[s] = -1; }
  }
  // ---- occupancy change with incremental bookkeeping
  const touched = [];
  function change(s, v) {
    occ[s] = v; const d = v ? 1 : -1, kr = Math.floor((s >> 1) / (Lx * Ly)); fill[kr] += d;
    stampId++; touched.length = 0;
    const mark = q => { if (stamp[q] !== stampId) { stamp[q] = stampId; touched.push(q); } };
    mark(s); const Ks = kOf(s);
    for (let n = 0; n < 4; n++) { if (!inWin(Ks + nnK[s * 4 + n])) continue; const q = nnT[s * 4 + n]; nn[q] += d; mark(q); }
    for (let n = 0; n < 12; n++) { if (!inWin(Ks + nnnK[s * 12 + n])) continue; const q = nnnT[s * 12 + n]; nnn[q] += d; if (nnnK[s * 12 + n] === -1) up[q] += d; mark(q); }
    const X = touched.slice();
    for (const q of X) { adsUpdate(q); for (let n = 0; n < 12; n++) mark(nnnT[q * 12 + n]); }
    for (const q of touched) setRate(q, atomRate(q));
  }
  W.change = change;
  // ---- initial vicinal staircase
  function H(i) { return Math.floor((Lx - 1 - i) * Ns / Lx); }
  W.reset = function () {
    occ.fill(0); nn.fill(0); nnn.fill(0); up.fill(0); rate.fill(0); tree.fill(0); adsPos.fill(-1); adsN[0] = adsN[1] = 0; fill.fill(0);
    Kbase = 0; W.ready = false;
    for (let j = 0; j < Ly; j++) for (let i = 0; i < Lx; i++) for (let K = 0; K < K0 + H(i); K++) for (let sub = 0; sub < 2; sub++) {
      const s = idx(i, j, K % Lz, sub); occ[s] = 1; fill[K % Lz]++;
    }
    for (let s = 0; s < NS; s++) if (occ[s]) {
      const K = kOf(s);
      for (let n = 0; n < 4; n++) { if (inWin(K + nnK[s * 4 + n])) nn[nnT[s * 4 + n]]++; }
      for (let n = 0; n < 12; n++) { const q = nnnT[s * 12 + n]; if (inWin(K + nnnK[s * 12 + n])) { nnn[q]++; if (nnnK[s * 12 + n] === -1) up[q]++; } }
    }
    // sites in the bottom layer see bulk below the window
    for (let j = 0; j < Ly; j++) for (let i = 0; i < Lx; i++) { nn[idx(i, j, 0, 0)]++; }
    W.ready = true;
    for (let s = 0; s < NS; s++) { adsUpdate(s); if (occ[s]) setRate(s, atomRate(s)); }
    W.time = 0; W.events = 0; W.dep = [0, 0]; W.des = [0, 0]; W.hops = 0;
  };
  // ---- window scroll when the bottom bilayers are complete
  function scroll() {
    const full = Lx * Ly * 2;
    while (fill[Kbase % Lz] === full && fill[(Kbase + 1) % Lz] === full && fill[(Kbase + 2) % Lz] === full && fill[(Kbase + 3) % Lz] === full) {
      const kr = Kbase % Lz; Kbase++;
      // recycle bottom ring layer as an empty top layer, then rebuild counts around it
      for (let j = 0; j < Ly; j++) for (let i = 0; i < Lx; i++) for (let sub = 0; sub < 2; sub++) { const s = idx(i, j, kr, sub); occ[s] = 0; setRate(s, 0); }
      fill[kr] = 0;
      const krs = [kr, (kr - 1 + Lz) % Lz, (kr + 1) % Lz];
      for (const k of krs) for (let j = 0; j < Ly; j++) for (let i = 0; i < Lx; i++) for (let sub = 0; sub < 2; sub++) {
        const s = idx(i, j, k, sub), K = kOf(s); let a = 0, b = 0, c = 0;
        for (let n = 0; n < 4; n++) { const KK = K + nnK[s * 4 + n]; if (KK < Kbase || (inWin(KK) && occ[nnT[s * 4 + n]])) a++; }
        for (let n = 0; n < 12; n++) { const KK = K + nnnK[s * 12 + n]; if (KK < Kbase || (inWin(KK) && occ[nnnT[s * 12 + n]])) { b++; if (nnnK[s * 12 + n] === 1) c++; } }
        nn[s] = a; nnn[s] = b; up[s] = c;
      }
      for (const k of krs) for (let j = 0; j < Ly; j++) for (let i = 0; i < Lx; i++) for (let sub = 0; sub < 2; sub++) { const s = idx(i, j, k, sub); adsUpdate(s); setRate(s, atomRate(s)); }
    }
  }
  // ---- KMC loop
  W.run = function (nEvents) {
    const Fcol = P.F * Lx * Ly;                              // bilayers·columns per unit time → atoms: ×2
    const depSi = 2 * Fcol / (1 + P.ratio), depC = 2 * Fcol * P.ratio / (1 + P.ratio);
    const lowSp = P.face === 'C' ? 0 : 1;                     // C-face: lower atom = Si; Si-face: lower atom = C
    const depLo = lowSp === 0 ? depSi : depC, depUp = lowSp === 0 ? depC : depSi;
    for (let e = 0; e < nEvents; e++) {
      const Rh = tsum(), total = Rh + depLo + depUp;
      W.time += -Math.log(Math.random() + 1e-300) / total;
      let x = Math.random() * total;
      if (x < depLo + depUp) {
        const sub = x < depLo ? 0 : 1;
        if (adsN[sub] > 0) { change(ads[sub][Math.floor(Math.random() * adsN[sub])], 1); W.dep[sub]++; }
      } else {
        x -= depLo + depUp; const s = tfind(x);
        if (!occ[s]) continue;
        let y = Math.random() * rate[s], done = false;
        for (let n = 0; n < 12 && !done; n++) { const t = validTarget(s, n); if (t < 0) continue; const r = hopRate(s, t, n); if (y < r) { change(s, 0); change(t, 1); W.hops++; done = true; } else y -= r; }
        if (!done) { change(s, 0); W.des[s & 1]++; }
      }
      W.events++;
      if ((W.events & 1023) === 0) scroll();
    }
  };
  W.stats = function () {
    let adLo = 0, adUp = 0, edge = 0;
    for (let s = 0; s < NS; s++) if (occ[s] && rate[s] > 0) { if (nn[s] <= 1) { if (s & 1) adUp++; else adLo++; } else if (nn[s] === 2 || nn[s] === 3) edge++; }
    const layers = ((W.dep[0] + W.dep[1]) - (W.des[0] + W.des[1])) / (2 * Lx * Ly);
    return { Kbase, time: W.time, events: W.events, hops: W.hops, adLo, adUp, edge, layers, dep: W.dep.slice(), des: W.des.slice() };
  };
  // mean surface height per column (bilayers) — for step-height analysis
  W.profile = function () {
    const prof = new Float64Array(Lx);
    for (let i = 0; i < Lx; i++) { let s2 = 0; for (let j = 0; j < Ly; j++) { let top = Kbase; for (let K = Kbase + Lz - 1; K >= Kbase; K--) if (occ[idx(i, j, K % Lz, 1)]) { top = K + 1; break; } s2 += top; } prof[i] = s2 / Ly; }
    return prof;
  };
  W.tops = function () {           // highest occupied bilayer (upper atom) per column, absolute K
    const t = new Int16Array(Lx * Ly);
    for (let j = 0; j < Ly; j++) for (let i = 0; i < Lx; i++) { let top = Kbase; for (let K = Kbase + Lz - 1; K >= Kbase; K--) if (occ[idx(i, j, K % Lz, 1)] || occ[idx(i, j, K % Lz, 0)]) { top = K; break; } t[j * Lx + i] = top; }
    return t;
  };
  W.getKbase = () => Kbase;
  W.setParams(cfg.params || {});
  W.reset();
  return W;
}
const API = { createKMC, SEQ, letter };
if (typeof module !== 'undefined' && module.exports) module.exports = API; else root.SiCKMC = API;
// ---- worker wrapper
if (typeof WorkerGlobalScope !== 'undefined' && self instanceof WorkerGlobalScope) {
  let W = null, running = false, speed = 20000, lastPost = 0;
  self.onmessage = ev => {
    const m = ev.data;
    if (m.type === 'init') { W = createKMC(m.cfg); post(); }
    else if (m.type === 'params') { W.setParams(m.params); }
    else if (m.type === 'reset') { W.reset(); post(); }
    else if (m.type === 'run') { running = m.on; if (m.speed) speed = m.speed; if (running) loop(); }
    else if (m.type === 'speed') speed = m.speed;
  };
  function post() { self.postMessage({ type: 'state', occ: W.occ.slice(), Kbase: W.getKbase(), stats: W.stats(), profile: W.profile(), tops: W.tops(), nn: W.nn.slice() }); }
  function loop() {
    if (!running) return;
    const t0 = performance.now();
    while (performance.now() - t0 < 40) W.run(Math.min(2000, speed / 20));
    if (performance.now() - lastPost > 110) { post(); lastPost = performance.now(); }
    setTimeout(loop, 0);
  }
}
})(typeof self !== 'undefined' ? self : this);
