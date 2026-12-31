// SiC Growth Studio (from Studio 4/5): mesoscale step dynamics (BCF terraces, asymmetric step kinetics, 4H terrace/step
// alternation, step–step repulsion, line stiffness, shot noise). 1D = one column; 2D = M coupled columns.
(function (root) {
'use strict';
const kB = 8.617333262e-5, BL = 1.0053 / 4, OMEGA = Math.sqrt(3) / 2 * 0.3073 ** 2;
function gauss() { let u = 0, v = 0; while (u === 0) u = Math.random(); v = Math.random(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); }

function createSteps(N, M) {
  const S = { N, M, x: new Float64Array(N * M), v: new Float64Array(N * M), e: new Float64Array(N * M), t: 0, layers: 0, env: null };
  // env: { T, slope (tan θ), R (m/s), sigma, p }
  S.configure = function (env, restart) {
    const p = env.p, kT = kB * env.T, nu = 10 ** p.nu, a = 0.3073e-9;
    const D0 = a * a * nu / 4 * Math.exp(-p.Em / kT), tau = Math.exp(p.Edes / kT) / nu, k0 = a * nu * Math.exp(-p.Ea / kT);
    const s = Math.max(1e-4, env.slope), L0 = BL / s;            // nm
    const c = {
      kT, L0, h: BL, Lx: N * L0, dy: M > 1 ? N * L0 / M : N * L0, sigma: Math.max(1e-3, env.sigma),
      Vmean: env.R * 1e9 * L0 / BL,                                // nm/s
      g: p.repulse, stiff: p.stiff, D: [], lam: [], dp: [], dm: [],
    };
    for (let ty = 0; ty < 2; ty++) {
      const sg = ty ? 1 : -1;
      const D = D0 * Math.exp(-sg * p.dEmT / 2 / kT);
      c.D[ty] = D / D0; c.lam[ty] = Math.sqrt(D * tau) * 1e9;
      const ks = k0 * Math.exp(-sg * p.dEaS / 2 / kT);
      const kp = ks * Math.exp(-Math.max(0, -p.Ees) / kT), km = ks * Math.exp(-Math.max(0, p.Ees) / kT);
      c.dp[ty] = D / kp * 1e9; c.dm[ty] = D / km * 1e9;           // kinetic lengths (nm) of step type ty
    }
    const kpA = 1 / c.dp[0] + 1 / c.dp[1], kmA = 1 / c.dm[0] + 1 / c.dm[1];
    c.Pes = (kpA - kmA) / (kpA + kmA);                             // >0 normal ES, <0 inverse ES
    const changed = !S.c || Math.abs(S.c.L0 - L0) / L0 > 1e-6;
    S.c = c; S.env = env;
    // linear response of a uniform train to e (for the stiffness stability limit)
    const r0 = rawUniform(c, -1), r1 = rawUniform(c, -1 + 1e-3);
    c.dvde = Math.abs((r1 - r0) / 1e-3) / Math.max(1e-30, rawUniform(c, -1));
    if (restart || changed) S.reset();
  };
  function terrace(c, ty, l, eL, eR, sL, sR, out) {
    // terrace of type ty, width l (nm), left step type sL (ascending, kinetic length dp), right step sR (descending, dm)
    const lam = c.lam[ty], p = lam / c.dp[sL], q = lam / c.dm[sR], z = l / lam, t = Math.tanh(z), sech = z > 700 ? 0 : 1 / Math.cosh(z);
    const den = t * (1 + p * q) + p + q;
    const A0 = (p * eL * (1 + q * t) + q * eR * sech) / den, Al = (q * eR * (1 + p * t) + p * eL * sech) / den;
    out[0] = c.D[ty] * (A0 - eL) / c.dp[sL]; out[1] = c.D[ty] * (Al - eR) / c.dm[sR];
  }
  function rawUniform(c, e) {
    const o = [0, 0]; let v = 0;
    terrace(c, 0, c.L0, e, e, 0, 1, o); v += o[0]; const a = o[1];
    terrace(c, 1, c.L0, e, e, 1, 0, o); v += o[0] + a + o[1];
    return v / 2;
  }
  S.reset = function () {
    const c = S.c;
    for (let m = 0; m < M; m++) for (let i = 0; i < N; i++) S.x[m * N + i] = (i + 0.04 * gauss()) * c.L0;
    S.t = 0; S.layers = 0; S.offset = 0;
  };
  S.span = (m, i) => { const k = m * N + i; return i < N - 1 ? S.x[k + 1] - S.x[k] : S.x[m * N] + S.c.Lx - S.x[k]; };
  function velocities() {
    const c = S.c, o = [0, 0], fm = new Float64Array(N);
    let sum = 0;
    for (let m = 0; m < M; m++) {
      const b = m * N;
      for (let i = 0; i < N; i++) {
        const lR = S.span(m, i), lL = S.span(m, (i - 1 + N) % N);
        let mu = c.g * (1 / Math.max(lR, 0.3) ** 3 - 1 / Math.max(lL, 0.3) ** 3);   // merged steps (<0.3 nm) act as one macrostep
        S.e[b + i] = -1 + mu / c.kT / c.sigma;
      }
      for (let i = 0; i < N; i++) {
        const ip = (i + 1) % N;
        terrace(c, i & 1, Math.max(1e-3, S.span(m, i)), S.e[b + i], S.e[b + ip], i & 1, ip & 1, o);
        S.v[b + i] = o[0]; fm[ip] = o[1];
      }
      for (let i = 0; i < N; i++) { S.v[b + i] += fm[i]; sum += S.v[b + i]; }
    }
    return sum / (N * M);
  }
  S.advance = function (dtTotal) {                 // physical seconds
    const c = S.c; let left = dtTotal, guard = 0;
    const lmin = 0.05;
    while (left > 1e-12 && guard++ < 400) {
      const mean = velocities(); const V0 = c.Vmean / Math.max(1e-30, mean);
      let vmax = 0, lminNow = Infinity;
      for (let k = 0; k < N * M; k++) { S.v[k] *= V0; vmax = Math.max(vmax, Math.abs(S.v[k] - c.Vmean)); }
      for (let m = 0; m < M; m++) for (let i = 0; i < N; i++) lminNow = Math.min(lminNow, S.span(m, i));
      let dt = Math.min(left, 0.08 * c.L0 / c.Vmean, 0.25 * Math.max(lminNow, 0.25 * c.L0) / Math.max(vmax, 1e-9));
      const Cbz = M > 1 ? Math.max(0, c.Pes) * 0.5 * c.Vmean * c.L0 : 0, K4 = Cbz * (10 * c.L0 / (2 * Math.PI)) ** 2;
      const Dst = M > 1 ? c.Vmean * c.dvde * OMEGA * c.stiff / (c.kT * c.sigma) : 0;
      if (M > 1) dt = Math.min(dt, 0.2 * c.dy * c.dy / Math.max(1e-30, Dst + Cbz + 6 * K4 / (c.dy * c.dy)));
      const nx = new Float64Array(N * M);
      for (let m = 0; m < M; m++) {
        const b = m * N, mp = ((m + 1) % M) * N, mm = ((m - 1 + M) % M) * N, mp2 = ((m + 2) % M) * N, mm2 = ((m - 2 + M) % M) * N;
        for (let i = 0; i < N; i++) {
          let v = S.v[b + i];
          if (M > 1) {
            const xyy = (S.x[mp + i] - 2 * S.x[b + i] + S.x[mm + i]) / c.dy ** 2;
            const x4 = (S.x[mp2 + i] - 4 * S.x[mp + i] + 6 * S.x[b + i] - 4 * S.x[mm + i] + S.x[mm2 + i]) / c.dy ** 4;
            v += (Dst - Cbz) * xyy - K4 * x4;          // line stiffness (Gibbs–Thomson, linearised) and BZ meander term
          }
          let dx = v * dt;
          if (M > 1) dx += Math.sqrt(Math.max(0, S.v[b + i]) * dt * OMEGA / c.dy) * gauss();
          nx[b + i] = S.x[b + i] + dx;
        }
      }
      // no crossing: steps merge into bunches but keep order
      for (let m = 0; m < M; m++) {
        const b = m * N;
        for (let pass = 0; pass < 2; pass++) {
          for (let i = 1; i < N; i++) if (nx[b + i] < nx[b + i - 1] + lmin) { const mid = (nx[b + i] + nx[b + i - 1]) / 2; nx[b + i - 1] = mid - lmin / 2; nx[b + i] = mid + lmin / 2; }
          if (nx[b] + c.Lx < nx[b + N - 1] + lmin) { const mid = (nx[b] + c.Lx + nx[b + N - 1]) / 2; nx[b + N - 1] = mid - lmin / 2; nx[b] = mid + lmin / 2 - c.Lx; }
        }
      }
      S.x.set(nx); S.t += dt; left -= dt; S.layers += c.Vmean * dt / c.L0;
      // keep coordinates bounded: shift by one period when every column has advanced past it
      let minx = Infinity; for (let m = 0; m < M; m++) minx = Math.min(minx, S.x[m * N]);
      if (minx > c.Lx) { for (let k = 0; k < N * M; k++) S.x[k] -= c.Lx; S.offset += N; }
    }
  };
  // detrended height map (nm), nx samples along x for each column
  S.heights = function (nx, out) {
    const c = S.c; out = out || new Float32Array(nx * M);
    for (let m = 0; m < M; m++) {
      const b = m * N;
      for (let s = 0; s < nx; s++) {
        const X = (s + 0.5) * c.Lx / nx; let n = 0;
        for (let i = 0; i < N; i++) n += Math.floor((S.x[b + i] - X) / c.Lx);
        out[m * nx + s] = c.h * n + c.h * X / c.L0;              // absolute (consistent across columns), detrended
      }
    }
    let mu = 0; for (let k = 0; k < out.length; k++) mu += out[k]; mu /= out.length;
    for (let k = 0; k < out.length; k++) out[k] -= mu;
    return out;
  };
  S.stats = function () {
    const c = S.c, thr = 0.35 * c.L0, hist = [0, 0, 0, 0, 0, 0]; // 1,2,3,4,5-8,>8 BL
    let nb = 0, hsum = 0, l1 = 0, l2 = 0, n = 0, maxB = 0;
    for (let m = 0; m < M; m++) {
      // start at a wide terrace so a bunch is not split by the periodic seam
      let start = 0, wmax = -1; for (let i = 0; i < N; i++) { const l = S.span(m, i); if (l > wmax) { wmax = l; start = i; } }
      let size = 0;
      for (let q = 1; q <= N; q++) {
        const i = (start + q) % N, l = S.span(m, i); size++; l1 += l; l2 += l * l; n++;
        if (l >= thr) { const bi = size <= 4 ? size - 1 : size <= 8 ? 4 : 5; hist[bi] += size; nb++; hsum += size; maxB = Math.max(maxB, size); size = 0; }
      }
    }
    const mean = l1 / n, sd = Math.sqrt(Math.max(0, l2 / n - mean * mean)), tot = hist.reduce((a, b) => a + b, 0) || 1;
    return { meanBunchBL: hsum / Math.max(1, nb), meanBunchNm: hsum / Math.max(1, nb) * c.h, maxBunchBL: maxB, cv: sd / mean,
      frac: hist.map(v => v / tot), L0: c.L0, layers: S.layers, t: S.t, Pes: c.Pes, lam: c.lam, dp: c.dp, dm: c.dm };
  };
  S.terraceWidths = function () { const w = []; for (let m = 0; m < M; m++) for (let i = 0; i < N; i++) w.push(S.span(m, i)); return w; };
  return S;
}
const API = { createSteps };
if (typeof module !== 'undefined' && module.exports) module.exports = API; else root.SiCSteps = API;
})(typeof self !== 'undefined' ? self : this);
