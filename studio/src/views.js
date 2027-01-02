// ---------------------------------------------------------------- SiC Growth Studio: Boule, Morphology and Atoms windows
// (inserted into app.js's scope by scripts/build_studio.py; uses S, $, $$, fmt, PH, Play …)
// One probe point (r, φ) on the growth front drives all three. Every number shown comes from the run (or the steady
// state) through the same relations as the engine: nucleation.js for the facet and terrace map, physics.js for BCF and CNT.
const Views = (() => {
  const T3 = window.THREE, NU = window.SiCNucl, KB_EV = 8.617333262e-5, BLnm = 0.251325, Cnm = 1.0053, Anm = 0.3073;
  const V = { view: 'furnace', probe: { r: 0, phi: 180 }, t: null, hist: null, histKey: null, field: 'look', exag: 2, cut: true,
    morphMode: 'auto', atomMode: 'kmc', poly: '4H', face: null, dmu: null, colorBy: 'role', scenes: {} };
  const C = { Si: '#e3c06a', C: '#3a3f47', ok: '#33e0a6', bad: '#ff5a5f', warn: '#ffb547' };
  // only ever the current furnace's run (or its live partial run): never a result left from another furnace
  const res = () => S.cur && (S.cur.result || (S.live && S.live.cur === S.cur ? S.live : null));
  const spec = () => S.cur.spec, proc = () => spec().process || {};
  const faceOf = () => V.face || proc().face || 'C';

  // ------------------------------------------------------------ boule history from the seed profiles
  // The finite-volume front is a staircase on the mesh: neighbouring columns sit in different cell rows, so their
  // rates scatter cell by cell and the integrated thickness shows radial "ripples" one cell wide. A real growth front
  // is smooth on that scale (the isotherms are), so the windows show the front smoothed with a Gaussian of
  // FRONT_SMOOTH_MM in r (mirrored at the axis, renormalised at the rim). The furnace model itself is untouched.
  const FRONT_SMOOTH_MM = 4;
  function smoothR(r, v) {
    if (!v || !r || r.length < 3) return v; const s2 = 2 * FRONT_SMOOTH_MM * FRONT_SMOOTH_MM, out = new Array(r.length);
    for (let i = 0; i < r.length; i++) { let a = 0, w = 0;
      for (let q = 0; q < r.length; q++) { const vq = v[q]; if (vq == null || !isFinite(vq)) continue; const ww = (Math.exp(-((r[q] - r[i]) ** 2) / s2) + Math.exp(-((r[q] + r[i]) ** 2) / s2)) * Math.max(r[q], 0.5); a += ww * vq; w += ww; }
      out[i] = w > 0 ? a / w : v[i]; }
    return out;
  }
  function history() {
    const r = res(), key = r ? `${r.summary && r.summary.runtime_s}|${r.seed_profiles ? r.seed_profiles.length : 0}` : 'none';
    if (V.histKey === key) return V.hist; V.histKey = key; V.hist = null;
    if (!r || !r.seed_profiles || !r.seed_profiles.length) return null;
    const out = []; let h = null, tp = null;
    for (const p0 of r.seed_profiles) {
      const p = Object.assign({}, p0, { rate_mm_h: smoothR(p0.r_mm, p0.rate_mm_h), sigma_v: smoothR(p0.r_mm, p0.sigma_v), T_K: smoothR(p0.r_mm, p0.T_K), C_Si: smoothR(p0.r_mm, p0.C_Si), a_C: smoothR(p0.r_mm, p0.a_C) });
      if (!h || h.length !== p.r_mm.length) h = new Array(p.r_mm.length).fill(0);
      const dt = tp == null ? 0 : p.t_h - tp; tp = p.t_h;
      h = h.map((v, i) => Math.max(0, v + (p.rate_mm_h[i] || 0) * dt));
      out.push({ t: p.t_h, r: p.r_mm, h: h.slice(), p });
    }
    return (V.hist = out);
  }
  function rowAt(t) { const r = res(); if (!r || !r.series) return null; let b = r.series[0]; for (const x of r.series) if (Math.abs(x.t_h - t) < Math.abs(b.t_h - t)) b = x; return b; }
  function seedR() { const r = res(); if (r && r.summary && r.summary.seed_diameter_mm) return r.summary.seed_diameter_mm / 2;
    if (r && r.seed_profiles && r.seed_profiles.length) { const q = r.seed_profiles[r.seed_profiles.length - 1].r_mm, n = q.length; return n > 1 ? q[n - 1] + (q[n - 1] - q[n - 2]) / 2 : q[0] * 2; } const f = S.steady && S.steady.front; return f && f.length ? f[f.length - 1].r_mm + 1 : 75; }
  // local state on the whole front at time t (or the steady state): r, σ, T, h, the (r, φ) terrace map, plus the probe cell
  function state() {
    const H = history(); let r, sig, T, h, CSi, aC, rate, gT = 2, t = null, src = 'none';
    if (H && H.length) {
      const tt = V.t == null ? H[H.length - 1].t : V.t; let e = H[0]; for (const x of H) if (x.t <= tt + 1e-9) e = x;
      ({ r, h } = e); sig = e.p.sigma_v; T = e.p.T_K; CSi = e.p.C_Si; aC = e.p.a_C; rate = e.p.rate_mm_h; t = e.t; src = 'run';
      const row = rowAt(e.t); if (row && row.grad_T_crystal_K_mm) gT = row.grad_T_crystal_K_mm;
    } else if (S.steady && S.steady.front && S.steady.front.length) {
      const f = S.steady.front; r = f.map(x => x.r_mm); sig = f.map(x => x.sigma_v); T = f.map(x => x.T_K); h = r.map(() => 0); CSi = f.map(x => x.C_Si_vapour); aC = f.map(x => x.a_C); rate = f.map(x => x.rate_mm_h); src = 'steady';
    } else return null;
    const kin = PH.kinParams(proc().kinetics_js), off = proc().offcut_deg ?? 4, lp = x => { const p = PH.peq(x); return 0.5 * Math.log(p.Si * p.SiC2); };
    const dsdT = (lp(T[0] + 1) - lp(T[0] - 1)) / 2, tm = NU.terraceMap(r, h, sig, T, off, kin, 36, proc().tsd_density_cm2 ?? 1e3, seedR(), gT, dsdT);
    let i = 0; for (let q = 0; q < r.length; q++) if (Math.abs(r[q] - V.probe.r) < Math.abs(r[i] - V.probe.r)) i = q;
    const k = Math.min(35, Math.max(0, Math.floor(((V.probe.phi % 360) + 360) % 360 / 10)));
    const sL = tm.sigMap[i][k], L = tm.L[i][k], lk = PH.localKinetics(sL, T[i], L, kin), xs = PH.xsAt(kin, T[i]);
    const lam = NU.spiralSpacing(sL, T[i], kin), smax = lk.smax, dmuS = Math.log1p(Math.max(smax, 0));
    return { src, t, r, sig, T, h, CSi, aC, rate, tm, kin, off, gT, dsdT, i, k, probe: { r: r[i], phi: (k + 0.5) * 10, T: T[i], sigV: sig[i], sigLoc: sL, L, tanTheta: tm.tl[i][k], facet: tm.facet[i][k],
      CSi: CSi ? CSi[i] : 0.5, aC: aC ? aC[i] : 1, rate: rate[i], h: h[i], lk, xs, lam, smax, dmuS, rates: lk.rates } };
  }

  // ------------------------------------------------------------ shared three.js helpers
  function mkScene(id, opts = {}) {
    if (V.scenes[id]) return V.scenes[id];
    const host = $('#' + id), W = () => host.clientWidth || 800, Hh = () => host.clientHeight || 600;
    const renderer = new T3.WebGLRenderer({ antialias: true, preserveDrawingBuffer: true }); renderer.setPixelRatio(Math.min(2, window.devicePixelRatio || 1)); renderer.setSize(W(), Hh());
    renderer.outputEncoding = T3.sRGBEncoding; renderer.toneMapping = T3.ACESFilmicToneMapping; renderer.toneMappingExposure = 1.0; host.appendChild(renderer.domElement);
    const scene = new T3.Scene(); scene.background = new T3.Color('#06080c');
    const camera = new T3.PerspectiveCamera(opts.fov || 35, W() / Hh(), 0.01, 5000), controls = new T3.OrbitControls(camera, renderer.domElement);
    controls.enableDamping = true; controls.dampingFactor = 0.08;
    scene.add(new T3.HemisphereLight('#9fb8ff', '#141008', 0.55)); const key = new T3.DirectionalLight('#ffffff', 0.95); key.position.set(4, 9, 6); scene.add(key);
    const rim = new T3.DirectionalLight('#59a8ff', 0.35); rim.position.set(-6, 3, -5); scene.add(rim);
    const sc = { id, host, renderer, scene, camera, controls, group: new T3.Group(), tick: null, last: performance.now() };
    scene.add(sc.group);
    sc.resize = () => { renderer.setSize(W(), Hh()); camera.aspect = W() / Hh(); camera.updateProjectionMatrix(); };
    const loop = now => { const dt = Math.min(0.05, (now - sc.last) / 1000); sc.last = now; if (host.style.display === 'block') { controls.update(); if (sc.tick) sc.tick(dt); renderer.render(scene, camera); } requestAnimationFrame(loop); };
    requestAnimationFrame(loop); window.addEventListener('resize', () => sc.resize());
    return (V.scenes[id] = sc);
  }
  const col = h => new T3.Color(h);
  function ramp(v, stops) { v = Math.max(0, Math.min(1, v)); for (let q = 1; q < stops.length; q++) if (v <= stops[q][0]) { const [a, ca] = stops[q - 1], [b, cb] = stops[q], f = (v - a) / (b - a || 1); return new T3.Color(ca).lerp(new T3.Color(cb), f); } return new T3.Color(stops[stops.length - 1][1]); }
  const HEAT = [[0, '#10233f'], [0.35, '#2563a8'], [0.6, '#33e0a6'], [0.8, '#ffc04d'], [1, '#ff5a5f']];
  function disposeGroup(g) { g.traverse(o => { if (o.geometry) o.geometry.dispose(); if (o.material) (Array.isArray(o.material) ? o.material : [o.material]).forEach(m => { if (m.map) m.map.dispose(); m.dispose(); }); }); g.clear(); }
  function spheres(list, radius, seg = 12) {      // list of {x,y,z,c} → one InstancedMesh
    const g = new T3.SphereGeometry(radius, seg, Math.max(6, seg * 0.6 | 0)), m = new T3.MeshStandardMaterial({ roughness: 0.42, metalness: 0.05 });
    const mesh = new T3.InstancedMesh(g, m, Math.max(1, list.length)), M = new T3.Matrix4(); mesh.count = list.length;
    list.forEach((a, q) => { M.makeScale(a.s || 1, a.s || 1, a.s || 1); M.setPosition(a.x, a.y, a.z); mesh.setMatrixAt(q, M); mesh.setColorAt(q, a.c instanceof T3.Color ? a.c : col(a.c)); });
    if (mesh.instanceColor) mesh.instanceColor.needsUpdate = true; return mesh;
  }
  function sticks(pairs, radius, color) {          // [[p, q], …] with p, q = [x,y,z] → InstancedMesh of cylinders
    const g = new T3.CylinderGeometry(radius, radius, 1, 8, 1, true), m = new T3.MeshStandardMaterial({ color, roughness: 0.6 }), mesh = new T3.InstancedMesh(g, m, Math.max(1, pairs.length));
    const up = new T3.Vector3(0, 1, 0), M = new T3.Matrix4(), Q = new T3.Quaternion(), A = new T3.Vector3(), B = new T3.Vector3(), D = new T3.Vector3(); mesh.count = pairs.length;
    pairs.forEach(([p, q], k) => { A.set(...p); B.set(...q); D.subVectors(B, A); const len = D.length(); Q.setFromUnitVectors(up, D.clone().normalize()); M.compose(A.clone().add(B).multiplyScalar(0.5), Q, new T3.Vector3(1, len, 1)); mesh.setMatrixAt(k, M); });
    return mesh;
  }
  function label(text, x, y, z, color = '#c9d3de', size = 0.5) {
    const cv = document.createElement('canvas'); cv.width = 256; cv.height = 64; const g = cv.getContext('2d'); g.font = '600 34px "Inter Variable", Inter, system-ui'; g.fillStyle = color; g.textBaseline = 'middle'; g.fillText(text, 6, 32);
    const sp = new T3.Sprite(new T3.SpriteMaterial({ map: new T3.CanvasTexture(cv), depthTest: false, transparent: true })); sp.position.set(x, y, z); sp.scale.set(size * 4, size, 1); return sp;
  }

  // ------------------------------------------------------------ BOULE
  const FIELDS = { look: 'Appearance (N-doped 4H)', rate: 'Growth rate', sigma: 'Local supersaturation', terrace: 'Terrace width', hazard: '2D-nucleation hazard (run)', facet: 'Facet & off-cut' };
  function fieldValue(st, i, k) {
    const p = st.tm, r = res();
    if (V.field === 'rate') return st.rate[i] / Math.max(1e-6, Math.max(...st.rate));
    if (V.field === 'sigma') return p.sigMap[i][k] / Math.max(1e-6, Math.max(...p.sigMap.flat()));
    if (V.field === 'terrace') return (Math.log10(p.L[i][k] * 1e9) - 0) / 3;      // 1 nm … 1 µm
    if (V.field === 'hazard') { const H = r && r.nucleation_map && r.nucleation_map.hazard_per_m2; if (!H || !H['4H'] || !H['4H'][i]) return 0; const v = (H['4H'][i][k] || 0) + (H['6H'][i][k] || 0) + (H['3C'][i][k] || 0); return v > 0 ? (Math.log10(v) + 12) / 12 : 0; }
    return null;
  }
  // facet as the circle the terrace map reports (centre, diameter), so its rim is drawn round rather than as
  // the 10° × one-cell staircase of the (r, φ) bins
  function inFacet(st, rv, phi) { const f = st.tm.stats; if (!(f && f.facet_area_mm2 > 0)) return false; const [cx, cy] = f.facet_center_mm; return Math.hypot(rv * Math.cos(phi) - cx, rv * Math.sin(phi) - cy) <= f.facet_diameter_mm / 2; }
  function bouleColor(st, i, k, rv, phi) {
    const v = fieldValue(st, i, k), fac = rv != null ? inFacet(st, rv, phi) : st.tm.facet[i][k];
    if (V.field === 'look') return fac ? col('#3d4719') : col('#7d8a3c').lerp(col('#a39246'), Math.min(1, st.h[i] / 40));
    if (V.field === 'facet') return fac ? col('#ffc04d') : ramp(Math.min(1, Math.atan(st.tm.tl[i][k]) * 180 / Math.PI / 12), [[0, '#2563a8'], [0.33, '#33e0a6'], [1, '#10233f']]);
    return ramp(v, HEAT);
  }
  function buildBoule() {
    const sc = mkScene('vBoule'); disposeGroup(sc.group); const st = state();
    const R = seedR(), sx = 1 / R * 3, ex = V.exag, nphi = 180, g = sc.group;
    // seed wafer
    const seed = new T3.Mesh(new T3.CylinderGeometry(R * sx, R * sx, 0.5 * sx * ex, 96), new T3.MeshStandardMaterial({ color: '#4f5a3a', roughness: 0.5, metalness: 0.1 })); seed.position.y = -0.25 * sx * ex; g.add(seed);
    if (!st) { sc.info = 'No run yet: run a recipe or a steady state on the Furnace tab.'; frameCam(sc, R * sx); return; }
    const r = st.r, h = st.h, n = r.length, rr = [0, ...r, R];
    const hh = q => (q <= 0 ? h[0] : q >= rr.length - 1 ? h[n - 1] : h[q - 1]);
    // top surface on (r, φ); φ from 0 to 2π (or a 270° cutaway), φ = 0 is the off-cut direction (+x)
    const ph0 = 0, ph1 = V.cut ? Math.PI : 2 * Math.PI, pos = [], colr = [], idx = [];
    for (let q = 0; q < rr.length; q++) for (let m = 0; m <= nphi; m++) {
      const phi = ph0 + (ph1 - ph0) * m / nphi, i = Math.min(n - 1, Math.max(0, q - 1)), k = Math.min(35, Math.floor(((phi * 180 / Math.PI) % 360) / 10));
      pos.push(rr[q] * sx * Math.cos(phi), hh(q) * sx * ex, -rr[q] * sx * Math.sin(phi)); const c = bouleColor(st, i, k, rr[q], phi); colr.push(c.r, c.g, c.b);
    }
    const W = nphi + 1; for (let q = 0; q < rr.length - 1; q++) for (let m = 0; m < nphi; m++) { const a = q * W + m; idx.push(a, a + W, a + 1, a + 1, a + W, a + W + 1); }
    const top = new T3.BufferGeometry(); top.setAttribute('position', new T3.Float32BufferAttribute(pos, 3)); top.setAttribute('color', new T3.Float32BufferAttribute(colr, 3)); top.setIndex(idx); top.computeVertexNormals();
    const mat = new T3.MeshPhysicalMaterial({ vertexColors: true, roughness: 0.18, metalness: 0.0, clearcoat: 0.8, clearcoatRoughness: 0.15, side: T3.DoubleSide });
    g.add(new T3.Mesh(top, mat));
    // side wall
    const sp = [], si = [], sc2 = [], he = h[n - 1]; for (let m = 0; m <= nphi; m++) { const phi = ph0 + (ph1 - ph0) * m / nphi, x = R * sx * Math.cos(phi), z = -R * sx * Math.sin(phi); sp.push(x, 0, z, x, he * sx * ex, z); const c = V.field === 'look' ? col('#56602a') : col('#2a3542'); sc2.push(c.r, c.g, c.b, c.r, c.g, c.b); }
    for (let m = 0; m < nphi; m++) { const a = 2 * m; si.push(a, a + 2, a + 1, a + 1, a + 2, a + 3); }
    const side = new T3.BufferGeometry(); side.setAttribute('position', new T3.Float32BufferAttribute(sp, 3)); side.setAttribute('color', new T3.Float32BufferAttribute(sc2, 3)); side.setIndex(si); side.computeVertexNormals();
    g.add(new T3.Mesh(side, new T3.MeshStandardMaterial({ vertexColors: true, roughness: 0.55, side: T3.DoubleSide })));
    if (V.cut) g.add(cutPlane(st, R, sx, ex));
    // off-cut arrow and probe marker
    const ar = new T3.ArrowHelper(new T3.Vector3(1, 0, 0), new T3.Vector3(R * sx * 1.04, 0.02, 0.05), R * sx * 0.25, 0xffc04d, 0.1, 0.06); g.add(ar); g.add(label('off-cut [11-20]', R * sx * 1.18, 0.16, 0.05, '#ffc04d', 0.16));
    const pr = st.probe, phr = pr.phi * Math.PI / 180, mk = new T3.Mesh(new T3.SphereGeometry(0.06, 16, 12), new T3.MeshBasicMaterial({ color: '#4ea1ff' }));
    mk.position.set(pr.r * sx * Math.cos(phr), pr.h * sx * ex + 0.05, -pr.r * sx * Math.sin(phr)); g.add(mk);
    frameCam(sc, R * sx);
  }
  function cutPlane(st, R, sx, ex) {
    // axial section along φ = 0 / π (the off-cut plane): growth striations every ~2 h and the facet core (darker, N-rich)
    const H = history() || [], hmax = Math.max(0.5, ...(st.h || [0])), cv = document.createElement('canvas'); cv.width = 1024; cv.height = 512; const g = cv.getContext('2d');
    const X = x => (x + R) / (2 * R) * cv.width, Y = z => cv.height - z / hmax * cv.height;
    g.fillStyle = '#6f7d35'; g.fillRect(0, 0, cv.width, cv.height);
    const hAt = (e, x) => { const a = Math.abs(x); let q = 0; while (q < e.r.length - 1 && e.r[q + 1] < a) q++; const r0 = e.r[q], r1 = e.r[Math.min(q + 1, e.r.length - 1)], f = r1 > r0 ? Math.min(1, Math.max(0, (a - r0) / (r1 - r0))) : 0; return e.h[q] + f * (e.h[Math.min(q + 1, e.h.length - 1)] - e.h[q]); };
    const fh = (res() && res().nucleation_map && res().nucleation_map.facet_history) || [];
    const tNow = st.t == null ? Infinity : st.t;
    // facet core: for each output, the facet chord on this section at that height
    for (let q = 1; q < H.length && H[q].t <= tNow + 1e-9; q++) {
      const f = fh.find(z => Math.abs(z.t_h - H[q].t) < 1e-6); if (!f || !(f.facet_area_mm2 > 0)) continue;
      const cx = f.facet_center_mm[0], rad = f.facet_diameter_mm / 2, x0 = Math.max(-R, cx - rad), x1 = Math.min(R, cx + rad);
      g.fillStyle = 'rgba(40,48,16,0.55)'; g.beginPath(); for (let s = 0; s <= 40; s++) { const x = x0 + (x1 - x0) * s / 40; const z = hAt(H[q], x); s ? g.lineTo(X(x), Y(z)) : g.moveTo(X(x), Y(z)); } for (let s = 40; s >= 0; s--) { const x = x0 + (x1 - x0) * s / 40; g.lineTo(X(x), Y(hAt(H[q - 1], x))); } g.closePath(); g.fill();
    }
    // striations
    g.strokeStyle = 'rgba(25,32,10,0.55)'; g.lineWidth = 1.6; let lastT = -1e9;
    for (const e of H) { if (e.t > tNow + 1e-9 || e.t - lastT < 2 - 1e-9 || Math.max(...e.h) <= 0) continue; lastT = e.t; g.beginPath(); for (let s = 0; s <= 120; s++) { const x = -R + 2 * R * s / 120; const z = hAt(e, x); s ? g.lineTo(X(x), Y(z)) : g.moveTo(X(x), Y(z)); } g.stroke(); }
    // clip above the current front
    const eNow = H.filter(e => e.t <= tNow + 1e-9).pop(); if (eNow) { g.globalCompositeOperation = 'destination-out'; g.fillStyle = '#000'; g.beginPath(); g.moveTo(0, 0); for (let s = 0; s <= 160; s++) { const x = -R + 2 * R * s / 160; g.lineTo(X(x), Y(hAt(eNow, x))); } g.lineTo(cv.width, 0); g.closePath(); g.fill(); g.globalCompositeOperation = 'source-over'; }
    const tex = new T3.CanvasTexture(cv); tex.encoding = T3.sRGBEncoding;
    const m = new T3.Mesh(new T3.PlaneGeometry(2 * R * sx, hmax * sx * ex), new T3.MeshBasicMaterial({ map: tex, transparent: true, side: T3.DoubleSide, alphaTest: 0.02 }));
    m.position.set(0, hmax * sx * ex / 2, 0.001); return m;
  }
  function frameCam(sc, R) { if (sc.framed) return; sc.framed = true; sc.camera.position.set(R * 1.4, R * 1.5, R * 2.0); sc.controls.target.set(0, 0.2, 0); sc.controls.update(); }
  function drawWafer() {
    const cv = $('#waferMap'); if (!cv) return; const g = cv.getContext('2d'), Wd = cv.width, Hd = cv.height, st = state(); g.clearRect(0, 0, Wd, Hd);
    const R = seedR(), cx = Wd / 2, cy = Hd / 2, sc = (Math.min(Wd, Hd) / 2 - 14) / R;
    g.fillStyle = '#0b1017'; g.beginPath(); g.arc(cx, cy, R * sc, 0, 2 * Math.PI); g.fill();
    if (st) { const r = st.r, rr = [0, ...r.slice(0, -1).map((v, i) => (v + r[i + 1]) / 2), R];
      for (let i = 0; i < r.length; i++) for (let k = 0; k < 36; k++) { const a0 = k * Math.PI / 18, a1 = (k + 1) * Math.PI / 18, c = bouleColor(st, i, k);
        g.fillStyle = `rgb(${c.r * 255 | 0},${c.g * 255 | 0},${c.b * 255 | 0})`; g.beginPath(); g.arc(cx, cy, rr[i + 1] * sc, -a0, -a1, true); g.arc(cx, cy, rr[i] * sc, -a1, -a0, false); g.closePath(); g.fill(); }
      // facet outline
      g.strokeStyle = '#ffc04d'; g.lineWidth = 1.5; for (let i = 0; i < r.length; i++) for (let k = 0; k < 36; k++) if (st.tm.facet[i][k] && (i === r.length - 1 || !st.tm.facet[i + 1][k])) { g.beginPath(); g.arc(cx, cy, rr[i + 1] * sc, -k * Math.PI / 18, -(k + 1) * Math.PI / 18, true); g.stroke(); }
      const p = st.probe, a = p.phi * Math.PI / 180; g.strokeStyle = '#4ea1ff'; g.lineWidth = 2; g.beginPath(); g.arc(cx + p.r * sc * Math.cos(a), cy - p.r * sc * Math.sin(a), 6, 0, 2 * Math.PI); g.stroke();
    }
    g.strokeStyle = '#2a3542'; g.lineWidth = 1; g.beginPath(); g.arc(cx, cy, R * sc, 0, 2 * Math.PI); g.stroke();
    g.fillStyle = '#ffc04d'; g.font = '11px "Inter Variable", Inter, system-ui'; g.fillText('off-cut →', cx + R * sc - 52, cy - 6);
  }
  function onWaferClick(e) {
    const cv = $('#waferMap'), b = cv.getBoundingClientRect(), x = (e.clientX - b.left) * cv.width / b.width - cv.width / 2, y = -((e.clientY - b.top) * cv.height / b.height - cv.height / 2);
    const R = seedR(), sc = (Math.min(cv.width, cv.height) / 2 - 14) / R, r = Math.hypot(x, y) / sc; if (r > R) return;
    V.probe = { r, phi: ((Math.atan2(y, x) * 180 / Math.PI) + 360) % 360 }; refresh();
  }

  // ------------------------------------------------------------ MORPHOLOGY
  const STEP_P = { offcut: 4, face: 'C', Em: 0.8, Edes: 3.0, Ea: 1.4, Ees: -0.20, nu: 13, dEmT: 0.10, dEaS: 0.10, repulse: 0.0002, stiff: 1.0 };
  function morphMode(pr) { return V.morphMode === 'auto' ? (pr.facet ? 'spiral' : 'vicinal') : V.morphMode; }
  function buildMorph() {
    const sc = mkScene('vMorph'); disposeGroup(sc.group); const st = state();
    // before any run: an example 4° vicinal surface at 2230 °C so the window is never empty
    const pr = st ? st.probe : { T: 2500, tanTheta: Math.tan(4 * Math.PI / 180), rate: 0.2, sigLoc: 0.02, facet: false, lam: NaN, example: true }, mode = morphMode(pr), NX = 160, NY = 96;
    let Wnm, heights, parity;
    if (mode === 'vicinal') {
      if (!V.steps) V.steps = SiCSteps.createSteps(24, 32);
      const env = { T: Math.max(1900, pr.T), slope: Math.max(2e-4, pr.tanTheta), R: Math.max(0.02, pr.rate) * 1e-3 / 3600, sigma: Math.max(1e-3, pr.sigLoc), p: STEP_P };
      V.steps.configure(env, true); Wnm = V.steps.c.Lx;
      heights = null; parity = (m, s) => { const X = (s + 0.5) * V.steps.c.Lx / NX; let nn = 0; for (let i = 0; i < 24; i++) nn += Math.floor((V.steps.x[m * 24 + i] - X) / V.steps.c.Lx); return nn; };
    } else {
      const lam = isFinite(pr.lam) ? pr.lam * 1e9 : 200; Wnm = 5 * lam; V.spiralW = 0;
      heights = null; parity = null; V.spiral = { lam, hs: Cnm / 2 };
    }
    const geo = new T3.PlaneGeometry(1, 1, NX - 1, mode === 'vicinal' ? 31 : NY - 1), mat = new T3.MeshStandardMaterial({ vertexColors: true, roughness: 0.5, metalness: 0.02, side: T3.DoubleSide, flatShading: true });
    geo.setAttribute('color', new T3.Float32BufferAttribute(new Float32Array(geo.attributes.position.count * 3), 3));
    const mesh = new T3.Mesh(geo, mat); mesh.rotation.x = -Math.PI / 2; sc.group.add(mesh);
    const ex = 18 * V.exag, sXY = 4 / Wnm, colA = col('#2fa57a'), colB = col('#56c79b'), colE = col('#cfeee0');
    const NYv = mode === 'vicinal' ? 32 : NY;
    sc.tick = dt => {
      const P = geo.attributes.position, Cc = geo.attributes.color;
      if (mode === 'vicinal') { V.steps.advance(dt * 0.4 * V.steps.c.L0 / Math.max(1e-30, V.steps.c.Vmean)); const zs = 1.1 / 24, nn = new Int32Array(NX * NYv); let mean = 0;
        for (let m = 0; m < NYv; m++) for (let s = 0; s < NX; s++) { const v = m * NX + s; nn[v] = parity(m, s); mean += nn[v]; } mean /= NX * NYv;
        for (let m = 0; m < NYv; m++) for (let s = 0; s < NX; s++) { const v = m * NX + s, z = (nn[v] - mean) * zs; P.setXYZ(v, (s / (NX - 1) - 0.5) * Wnm * sXY, ((m / (NYv - 1)) - 0.5) * Wnm * sXY * 0.75, z); const c = (nn[v] & 1) ? colA : colB; Cc.setXYZ(v, c.r, c.g, c.b); } }
      else { V.spiralW += dt * 0.25; const { lam, hs } = V.spiral;
        for (let m = 0; m < NY; m++) for (let s = 0; s < NX; s++) { const v = m * NX + s, x = (s / (NX - 1) - 0.5) * Wnm, y = (m / (NY - 1) - 0.5) * Wnm * 0.75, rho = Math.hypot(x, y), th = Math.atan2(y, x) / (2 * Math.PI);
          const turns = 2 * (rho / lam - th + V.spiralW), nstep = Math.floor(turns), z = -hs * (nstep - 2 * V.spiralW); P.setXYZ(v, x * sXY, y * sXY, z * sXY * ex * 0.25); const c = (nstep & 1) ? colA : colB; const edge = turns - nstep < 0.06; const cc = edge ? colE : c; Cc.setXYZ(v, cc.r, cc.g, cc.b); } }
      P.needsUpdate = true; Cc.needsUpdate = true; geo.computeVertexNormals();
    };
    sc.tick(0.016);
    if (!sc.framed) { sc.framed = true; sc.camera.position.set(0, 4.6, 5.4); sc.controls.target.set(0, 0, 0); sc.controls.update(); }
    V.morphInfo = { mode, Wnm, pr, st, example: !st };
  }

  // ------------------------------------------------------------ ATOMS
  const LETTER = [0, 1, 2, 1];  // 4H ABCB (kmc.js SEQ)
  const site = (i, j, f, a = Anm * 10) => [(i + f + 0.5 * (j + f)) * a, Math.sqrt(3) / 2 * (j + f) * a];
  function kmcParams(pr) {
    // lnFD: deposition per column per hop attempt. −12.5 at a 3.5 nm terrace keeps adatoms reaching the steps before they
    // meet each other (tests/js: step crossings per row = Ns, no terrace islands); wider terraces get a lower flux, ∝ 1/L².
    const Lnm = Math.max(0.5, (pr.L || 3.5e-9) * 1e9), lnF = -12.5 - 2 * Math.log(Math.max(1, Math.min(4, Lnm / 3.5)));
    const Cf = faceOf() === 'C', KP = { lnFD: lnF, BI: 0.5, Enn: 0.75, ECC: 0.65, ESiSi: 0.35, dSi: 0, dC: 0.3, EdesSi: 2.2, EdesC: 4.0 };
    const csi = Math.max(0.2, Math.min(5, pr.CSi || 1));
    return { T: Math.max(1900, pr.T), lnFD: KP.lnFD, BI: KP.BI, Enn: KP.Enn, Eup: Cf ? KP.ECC : KP.ESiSi, Elo: Cf ? KP.ESiSi : KP.ECC, dUp: Cf ? KP.dC : KP.dSi, dLo: Cf ? KP.dSi : KP.dC,
      EdesUp: Cf ? KP.EdesC : KP.EdesSi, EdesLo: Cf ? KP.EdesSi : KP.EdesC, ratio: csi, face: faceOf() };
  }
  function startKmc(pr) {
    // helical boundary: crossing the seam shifts the bilayer index by Ns, so Ns must be a multiple of 4 (the 4H period)
    const Lnm = Math.max(0.5, pr.L * 1e9), Ns = Lnm < 2.6 ? 8 : 4, Lx = Math.max(32, Math.min(96, 2 * Math.round(Ns * Lnm / Anm / 2)));
    if (V.kmc && V.kmcNs === Ns && V.kmcLx === Lx && V.kmcFace === faceOf()) { V.kmc.postMessage({ type: 'params', params: kmcParams(pr) }); return; }
    if (V.kmc) V.kmc.terminate();
    try { V.kmc = new Worker(URL.createObjectURL(new Blob([$('#kmc-src').textContent], { type: 'text/javascript' }))); } catch (e) { V.kmc = null; return; }
    V.kmcNs = Ns; V.kmcLx = Lx; V.kmcFace = faceOf(); V.kmcState = null;
    V.kmc.onmessage = ev => { if (ev.data.type === 'state') { V.kmcState = ev.data; V.kmcDirty = true; } };
    V.kmc.postMessage({ type: 'init', cfg: { Lx, Ly: 32, Lz: 32, Ns, params: kmcParams(pr) } }); V.kmc.postMessage({ type: 'run', on: V.view === 'atoms' && V.atomMode === 'kmc', speed: 30000 });
  }
  // Step flow, drawn as a surface: the top bilayer of every column, plus the bilayers exposed on step risers.
  // Periodic images: the cell is shown 2 × 2. Across the x seam the helical boundary lowers the surface by Ns bilayers
  // (the miscut), across the y seam nothing changes, so step trains continue straight through the seams.
  const TERR = ['#1d6f8c', '#2a9d8f', '#57c4a2', '#a3e0b5', '#e9f5c9', '#8fc9e8'];
  function drawKmc(sc) {
    const s = V.kmcState; if (!s) return; disposeGroup(sc.group);
    const Lx = V.kmcLx || 48, Ly = 32, Lz = 32, Ns = V.kmcNs || 4, occ = s.occ, Kb = s.Kbase, d = Cnm * 10 / 4, a = Anm * 10, Cf = faceOf() === 'C', tops = s.tops;
    const ring = K => ((K % Lz) + Lz) % Lz, at = (i, j, K, sub) => occ[((((ring(K)) * Ly + j) * Lx + i) << 1) | sub];
    const top = (i, j) => { let K = Kb; const ii = ((i % Lx) + Lx) % Lx, sh = Math.floor(i / Lx) * Ns, jj = ((j % Ly) + Ly) % Ly; K = tops[jj * Lx + ii]; return K - sh; };  // helical image
    const NB = [[1, 0], [-1, 0], [0, 1], [0, -1], [1, -1], [-1, 1]];
    let Kmin = Infinity, Kmax = -Infinity; for (let q = 0; q < tops.length; q++) { Kmin = Math.min(Kmin, tops[q]); Kmax = Math.max(Kmax, tops[q]); }
    const list = [];
    let nAd = 0;
    for (const ix of [0, 1]) for (const iy of [0, 1]) for (let j = 0; j < Ly; j++) for (let i = 0; i < Lx; i++) {
      const Kt = tops[j * Lx + i], nbTop = NB.map(([di, dj]) => top(i + di, j + dj)), lowN = Math.min(...nbTop), isAd = nbTop.every(v => v < Kt);
      if (isAd && ix === 0 && iy === 0) nAd++;
      const Klo = Math.max(Kt - 3, Math.min(Kt, lowN + 1));          // top bilayer + exposed riser bilayers
      for (let K = Kt; K >= Klo; K--) for (let sub = 1; sub >= 0; sub--) {
        if (!at(i, j, K, sub)) continue;
        const L = LETTER[(((K + sub) % 4) + 4) % 4], [x, y] = site(i + ix * Lx, j + iy * Ly, L / 3, a), z = (K - ix * Ns) * d + (sub ? d / 4 : 0), el = (sub === 0) === Cf ? 'Si' : 'C';
        let c;
        if (V.colorBy === 'species') c = C[el];
        else if (isAd && K === Kt) c = '#ffd166';
        else { c = TERR[(((K - Kmin) % TERR.length) + TERR.length) % TERR.length]; if (K < Kt) c = col(c).multiplyScalar(0.62); }
        list.push({ x: x - (Lx + 0.5 * Ly) * a, y: z - (Kmax + Kmin) / 2 * d, z: -(y - Ly * a * Math.sqrt(3) / 2), c, s: (el === 'Si' ? 1 : 0.74) * (isAd && K === Kt ? 1.15 : 1) });
      }
    }
    sc.group.add(spheres(list, 0.62, 10));
    // outline of the simulation cell (the image at ix = iy = 0), at the mean surface height
    const zc = (Kmax - Kmin) / 2 * d + 1.5, corner = (i, j) => { const [x, y] = site(i, j, 0, a); return new T3.Vector3(x - (Lx + 0.5 * Ly) * a, zc, -(y - Ly * a * Math.sqrt(3) / 2)); };
    const loop = new T3.LineLoop(new T3.BufferGeometry().setFromPoints([corner(0, 0), corner(Lx, 0), corner(Lx, Ly), corner(0, Ly)]), new T3.LineBasicMaterial({ color: '#ffffff', transparent: true, opacity: 0.55 }));
    sc.group.add(loop);
    V.kmcCount = list.length; V.kmcAd = nAd;
  }
  function islandSetup(pr, reset) {
    const dmu = V.dmu != null ? V.dmu : pr.dmuS, kin = PH.kinParams(proc().kinetics_js), om = Anm * Anm * Math.sqrt(3) / 2 * 1e-18;
    const eps = om * ((kin.excess && kin.excess['6H']) || 0.0092) / 1.602176634e-19;
    if (!V.island) V.island = SiCIsland.createIsland({ L: 40 });
    V.island.setParams({ T: pr.T, dmu_kT: dmu, Eb: kin.edge_eV, Em: 0.9, eps_f: eps }); if (reset) V.island.reset();
    V.islandP = { dmu, eps, T: pr.T, Eb: kin.edge_eV };
  }
  function drawIsland(sc) {
    disposeGroup(sc.group); const W = V.island, L = W.L, a = Anm * 10, d = Cnm * 10 / 4, Cf = faceOf() === 'C', up = Cf ? 'C' : 'Si', lo = Cf ? 'Si' : 'C', list = [], off = L * a * 0.75;
    for (let j = 0; j < L; j++) for (let i = 0; i < L; i++) {          // substrate: top bilayer B (upper), C (lower)
      const [x, y] = site(i, j, 0), [x2, y2] = site(i, j, 2 / 3); list.push({ x: x - off, y: 0, z: -(y - off * 0.55), c: col(C[up]).multiplyScalar(0.55), s: 0.85 }, { x: x2 - off, y: -d / 4, z: -(y2 - off * 0.55), c: col(C[lo]).multiplyScalar(0.5), s: 0.7 });
    }
    // periodic images: shift the lattice so the centre of mass of the adatoms sits mid-cell (circular mean on the torus),
    // then fold every atom into that window, so an island on a seam is drawn whole instead of split across the edges
    let ci = 0, si = 0, cj = 0, sj = 0, nOcc = 0;
    for (let s = 0; s < W.N; s++) if (W.occ[s]) { const i = s % L, j = ((s / L) | 0) % L; ci += Math.cos(2 * Math.PI * i / L); si += Math.sin(2 * Math.PI * i / L); cj += Math.cos(2 * Math.PI * j / L); sj += Math.sin(2 * Math.PI * j / L); nOcc++; }
    const ic = nOcc ? Math.round(Math.atan2(si, ci) / (2 * Math.PI) * L) : 0, jc = nOcc ? Math.round(Math.atan2(sj, cj) / (2 * Math.PI) * L) : 0;
    const fold = (v, c) => ((v - c + Math.floor(L / 2)) % L + L) % L;
    for (let s = 0; s < W.N; s++) if (W.occ[s]) {
      const reg = s >= L * L ? 1 : 0, i = fold(s % L, ic), j = fold(((s / L) | 0) % L, jc), f = (1 + reg) / 3, x = (i + f + 0.5 * (j + f)) * a, y = Math.sqrt(3) / 2 * (j + f) * a, [xb, yb] = site(i, j, 0);
      const cu = V.colorBy === 'species' ? col(C[up]) : col(reg ? C.bad : C.ok);
      list.push({ x: x - off, y: d, z: -(y - off * 0.55), c: cu, s: 1 }, { x: xb - off, y: 3 * d / 4, z: -(yb - off * 0.55), c: V.colorBy === 'species' ? col(C[lo]) : col(reg ? '#a03034' : '#1f8a63'), s: 0.75 });
    }
    sc.group.add(spheres(list, 0.62, 10));
  }
  function drawPoly(sc) {
    disposeGroup(sc.group); const P = SiCPoly.build(V.poly, { nx: 4, ny: 4, cells: V.poly === '15R' ? 1 : V.poly === '2H' ? 3 : 2, face: faceOf() === 'C' ? 'C' : 'Si' });
    const cx = 2.5 * P.a, cy = 1.2 * P.a, zmid = P.atoms[P.atoms.length - 1].z / 2, list = P.atoms.map(t => ({ x: t.x - cx, y: t.z - zmid, z: -(t.y - cy), c: C[t.el], s: t.el === 'Si' ? 1 : 0.72 }));
    sc.group.add(spheres(list, 0.42, 14));
    sc.group.add(sticks(P.bonds.map(([p, q]) => [[list[p].x, list[p].y, list[p].z], [list[q].x, list[q].y, list[q].z]]), 0.09, '#9aa6b4'));
    const n = P.seq.length, nb = P.atoms[P.atoms.length - 1].k + 1;
    const xl = Math.min(...list.map(a => a.x)) - 1.6, xr = Math.max(...list.map(a => a.x)) + 1.2;
    for (let k = 0; k < nb; k++) { const y = k * P.d + P.d / 8 - zmid; sc.group.add(label(`${P.seq[k % n]}  ${P.hk[k % n]}`, xl - 3.2, y, 0, P.hk[k % n] === 'h' ? '#ffc04d' : '#8fd8ff', 1.3)); }
    const y0 = -zmid, y1 = P.c - zmid, bar = new T3.Line(new T3.BufferGeometry().setFromPoints([new T3.Vector3(xr, y0, 0), new T3.Vector3(xr, y1, 0)]), new T3.LineBasicMaterial({ color: '#ffc04d' })); sc.group.add(bar);
    sc.group.add(label(`c = ${P.c.toFixed(2)} Å`, xr + 3.4, (y0 + y1) / 2, 0, '#ffc04d', 1.2));
    V.polyInfo = P;
  }
  function buildAtoms(reset) {
    const sc = mkScene('vAtoms'); const st = state(); const pr = st ? st.probe : { T: 2500, sigLoc: 0.05, L: 3.6e-9, CSi: 1, dmuS: 0.05, rates: {} };
    if (V.atomMode !== 'kmc' && V.kmc) V.kmc.postMessage({ type: 'run', on: false });
    if (V.atomMode === 'kmc') { startKmc(pr); V.kmc && V.kmc.postMessage({ type: 'run', on: true, speed: 30000 }); let acc = 1; sc.tick = dt => { acc += dt; if (V.kmcDirty) { V.kmcDirty = false; drawKmc(sc); if (acc > 0.8) { acc = 0; live(); } } }; if (!V.kmcState) disposeGroup(sc.group); }
    else if (V.atomMode === 'island') { islandSetup(pr, reset); let acc = 0, acc2 = 0; sc.tick = dt => { V.island.run(120000); acc += dt; acc2 += dt; if (acc > 0.12) { acc = 0; drawIsland(sc); } if (acc2 > 0.6) { acc2 = 0; live(); } }; drawIsland(sc); }
    else { sc.tick = null; drawPoly(sc); }
    const dist = { kmc: 430, island: 175, poly: 64 }[V.atomMode];
    if (sc.framed !== V.atomMode) { sc.framed = V.atomMode; if (V.atomMode === 'poly') sc.camera.position.set(dist * 0.22, dist * 0.16, dist); else sc.camera.position.set(0, dist * 0.62, dist * 0.82); sc.controls.target.set(0, V.atomMode === 'poly' ? 0 : -4, 0); sc.controls.update(); }
    V.atomPr = pr;
  }

  // ------------------------------------------------------------ side panel (probe, controls, numbers)
  const f3 = (v, d = 3) => v == null || !isFinite(v) ? '—' : Math.abs(v) >= 1e4 || (Math.abs(v) > 0 && Math.abs(v) < 1e-3) ? v.toExponential(2) : (+v).toFixed(d);
  const kv = rows => `<table class="tbl">${rows.map(([k, v, n]) => `<tr><td>${k}</td><td class="num"><b>${v}</b></td></tr>${n ? `<tr><td colspan="2" class="small muted" style="white-space:normal;border-bottom:0;padding-top:0">${n}</td></tr>` : ''}`).join('')}</table>`;
  function panel() {
    const el = $('#viewPanel'); if (!el) return; const st = state(), pr = st && st.probe;
    const head = st ? `<div class="small muted" style="margin-bottom:6px">${st.src === 'run' ? `run at t = ${fmt(st.t, 2)} h` : 'steady state'} · probe r = ${fmt(pr.r, 1)} mm, φ = ${fmt(pr.phi, 0)}° from the off-cut</div>` : '<div class="small muted">Run a recipe or a steady state on the Furnace tab first.</div>';
    let body = '';
    if (V.view === 'boule') {
      const fs = st && st.tm.stats, r = res(), sm = r && r.summary;
      body = `<div class="seg" id="bField" style="flex-wrap:wrap;margin-bottom:8px">${Object.entries(FIELDS).map(([k, v]) => `<button data-f="${k}" class="${V.field === k ? 'on' : ''}">${v}</button>`).join('')}</div>
        <canvas id="waferMap" width="236" height="236" style="width:236px;height:236px;cursor:crosshair;display:block;margin:4px auto"></canvas>
        <div class="small muted" style="text-align:center;margin-bottom:6px">Click the wafer to move the probe.</div>
        <div class="row small"><label><input type="checkbox" id="bCut" ${V.cut ? 'checked' : ''}> axial cut</label><label>relief <select id="bEx">${[1, 2, 5].map(x => `<option ${V.exag === x ? 'selected' : ''}>${x}</option>`).join('')}</select></label></div>` +
        (st ? kv([['Facet diameter', `${f3(fs.facet_diameter_mm, 1)} mm`, 'The (0001) facet is the flat cut of the dome that lags δ behind it, δ = (σ_f − σ_v)/(dσ/dT · G_T).'],
          ['Facet offset', fs.facet_area_mm2 > 0 ? `${f3(Math.hypot(...fs.facet_center_mm), 1)} mm` : '—', 'Toward the up-step side (φ = 180°): the dome slope cancels the 4° off-cut there.'],
          ['Facet lag δ', `${f3(fs.facet_lag_mm, 2)} mm`], ['σ on the facet', f3(fs.sigma_facet, 3)], ['Crystal G_T', `${f3(st.gT, 2)} K/mm`],
          ['Max front slope', `${f3(fs.max_front_slope_deg, 2)}°`], ['TSDs on the facet', f3(fs.facet_tsd_count, 0), 'ρ_TSD = 10³ cm⁻² (Arzig 2019): spirals supply the facet steps.'],
          ...(sm ? [['2D margin, run max (4H/6H/3C)', ['4H', '6H', '3C'].map(a => f3((sm.nucleation_margin_max || {})[a], 2)).join(' / '), 'σ_facet / σ_onset, onset = 1 nucleus per facet per hour. Above 1: islands, and foreign polytypes on the facet.'],
            ['Expected 2D nuclei (run)', f3(sm.expected_2D_nuclei_total, 2)], ['Seed edge S_max', `${f3(sm.edge_S_max, 3)} (onset ${f3(sm.edge_onset_S, 2)})`, 'Graphite around the seed edge; Yang 2022 polycrystal guardrail.']] : [])]) : '');
    } else if (V.view === 'morphology') {
      const mi = V.morphInfo, sp = mi && mi.pr, mode = mi ? mi.mode : '—', ss = mode === 'vicinal' && V.steps ? V.steps.stats() : null;
      const cnt = st ? SiCIsland.cntIsland(Math.log1p(Math.max(0, sp.sigLoc)), sp.T, (st.kin.edge_eV)) : null;
      body = `<div class="seg" id="mMode" style="margin-bottom:8px">${[['auto', 'Auto'], ['vicinal', 'Step train'], ['spiral', 'Facet spiral']].map(([k, v]) => `<button data-m="${k}" class="${V.morphMode === k ? 'on' : ''}">${v}</button>`).join('')}</div>` +
        (st ? kv([['Here', mode === 'spiral' ? 'facet: spiral growth' : 'vicinal flank: step flow'],
          ['Patch', mode === 'spiral' ? `${f3(mi.Wnm, 0)} nm, height ×${18 * V.exag}` : `${f3(mi.Wnm, 0)} nm, 24 steps (height not to scale)`], [sp.facet ? 'Dome tilt here (facet itself is (0001))' : 'Local tilt to (0001)', `${f3(Math.atan(sp.tanTheta) * 180 / Math.PI, 2)}°`],
          ['Terrace width L', `${f3(sp.L * 1e9, 1)} nm`, mode === 'spiral' ? 'λ_sp = 19 r* (BCF spiral) at the facet supersaturation.' : 'L = h_BL / tan θ_loc, h_BL = 0.251 nm.'],
          ['Adatom diffusion length x_s', `${f3(sp.xs * 1e9, 1)} nm`, sp.L < 2 * sp.xs ? 'L < 2x_s: adatoms reach a step first; 2D nucleation suppressed.' : 'L > 2x_s: the terrace centre approaches the vapour σ; 2D islands possible.'],
          ['σ vapour / σ at terrace max', `${f3(sp.sigLoc, 3)} / ${f3(sp.smax, 3)}`],
          ['Critical island N*, r*', cnt ? `${f3(cnt.nstar, 0)} units, ${f3(cnt.rstar_nm, 1)} nm` : '—'], ['Barrier ΔG*/kT', cnt ? f3(cnt.dg_kT, 1) : '—'],
          ['2D rate J (4H/6H/3C)', ['4H', '6H', '3C'].map(a => f3(sp.rates[a], 1)).join(' / ') + ' m⁻²s⁻¹'],
          ...(ss ? [['Mean bunch', `${f3(ss.meanBunchBL, 1)} bilayers (${f3(ss.meanBunchNm, 2)} nm)`, '4H: two step types with different kinetics pair up into half-unit-cell (0.5 nm) steps; macrosteps need larger bunching.'], ['Terrace spread (CV)', f3(ss.cv, 2)]] : [['Spiral step height', '0.5 nm', 'A 1c TSD (1.0 nm) splits into two half-unit-cell arms; 0.5 nm trains are what AFM shows on C-facets (Kwansei 2021).']])]) : '<div class="small muted" style="margin-top:6px">Example surface: a 4° vicinal step train at 2230 °C. Run a recipe (or a steady state) and click the wafer on the Boule tab to see the point you pick.</div>');
    } else if (V.view === 'atoms') {
      const p = V.atomPr || {}, ip = V.islandP;
      body = `<div class="seg" id="aMode" style="margin-bottom:8px">${[['kmc', 'Step flow (KMC)'], ['island', '2D island'], ['poly', 'Polytypes']].map(([k, v]) => `<button data-m="${k}" class="${V.atomMode === k ? 'on' : ''}">${v}</button>`).join('')}</div>
        <div class="row small" style="margin-bottom:6px">face <div class="seg" id="aFace">${['C', 'Si'].map(f => `<button data-f="${f}" class="${faceOf() === f ? 'on' : ''}">${f}-face</button>`).join('')}</div>
        ${V.atomMode !== 'poly' ? `colour <select id="aCol"><option value="species" ${V.colorBy === 'species' ? 'selected' : ''}>species</option><option value="role" ${V.colorBy !== 'species' ? 'selected' : ''}>${V.atomMode === 'island' ? 'stacking' : 'height'}</option></select>` : ''}</div>`;
      if (V.atomMode === 'kmc') body += `<div id="liveStats">${liveHtml()}</div>`;
      else if (V.atomMode === 'island') body += `<div class="ctl"><div class="lab"><span>Δμ / kT (what-if)</span><b>${f3(ip ? ip.dmu : 0, 2)}</b></div><input type="range" id="aDmu" min="0" max="3" step="0.02" value="${ip ? ip.dmu : 0}"><div class="small muted">probe: ${f3(p.dmuS, 3)} kT at the terrace maximum · <a href="#" id="aDmuReset">reset to probe</a></div></div><div id="liveStats">${liveHtml()}</div>`;
      else { const P = V.polyInfo;
        body += `<div class="seg" id="aPoly" style="margin:6px 0">${Object.keys(SiCPoly.POLY).map(k => `<button data-p="${k}" class="${V.poly === k ? 'on' : ''}">${k}</button>`).join('')}</div>` +
          (P ? kv([['Stacking', P.seq.split('').join(' ')], ['Hexagonality', `${f3(100 * P.hexagonality, 0)} % (h sites)`], ['a, c', `${f3(P.a, 4)} Å, ${f3(P.c, 3)} Å`],
            ['Bilayer height', `${f3(P.d, 3)} Å`, 'One-bilayer step = c/n; 4H half-unit-cell step = 5.0 Å; unit-cell step = 10.05 Å.'], ['Si–C bond', '1.89 Å (3 tilted + 1 along c)'], ['About', P.note]]) : '');
      }
    }
    el.innerHTML = head + body; wirePanel();
    if (V.view === 'boule') { drawWafer(); const cv = $('#waferMap'); if (cv) cv.onclick = onWaferClick; }
  }
  function live() { const e = $('#liveStats'); if (e) e.innerHTML = liveHtml(); }
  function liveHtml() {
    const p = V.atomPr || {}, ip = V.islandP;
    if (V.atomMode === 'kmc') { const ks = V.kmcState && V.kmcState.stats;
        return kv([['Lattice', '4H ABCB, Si + C sublattices, true bond geometry', 'Krzyżewski & Załuska-Kotur scheme: NN Si–C bonds (3 tilted + 1 vertical), NNN same-species; hops to supported NNN sites.'],
          ['Probe T', `${f3(p.T - 273.15, 0)} °C`], ['Vapour C/Si at the probe', f3(p.CSi, 2)], ['Steps in the window', `${V.kmcNs || '—'} (terrace ≈ ${f3((V.kmcLx || 48) * Anm / (V.kmcNs || 4), 1)} nm)`, p.facet || p.L * 1e9 > 7.4 ? `The probe terrace is ${f3(p.L * 1e9, 0)} nm; the window caps at 7.4 nm (96 columns, 4 steps).` : 'Window width matches the probe terrace (4 steps = one 4H period).'],
          ['Grown bilayers', ks ? f3(ks.layers, 2) : '—'], ['Adatoms (lower/upper)', ks ? `${ks.adLo} / ${ks.adUp}` : '—'], ['Isolated adatoms on terraces (gold)', V.kmcAd != null ? V.kmcAd : '—'], ['Atoms shown', V.kmcCount || '—', 'Surface and step risers of the simulation cell, drawn 2 × 2 with periodic images (outline = one cell; across x the helical boundary drops the surface by the miscut). The flux is ~10⁸× the furnace\'s so steps move in seconds: read regimes, not times.']]);
    }
    if (V.atomMode === 'island') {
        const isl = V.island ? V.island.islands(4) : [], nf = isl.filter(x => x.reg).length, cnt = ip ? SiCIsland.cntIsland(ip.dmu, ip.T, ip.Eb) : null, cntf = ip ? SiCIsland.cntIsland(ip.dmu, ip.T, ip.Eb, ip.eps) : null;
        const ratio = cnt && cntf && isFinite(cntf.dg_kT) ? Math.exp(-(cntf.dg_kT - cnt.dg_kT)) : 0;
        return kv([['Islands ≥4 (correct / faulted)', `${isl.length - nf} / ${nf}`], ['Coverage', V.island ? V.island.coverage().map(v => f3(v, 3)).join(' + ') : '—'],
            ['CNT N*, ΔG*/kT', cnt ? `${f3(cnt.nstar, 0)}, ${f3(cnt.dg_kT, 1)}` : '—', 'Same E_b as the edge energy of the furnace model; the lattice gas reproduces the CNT trend.'],
            ['Faulted / correct nucleation (CNT)', f3(ratio, 3), 'Stacking-fault penalty Ω₂·Δσ = ' + f3(ip ? ip.eps * 1e3 : 0, 2) + ' meV per site: tiny next to kT, decisive only when ΔG* is large.'],
            ['Registry', 'correct = ABCB|A (4H), faulted = ABCB|C', 'Mint = 4H continuation; red = stacking fault, the seed of a 6H/3C/15R inclusion.']]);
    }
    return '';
  }
  function wirePanel() {
    $$('#bField button').forEach(b => b.onclick = () => { V.field = b.dataset.f; refresh(); });
    const cut = $('#bCut'); if (cut) cut.onchange = () => { V.cut = cut.checked; refresh(); };
    const ex = $('#bEx'); if (ex) ex.onchange = () => { V.exag = +ex.value; refresh(); };
    $$('#mMode button').forEach(b => b.onclick = () => { V.morphMode = b.dataset.m; refresh(); });
    $$('#aMode button').forEach(b => b.onclick = () => { V.atomMode = b.dataset.m; refresh(true); });
    $$('#aFace button').forEach(b => b.onclick = () => { V.face = b.dataset.f; refresh(true); });
    $$('#aPoly button').forEach(b => b.onclick = () => { V.poly = b.dataset.p; refresh(); });
    const ac = $('#aCol'); if (ac) ac.onchange = () => { V.colorBy = ac.value; V.kmcDirty = true; refresh(); };
    const dm = $('#aDmu'); if (dm) dm.onchange = () => { V.dmu = +dm.value; refresh(true); };
    const dr = $('#aDmuReset'); if (dr) dr.onclick = e => { e.preventDefault(); V.dmu = null; refresh(true); };
  }
  function refresh(reset) {
    if (V.view === 'boule') buildBoule(); else if (V.view === 'morphology') buildMorph(); else if (V.view === 'atoms') buildAtoms(reset);
    panel();
  }
  // ------------------------------------------------------------ public
  function setView(v) {
    V.view = v; const on = v !== 'furnace';
    ['#vBoule', '#vMorph', '#vAtoms'].forEach(id => { const e = $(id); if (e) e.style.display = id === { boule: '#vBoule', morphology: '#vMorph', atoms: '#vAtoms' }[v] ? 'block' : 'none'; });
    $('#stage').style.visibility = on ? 'hidden' : 'visible'; if (Play.scene) Play.scene.paused = on;
    $('#console').style.display = on ? 'none' : ''; $('#legend3d').style.display = on ? 'none' : ''; $('#viewPanel').style.display = on ? '' : 'none';
    if (V.kmc) V.kmc.postMessage({ type: 'run', on: v === 'atoms' && V.atomMode === 'kmc', speed: 30000 });
    if (on) { const sc = V.scenes[{ boule: 'vBoule', morphology: 'vMorph', atoms: 'vAtoms' }[v]]; if (sc) setTimeout(() => sc.resize(), 0); refresh(true); }
  }
  function setTime(t) { V.t = t; if (V.view !== 'furnace') { if (V.view === 'atoms' && V.atomMode !== 'poly') { const st = state(); if (st) { V.atomPr = st.probe; if (V.atomMode === 'kmc') startKmc(st.probe); else islandSetup(st.probe, false); } panel(); } else refresh(); } }
  function onResult() { V.histKey = null; V.t = null; if (V.view !== 'furnace' && V.view !== 'furnace-hidden') refresh(true); }
  let liveT = 0;
  function onLive() {            // a new front profile arrived during a run: follow it (throttled; KMC keeps running)
    const now = performance.now(); if (now - liveT < 900) return; liveT = now; V.t = null;
    if (V.view === 'boule' || V.view === 'morphology') refresh(false);
    else if (V.view === 'atoms') { const st = state(); if (st && V.atomMode !== 'poly') { V.atomPr = st.probe; if (V.atomMode === 'kmc') startKmc(st.probe); else islandSetup(st.probe, false); } panel(); }
  }
  return { setView, setTime, onResult, onLive, refresh, state, get view() { return V.view; }, V };
})();
