// SiC Growth Studio 7 — live 3D cutaway of any furnace (three.js r147 + UnrealBloom).
// Built from the region grid of the furnace spec: revolved skins where solids meet gas or the outside,
// section planes painted from the temperature field, a lathe-grown boule, a pulsing coil and vapour
// particles that follow the computed partial-pressure gradients of Si, Si2C and SiC2.
(function (root) {
'use strict';
const THREE = root.THREE;
const CUT0 = 0, CUT1 = 1.5 * Math.PI, NTH = 56;          // visible 270°, cut wedge faces the camera
const MATC = { gas: null, ambient: null, graphite: '#525a64', porous_graphite: '#6e7680', graphite_felt: '#8d7f5c', rigid_felt: '#7c6f4e',
  sic_powder: '#7f9b5a', sic_crystal: '#2fd6a0', sic_poly: '#b5c24a', tac: '#b8955a', quartz: '#9fd6ea', coil: '#c8773a', cold: '#8a9299' };
const CHAR = [0.055, 0.055, 0.06], DENSE = [0.80, 0.86, 0.72], PLATE_C = [0.24, 0.26, 0.28];
const mix = (a, b, t) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t];
// source bed: graphitized carbon residue darkens the powder to charcoal, recrystallized (densified) SiC turns pale;
// in the porous plate, SiC that condensed in the pores turns the graphite green
function bedRGB(base, b, q) {
  const g = b.graphitized[q], d = b.dSiC[q];
  if (b.plate[q]) return mix(PLATE_C, hexRGB('#7f9b5a'), Math.max(0, Math.min(1, 1 - g)));
  let c = mix(base, CHAR, Math.min(1, Math.pow(g, 0.8)));
  if (d > 0) c = mix(c, DENSE, Math.min(0.75, 0.5 * d));
  return c;
}

function blackbody(T) {   // approximate sRGB of a black body (Tanner Helland fit), with an intensity ramp from ~900 K
  const t = T / 100; let r, g, b;
  r = t <= 66 ? 255 : 329.7 * Math.pow(t - 60, -0.1332);
  g = t <= 66 ? 99.47 * Math.log(t) - 161.12 : 288.12 * Math.pow(t - 60, -0.0755);
  b = t >= 66 ? 255 : (t <= 19 ? 0 : 138.52 * Math.log(t - 10) - 305.04);
  const k = Math.max(0, Math.min(1, (T - 1000) / 1700)), I = 0.85 * Math.pow(k, 1.6);
  return [Math.max(0, Math.min(255, r)) / 255 * I, Math.max(0, Math.min(255, g)) / 255 * I, Math.max(0, Math.min(255, b)) / 255 * I];
}
function hexRGB(h) { const n = parseInt(h.slice(1), 16); return [(n >> 16) / 255, ((n >> 8) & 255) / 255, (n & 255) / 255]; }

function create(container) {
  const W = () => container.clientWidth, H = () => container.clientHeight;
  const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: false, powerPreference: 'high-performance', preserveDrawingBuffer: true });
  renderer.setPixelRatio(Math.min(2, window.devicePixelRatio || 1));
  renderer.setSize(W(), H());
  renderer.outputEncoding = THREE.sRGBEncoding;
  renderer.toneMapping = THREE.ACESFilmicToneMapping; renderer.toneMappingExposure = 0.92;
  container.appendChild(renderer.domElement);
  const scene = new THREE.Scene();
  scene.background = new THREE.Color('#06080c');
  scene.fog = new THREE.FogExp2('#06080c', 0.045);
  const camera = new THREE.PerspectiveCamera(36, W() / H(), 0.05, 200);
  const controls = new THREE.OrbitControls(camera, renderer.domElement);
  controls.enableDamping = true; controls.dampingFactor = 0.08; controls.autoRotate = true; controls.autoRotateSpeed = 0.35;
  controls.minDistance = 2; controls.maxDistance = 30; controls.maxPolarAngle = Math.PI * 0.62;
  controls.addEventListener('start', () => { controls.autoRotate = false; clearTimeout(api._rot); });
  controls.addEventListener('end', () => { clearTimeout(api._rot); api._rot = setTimeout(() => { controls.autoRotate = true; }, 9000); });
  scene.add(new THREE.HemisphereLight('#8fb0ff', '#120c08', 0.32));
  const key = new THREE.DirectionalLight('#ffffff', 0.9); key.position.set(6, 9, 7); scene.add(key);
  const rim = new THREE.DirectionalLight('#5aa9ff', 0.5); rim.position.set(-8, 4, -6); scene.add(rim);
  const glowLight = new THREE.PointLight('#ff8a3c', 0, 9, 2); scene.add(glowLight);
  // floor: dark disc with a faint ring grid
  const floor = new THREE.Mesh(new THREE.CircleGeometry(14, 96), new THREE.MeshStandardMaterial({ color: '#05070b', roughness: 1, metalness: 0 }));
  floor.rotation.x = -Math.PI / 2; scene.add(floor);
  const rings = new THREE.Group(); for (let k = 1; k <= 9; k++) { const g = new THREE.RingGeometry(k * 1.2 - 0.004, k * 1.2 + 0.004, 160); const m = new THREE.Mesh(g, new THREE.MeshBasicMaterial({ color: '#16202c', transparent: true, opacity: 0.8 })); m.rotation.x = -Math.PI / 2; m.position.y = 0.002; rings.add(m); } scene.add(rings);

  const composer = new THREE.EffectComposer(renderer);
  composer.addPass(new THREE.RenderPass(scene, camera));
  const bloom = new THREE.UnrealBloomPass(new THREE.Vector2(W(), H()), 0.62, 0.45, 0.8);
  composer.addPass(bloom);

  const group = new THREE.Group(); scene.add(group);
  let bedIdx = null, polySet = null, polyMesh = null, plateMesh = null;
  let G = null, S = 1, z0 = 0, skin = null, skinCells = null, coilMesh = null, cut = [], cutTex = null, cutCanvas = null, boule = null, seedCols = [], zSeed = {}, cav = null, particles = null, pdata = null, flow = null;
  let powerFrac = 0, frame = null, t0 = performance.now();

  const X = (r, th) => r * S * Math.cos(th), Zs = (r, th) => r * S * Math.sin(th), Y = z => (z - z0) * S;

  function revolveStrip(list, r0, za, r1, zb, nx, ny, cellK) {   // one generator segment revolved over the visible angle
    for (let k = 0; k <= NTH; k++) {
      const th = CUT0 + (CUT1 - CUT0) * k / NTH, c = Math.cos(th), s = Math.sin(th);
      list.pos.push(X(r0, th), Y(za), Zs(r0, th), X(r1, th), Y(zb), Zs(r1, th));
      list.nrm.push(nx * c, ny, nx * s, nx * c, ny, nx * s);
      list.cell.push(cellK, cellK);
    }
    const base = list.vcount; list.vcount += 2 * (NTH + 1);
    for (let k = 0; k < NTH; k++) { const a = base + 2 * k; list.idx.push(a, a + 1, a + 2, a + 1, a + 3, a + 2); }
  }
  function buildSkin(geo) {
    const { NR, NZ, rf_mm: rf, zf_mm: zf } = geo, mats = geo.materials, mi = geo.material_index;
    const m = k => mats[mi[k]], open = k => { const x = m(k); return x === 'ambient' || x === 'gas'; }, solid = k => !open(k) && m(k) !== 'coil';
    const L0 = { pos: [], nrm: [], cell: [], idx: [], vcount: 0 }, Q = { pos: [], nrm: [], cell: [], idx: [], vcount: 0 }, C = { pos: [], nrm: [], cell: [], idx: [], vcount: 0 };
    const pick = cellK => m(cellK) === 'quartz' ? Q : L0;
    const L = { push: null };
    for (let j = 0; j < NZ; j++) for (let i = 0; i < NR; i++) {
      const k = j * NR + i;
      if (i + 1 < NR) { const a = k, b = k + 1;   // vertical face at rf[i+1]
        if (solid(a) && open(b)) revolveStrip(pick(a), rf[i + 1], zf[j], rf[i + 1], zf[j + 1], 1, 0, a);
        else if (open(a) && solid(b)) revolveStrip(pick(b), rf[i + 1], zf[j + 1], rf[i + 1], zf[j], -1, 0, b);
        if ((m(a) === 'coil') !== (m(b) === 'coil')) { const cc = m(a) === 'coil' ? a : b, nx = m(a) === 'coil' ? 1 : -1; revolveStrip(C, rf[i + 1], nx > 0 ? zf[j] : zf[j + 1], rf[i + 1], nx > 0 ? zf[j + 1] : zf[j], nx, 0, cc); } }
      if (j + 1 < NZ) { const a = k, b = k + NR;  // horizontal face at zf[j+1]
        if (solid(a) && open(b)) revolveStrip(pick(a), rf[i + 1], zf[j + 1], rf[i], zf[j + 1], 0, 1, a);
        else if (open(a) && solid(b)) revolveStrip(pick(b), rf[i], zf[j + 1], rf[i + 1], zf[j + 1], 0, -1, b);
        if ((m(a) === 'coil') !== (m(b) === 'coil')) { const cc = m(a) === 'coil' ? a : b, up = m(a) === 'coil'; revolveStrip(C, up ? rf[i + 1] : rf[i], zf[j + 1], up ? rf[i] : rf[i + 1], zf[j + 1], 0, up ? 1 : -1, cc); } }
    }
    const mk = (Ls, material) => {
      const g = new THREE.BufferGeometry();
      g.setAttribute('position', new THREE.Float32BufferAttribute(Ls.pos, 3));
      g.setAttribute('normal', new THREE.Float32BufferAttribute(Ls.nrm, 3));
      const col = new Float32Array(Ls.vcount * 3), glow = new Float32Array(Ls.vcount * 3);
      for (let v = 0; v < Ls.vcount; v++) { const c = MATC[m(Ls.cell[v])] || '#555555', rgb = hexRGB(c); col.set(rgb, 3 * v); }
      g.setAttribute('color', new THREE.BufferAttribute(col, 3)); g.setAttribute('glow', new THREE.BufferAttribute(glow, 3));
      g.setIndex(Ls.idx);
      const mesh = new THREE.Mesh(g, material); mesh.userData.cell = Int32Array.from(Ls.cell); mesh.userData.base = Float32Array.from(col); return mesh;
    };
    const skinMat = new THREE.MeshStandardMaterial({ vertexColors: true, roughness: 0.78, metalness: 0.05, side: THREE.DoubleSide });
    skinMat.onBeforeCompile = sh => {
      sh.vertexShader = sh.vertexShader.replace('#include <common>', '#include <common>\nattribute vec3 glow;\nvarying vec3 vGlow;').replace('#include <begin_vertex>', '#include <begin_vertex>\nvGlow = glow;');
      sh.fragmentShader = sh.fragmentShader.replace('#include <common>', '#include <common>\nvarying vec3 vGlow;').replace('#include <emissivemap_fragment>', '#include <emissivemap_fragment>\ntotalEmissiveRadiance += vGlow;');
    };
    const coilMat = new THREE.MeshStandardMaterial({ color: '#c07a45', roughness: 0.32, metalness: 0.55, emissive: '#ff5a10', emissiveIntensity: 0, side: THREE.DoubleSide });
    const glassMat = new THREE.MeshPhysicalMaterial({ color: '#bfe8ff', roughness: 0.05, metalness: 0, transparent: true, opacity: 0.16, side: THREE.DoubleSide, depthWrite: false, clearcoat: 1 });
    const glass = Q.vcount ? mk(Q, glassMat) : null; if (glass) glass.renderOrder = 3;
    return { skin: mk(L0, skinMat), coil: C.vcount ? mk(C, coilMat) : null, glass };
  }
  function buildCut(geo) {
    const { NR, NZ, rf_mm: rf, zf_mm: zf } = geo, Rm = rf[NR], Hm = zf[NZ] - zf[0];
    cutCanvas = document.createElement('canvas'); cutCanvas.width = 512; cutCanvas.height = Math.min(2048, Math.round(512 * Hm / Rm));
    cutTex = new THREE.CanvasTexture(cutCanvas); cutTex.encoding = THREE.sRGBEncoding; cutTex.anisotropy = 4;
    const mat = new THREE.MeshBasicMaterial({ map: cutTex, transparent: true, side: THREE.DoubleSide, depthWrite: true, alphaTest: 0.03, toneMapped: false });
    cut = [CUT0, CUT1].map((th, q) => {
      const g = new THREE.PlaneGeometry(1, 1); const p = g.attributes.position, uv = g.attributes.uv;
      for (let v = 0; v < 4; v++) { const u = uv.getX(v), w = uv.getY(v), r = u * Rm, z = zf[0] + w * Hm; p.setXYZ(v, X(r, th), Y(z), Zs(r, th)); }
      p.needsUpdate = true; g.computeVertexNormals(); const mesh = new THREE.Mesh(g, mat); mesh.renderOrder = 2; return mesh;
    });
  }
  function paintCut() {
    if (!G || !cutCanvas) return;
    const ctx = cutCanvas.getContext('2d'), Wc = cutCanvas.width, Hc = cutCanvas.height, { NR, NZ, rf_mm: rf, zf_mm: zf } = G, Rm = rf[NR], z00 = zf[0], Hm = zf[NZ] - zf[0];
    ctx.clearRect(0, 0, Wc, Hc);
    const mats = G.materials, mi = G.material_index, T = frame && frame.T_K, th = frame && frame.boule_mm;
    for (let j = 0; j < NZ; j++) for (let i = 0; i < NR; i++) {
      const k = j * NR + i; let mname = mats[mi[k]];
      if (th && zSeed[i] !== undefined && G.role && G.role[k] === 'growth_cavity') { const zc = (zf[j] + zf[j + 1]) / 2; if (zc > zSeed[i] - th[i] && zc < zSeed[i]) mname = 'sic_crystal'; }
      if (polySet && polySet.has(k)) mname = 'sic_poly';
      const bq = bedIdx ? bedIdx.get(k) : undefined; if (bq !== undefined && frame.bed.plate[bq]) mname = 'porous_graphite';
      if (mname === 'ambient') continue;
      let rgb, a = 1;
      if (mname === 'gas') { rgb = [0.03, 0.045, 0.07]; a = G.role && G.role[k] === 'growth_cavity' ? 0.10 : 0.35; }
      else { rgb = hexRGB(MATC[mname] || '#555555'); if (mname === 'coil') rgb = [0.75, 0.42, 0.2]; }
      if (bq !== undefined) rgb = bedRGB(rgb, frame.bed, bq);
      if (T && T[k] > 0 && mname !== 'gas') { const bb = blackbody(T[k]), w = mname === 'quartz' ? 0.25 : bq !== undefined ? 0.62 * (1 - 0.8 * frame.bed.graphitized[bq]) : 0.62; rgb = [Math.min(1, rgb[0] * 0.7 + bb[0] * w), Math.min(1, rgb[1] * 0.7 + bb[1] * w), Math.min(1, rgb[2] * 0.7 + bb[2] * w)]; }
      if (mname === 'quartz') a = 0.35;
      if (mname === 'sic_crystal') { rgb = [Math.min(1, rgb[0] * 0.5 + 0.12), Math.min(1, rgb[1] * 0.7 + 0.45), Math.min(1, rgb[2] * 0.7 + 0.35)]; }
      ctx.fillStyle = `rgba(${Math.round(rgb[0] * 255)},${Math.round(rgb[1] * 255)},${Math.round(rgb[2] * 255)},${a})`;
      const x0 = Math.round(rf[i] / Rm * Wc), x1 = Math.round(rf[i + 1] / Rm * Wc), y0 = Math.round(Hc - (zf[j + 1] - z00) / Hm * Hc), y1 = Math.round(Hc - (zf[j] - z00) / Hm * Hc);
      if (x1 > x0 && y1 > y0) ctx.fillRect(x0, y0, x1 - x0, y1 - y0);
    }
    // polycrystal films still thinner than a cell: drawn at their true thickness (≥ 1 px) on the gas side
    if (frame && frame.poly) { ctx.fillStyle = 'rgba(205,220,90,0.95)';
      for (const [j2, i2, d, h] of frame.poly.faces) { const X0 = r => r / Rm * Wc, Y0 = z => Hc - (z - z00) / Hm * Hc;
        let x0, x1, y0, y1;
        if (d === 0) { x1 = X0(rf[i2]); x0 = X0(rf[i2] - h); y0 = Y0(zf[j2 + 1]); y1 = Y0(zf[j2]); }
        else if (d === 1) { x0 = X0(rf[i2 + 1]); x1 = X0(rf[i2 + 1] + h); y0 = Y0(zf[j2 + 1]); y1 = Y0(zf[j2]); }
        else if (d === 2) { x0 = X0(rf[i2]); x1 = X0(rf[i2 + 1]); y0 = Y0(zf[j2]); y1 = Y0(zf[j2] - h); }
        else { x0 = X0(rf[i2]); x1 = X0(rf[i2 + 1]); y1 = Y0(zf[j2 + 1]); y0 = Y0(zf[j2 + 1] + h); }
        const w = Math.max(1, x1 - x0), hh = Math.max(1, y1 - y0); ctx.fillRect(Math.min(x0, x1), Math.min(y0, y1), w, hh); } }
    // region outlines for definition
    ctx.strokeStyle = 'rgba(0,0,0,0.35)'; ctx.lineWidth = 1; ctx.beginPath();
    const reg = G.region;
    for (let j = 0; j < NZ; j++) for (let i = 0; i < NR; i++) { const k = j * NR + i;
      if (i + 1 < NR && reg[k] !== reg[k + 1]) { const x = rf[i + 1] / Rm * Wc; ctx.moveTo(x, Hc - (zf[j] - z00) / Hm * Hc); ctx.lineTo(x, Hc - (zf[j + 1] - z00) / Hm * Hc); }
      if (j + 1 < NZ && reg[k] !== reg[k + NR]) { const y = Hc - (zf[j + 1] - z00) / Hm * Hc; ctx.moveTo(rf[i] / Rm * Wc, y); ctx.lineTo(rf[i + 1] / Rm * Wc, y); } }
    ctx.stroke();
    cutTex.needsUpdate = true;
  }
  function updateGlow() {
    if (!skin) return; const T = frame && frame.T_K, cell = skin.userData.cell, glow = skin.geometry.attributes.glow.array;
    let hot = 0;
    for (let v = 0; v < cell.length; v++) { const t = T ? T[cell[v]] : 300, bb = blackbody(t || 300), q = bedIdx ? bedIdx.get(cell[v]) : undefined, w = q !== undefined ? 0.55 * (1 - 0.8 * frame.bed.graphitized[q]) : 0.55;
      glow[3 * v] = bb[0] * w; glow[3 * v + 1] = bb[1] * w; glow[3 * v + 2] = bb[2] * w; if (t > hot) hot = t; }
    skin.geometry.attributes.glow.needsUpdate = true;
    const bb = blackbody(hot || 300); glowLight.intensity = Math.min(3.5, (bb[0] + bb[1]) * 1.4); glowLight.color.setRGB(Math.min(1, bb[0] + 0.2), Math.min(1, bb[1] + 0.1), Math.min(1, bb[2] + 0.05));
  }
  function updateBed() {   // per frame: index the bed and poly cells, recolour the skin, rebuild crust and plate meshes
    bedIdx = null; polySet = null;
    if (frame && frame.bed && G) { bedIdx = new Map(); const b = frame.bed; for (let q = 0; q < b.j.length; q++) bedIdx.set(b.j[q] * G.NR + b.i[q], q); }
    if (frame && frame.poly && G) polySet = new Set(frame.poly.cells.map(([j, i]) => j * G.NR + i));
    if (skin) { const cell = skin.userData.cell, base = skin.userData.base, col = skin.geometry.attributes.color.array;
      for (let v = 0; v < cell.length; v++) { const q = bedIdx ? bedIdx.get(cell[v]) : undefined;
        if (q === undefined) { col[3 * v] = base[3 * v]; col[3 * v + 1] = base[3 * v + 1]; col[3 * v + 2] = base[3 * v + 2]; continue; }
        const c = bedRGB([base[3 * v], base[3 * v + 1], base[3 * v + 2]], frame.bed, q); col.set(c, 3 * v); }
      skin.geometry.attributes.color.needsUpdate = true; }
    for (const m of [polyMesh, plateMesh]) if (m) { group.remove(m); m.geometry.dispose(); }
    polyMesh = plateMesh = null;
    const { rf_mm: rf, zf_mm: zf, NR } = G || {};
    if (frame && frame.poly && G && (frame.poly.cells.length || frame.poly.faces.length)) {
      const L = { pos: [], nrm: [], cell: [], idx: [], vcount: 0 };
      for (const [j, i] of frame.poly.cells) {   // filled cells: revolve their four sides
        revolveStrip(L, rf[i + 1], zf[j], rf[i + 1], zf[j + 1], 1, 0, 0); revolveStrip(L, rf[i], zf[j + 1], rf[i], zf[j], -1, 0, 0);
        revolveStrip(L, rf[i + 1], zf[j + 1], rf[i], zf[j + 1], 0, 1, 0); revolveStrip(L, rf[i], zf[j], rf[i + 1], zf[j], 0, -1, 0); }
      for (const [j2, i2, d, h] of frame.poly.faces) {   // thin films: the deposit surface, displaced by its thickness
        if (d === 0) revolveStrip(L, rf[i2] - h, zf[j2 + 1], rf[i2] - h, zf[j2], -1, 0, 0);
        else if (d === 1) revolveStrip(L, rf[i2 + 1] + h, zf[j2], rf[i2 + 1] + h, zf[j2 + 1], 1, 0, 0);
        else if (d === 2) revolveStrip(L, rf[i2], zf[j2] - h, rf[i2 + 1], zf[j2] - h, 0, -1, 0);
        else revolveStrip(L, rf[i2 + 1], zf[j2 + 1] + h, rf[i2], zf[j2 + 1] + h, 0, 1, 0); }
      const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.Float32BufferAttribute(L.pos, 3)); g.setAttribute('normal', new THREE.Float32BufferAttribute(L.nrm, 3)); g.setIndex(L.idx);
      polyMesh = new THREE.Mesh(g, new THREE.MeshStandardMaterial({ color: '#b5c24a', emissive: '#3c4610', emissiveIntensity: 0.8, roughness: 0.55, metalness: 0.05, side: THREE.DoubleSide }));
      group.add(polyMesh);
    }
    if (bedIdx && G) { const b = frame.bed, L = { pos: [], nrm: [], cell: [], idx: [], vcount: 0 }, cols = [];
      for (let q = 0; q < b.j.length; q++) { if (!b.plate[q]) continue; const j = b.j[q], i = b.i[q], k = j * NR + i, c = bedRGB(null, b, q), n0 = L.vcount;
        revolveStrip(L, rf[i + 1], zf[j + 1], rf[i], zf[j + 1], 0, 1, k); revolveStrip(L, rf[i], zf[j], rf[i + 1], zf[j], 0, -1, k);
        if (i + 1 >= NR || !bedIdx.has(k + 1)) revolveStrip(L, rf[i + 1], zf[j], rf[i + 1], zf[j + 1], 1, 0, k);
        for (let v = n0; v < L.vcount; v++) cols.push(...c); }
      if (L.vcount) { const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.Float32BufferAttribute(L.pos, 3)); g.setAttribute('normal', new THREE.Float32BufferAttribute(L.nrm, 3)); g.setAttribute('color', new THREE.Float32BufferAttribute(cols, 3)); g.setIndex(L.idx);
        plateMesh = new THREE.Mesh(g, new THREE.MeshStandardMaterial({ vertexColors: true, roughness: 0.85, metalness: 0.05, side: THREE.DoubleSide, transparent: true, opacity: 0.88 })); group.add(plateMesh); }
    }
  }
  function buildBoule() {
    if (boule) { group.remove(boule); boule.geometry.dispose(); boule = null; }
    if (!G || !seedCols.length || !frame || !frame.boule_mm) return;
    const th = frame.boule_mm, rf = G.rf_mm, pts = [];
    const iMax = Math.max(...seedCols);
    if (Math.max(...seedCols.map(i => th[i])) < 0.02) return;
    pts.push([0, zSeed[seedCols[0]] - th[seedCols[0]]]);
    for (const i of seedCols) pts.push([(rf[i] + rf[i + 1]) / 2, zSeed[i] - th[i]]);
    pts.push([rf[iMax + 1], zSeed[iMax] - th[iMax] * 0.8]); pts.push([rf[iMax + 1], zSeed[iMax]]);
    const pos = [], idx = [];
    for (let a = 0; a < pts.length; a++) for (let k = 0; k <= NTH; k++) { const t = CUT0 + (CUT1 - CUT0) * k / NTH; pos.push(X(pts[a][0], t), Y(pts[a][1]), Zs(pts[a][0], t)); }
    for (let a = 0; a + 1 < pts.length; a++) for (let k = 0; k < NTH; k++) { const p0 = a * (NTH + 1) + k, p1 = p0 + NTH + 1; idx.push(p0, p1, p0 + 1, p1, p1 + 1, p0 + 1); }
    const g = new THREE.BufferGeometry(); g.setAttribute('position', new THREE.Float32BufferAttribute(pos, 3)); g.setIndex(idx); g.computeVertexNormals();
    boule = new THREE.Mesh(g, new THREE.MeshPhysicalMaterial({ color: '#33e0a6', emissive: '#0d6b4c', emissiveIntensity: 0.9, roughness: 0.18, metalness: 0.0, clearcoat: 1, clearcoatRoughness: 0.15, transparent: true, opacity: 0.93, side: THREE.DoubleSide }));
    group.add(boule);
  }
  // ---------------------------------------------------------------- vapour particles
  const NP = 1500, SPC = [new THREE.Color('#7a5cff'), new THREE.Color('#1fc8ff'), new THREE.Color('#ffb01f')];
  function buildParticles() {
    const g = new THREE.BufferGeometry(), pos = new Float32Array(NP * 3), col = new Float32Array(NP * 3), size = new Float32Array(NP);
    g.setAttribute('position', new THREE.BufferAttribute(pos, 3)); g.setAttribute('color', new THREE.BufferAttribute(col, 3)); g.setAttribute('size', new THREE.BufferAttribute(size, 1));
    const sprite = document.createElement('canvas'); sprite.width = sprite.height = 64; const sc = sprite.getContext('2d'), grd = sc.createRadialGradient(32, 32, 0, 32, 32, 32);
    grd.addColorStop(0, 'rgba(255,255,255,1)'); grd.addColorStop(0.25, 'rgba(255,255,255,0.65)'); grd.addColorStop(1, 'rgba(255,255,255,0)'); sc.fillStyle = grd; sc.fillRect(0, 0, 64, 64);
    const mat = new THREE.ShaderMaterial({ transparent: true, depthWrite: false, blending: THREE.AdditiveBlending, vertexColors: true,
      uniforms: { map: { value: new THREE.CanvasTexture(sprite) }, scale: { value: H() } },
      vertexShader: 'attribute float size; varying vec3 vC; void main(){ vC = color; vec4 mv = modelViewMatrix * vec4(position,1.0); gl_PointSize = size * (300.0 / -mv.z); gl_Position = projectionMatrix * mv; }',
      fragmentShader: 'uniform sampler2D map; varying vec3 vC; void main(){ vec4 t = texture2D(map, gl_PointCoord); gl_FragColor = vec4(vC * 1.25, t.a * 0.9); }' });
    particles = new THREE.Points(g, mat); particles.frustumCulled = false; group.add(particles);
    pdata = { r: new Float32Array(NP), z: new Float32Array(NP), th: new Float32Array(NP), sp: new Uint8Array(NP), life: new Float32Array(NP), alive: new Uint8Array(NP) };
  }
  function buildFlow() {   // per-species unit drift −∇p in each cavity cell, plus spawn cells next to the source
    flow = null; if (!G || !frame || !frame.p_Pa || !cav) return;
    const { NR, NZ, rf_mm: rf, zf_mm: zf } = G, P = frame.p_Pa, sp = ['Si', 'Si2C', 'SiC2'], v = sp.map(() => new Float32Array(2 * NR * NZ));
    let vmax = 1e-30;
    const rc = i => (rf[i] + rf[i + 1]) / 2, zc = j => (zf[j] + zf[j + 1]) / 2;
    sp.forEach((s, q) => { const p = P[s];
      for (let j = 0; j < NZ; j++) for (let i = 0; i < NR; i++) { const k = j * NR + i; if (!cav[k]) continue;
        const iw = i > 0 && cav[k - 1] ? i - 1 : i, ie = i < NR - 1 && cav[k + 1] ? i + 1 : i, js = j > 0 && cav[k - NR] ? j - 1 : j, jn = j < NZ - 1 && cav[k + NR] ? j + 1 : j;
        const gr = ie !== iw ? (p[j * NR + ie] - p[j * NR + iw]) / (rc(ie) - rc(iw)) : 0, gz = jn !== js ? (p[jn * NR + i] - p[js * NR + i]) / (zc(jn) - zc(js)) : 0;
        v[q][2 * k] = -gr; v[q][2 * k + 1] = -gz; vmax = Math.max(vmax, Math.hypot(gr, gz)); } });
    const spawn = []; for (let j = 0; j < NZ; j++) for (let i = 0; i < NR; i++) { const k = j * NR + i; if (cav[k] && j > 0 && !cav[k - NR] && G.role[k - NR] === 'source') spawn.push(k); }
    if (!spawn.length) for (let k = 0; k < NR * NZ; k++) if (cav[k]) spawn.push(k);
    let zlo = Infinity, zhi = -Infinity; for (let k = 0; k < NR * NZ; k++) if (cav[k]) { const j = (k / NR) | 0; zlo = Math.min(zlo, zf[j]); zhi = Math.max(zhi, zf[j + 1]); }
    flow = { v, vmax, spawn, gap: zhi - zlo };
  }
  function stepParticles(dt) {
    if (!particles) return; const pos = particles.geometry.attributes.position.array, col = particles.geometry.attributes.color.array, size = particles.geometry.attributes.size.array;
    const on = flow && api.vapourOn;
    for (let n = 0; n < NP; n++) {
      if (!pdata.alive[n]) { if (on && Math.random() < 0.04 * api.vapourRate) spawnP(n); else { size[n] = 0; continue; } }
      const { NR, NZ, rf_mm: rf, zf_mm: zf } = G, r = pdata.r[n], z = pdata.z[n];
      const i = Math.min(NR - 1, Math.max(0, bs(rf, r))), j = Math.min(NZ - 1, Math.max(0, bs(zf, z))), k = j * NR + i;
      if (!on || !cav[k] || pdata.life[n] <= 0) { pdata.alive[n] = 0; size[n] = 0; continue; }
      const q = pdata.sp[n], vv = flow.v[q], gx = vv[2 * k], gz = vv[2 * k + 1], gm = Math.hypot(gx, gz) || 1e-30;
      const speed = flow.gap / 3.0 * (0.3 + 0.7 * Math.sqrt(Math.min(1, gm / flow.vmax)));
      const jit = flow.gap * 0.06;
      pdata.r[n] = Math.max(0, r + (gx / gm * speed + (Math.random() - 0.5) * jit) * dt);
      pdata.z[n] = z + (gz / gm * speed + (Math.random() - 0.5) * jit * 0.6) * dt;
      pdata.life[n] -= dt;
      const th = pdata.th[n]; pos[3 * n] = X(pdata.r[n], th); pos[3 * n + 1] = Y(pdata.z[n]); pos[3 * n + 2] = Zs(pdata.r[n], th);
      const fade = Math.min(1, pdata.life[n] / 0.6, (5 - pdata.life[n]) / 0.4); size[n] = (q === 2 ? 0.07 : 0.058) * Math.max(0, fade);
      const c = SPC[q]; col[3 * n] = c.r; col[3 * n + 1] = c.g; col[3 * n + 2] = c.b;
    }
    particles.geometry.attributes.position.needsUpdate = true; particles.geometry.attributes.size.needsUpdate = true; particles.geometry.attributes.color.needsUpdate = true;
  }
  function spawnP(n) {
    const k = flow.spawn[(Math.random() * flow.spawn.length) | 0], { NR, rf_mm: rf, zf_mm: zf } = G, j = (k / NR) | 0, i = k - j * NR;
    pdata.r[n] = rf[i] + Math.random() * (rf[i + 1] - rf[i]); pdata.z[n] = zf[j] + Math.random() * (zf[j + 1] - zf[j]);
    pdata.th[n] = CUT0 + 0.04 + Math.random() * (CUT1 - CUT0 - 0.08); const u = Math.random(); pdata.sp[n] = u < 0.45 ? 0 : (u < 0.7 ? 1 : 2);
    pdata.life[n] = 5; pdata.alive[n] = 1;
  }
  function bs(a, v) { let lo = 0, hi = a.length - 1; while (hi - lo > 1) { const m = (lo + hi) >> 1; if (a[m] <= v) lo = m; else hi = m; } return lo; }

  // ---------------------------------------------------------------- public api
  const api = {
    vapourOn: false, vapourRate: 1,
    setGeometry(geo, roles) {
      group.clear(); G = geo; G.role = roles; const { NR, NZ, rf_mm: rf, zf_mm: zf } = geo;
      const H0 = zf[NZ] - zf[0]; S = 4.6 / Math.max(H0, rf[NR] * 1.2); z0 = zf[0] - 0.02 * H0;
      cav = new Uint8Array(NR * NZ); seedCols = []; zSeed = {};
      for (let k = 0; k < NR * NZ; k++) if (roles[k] === 'growth_cavity' && geo.materials[geo.material_index[k]] === 'gas') cav[k] = 1;
      for (let i = 0; i < NR; i++) for (let j = 0; j < NZ; j++) if (roles[j * NR + i] === 'seed') { seedCols.push(i); zSeed[i] = zf[j]; break; }
      const b = buildSkin(geo); skin = b.skin; coilMesh = b.coil; group.add(skin); if (coilMesh) group.add(coilMesh); if (b.glass) group.add(b.glass);
      buildCut(geo); cut.forEach(m => group.add(m)); buildParticles();
      paintCut(); updateGlow();
      const hy = Y(zf[NZ]) * 0.5, R = rf[NR] * S;
      controls.target.set(0, hy * 0.95, 0);
      const d = Math.max(H0 * S, R * 2) * 2.15; camera.position.set(d * Math.cos(1.75 * Math.PI) * 0.92, hy + d * 0.32, d * Math.sin(1.75 * Math.PI) * 0.92);
      controls.update();
    },
    setFrame(f, opts = {}) { frame = f; updateBed(); paintCut(); updateGlow(); buildBoule(); buildFlow(); if (opts.power != null) powerFrac = opts.power; },
    setPower(fr) { powerFrac = Math.max(0, Math.min(1, fr)); },
    resize() { renderer.setSize(W(), H()); composer.setSize(W(), H()); camera.aspect = W() / H(); camera.updateProjectionMatrix(); if (particles) particles.material.uniforms.scale.value = H(); },
    snapshot() { return renderer.domElement.toDataURL('image/png'); },
    renderer, camera, controls,
  };
  let last = performance.now();
  function loop(now) {
    const dt = Math.min(0.05, (now - last) / 1000); last = now;
    controls.update();
    if (coilMesh) coilMesh.material.emissiveIntensity = powerFrac * (0.5 + 0.5 * Math.sin((now - t0) / 1000 * 6.0)) * 0.55;
    if (!api.paused) { stepParticles(dt); composer.render(); }
    requestAnimationFrame(loop);
  }
  requestAnimationFrame(loop);
  window.addEventListener('resize', () => api.resize());
  return api;
}
root.SiCScene3D = { create, blackbody };
})(typeof self !== 'undefined' ? self : this);
