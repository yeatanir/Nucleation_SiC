// SiC Growth Studio 6 — user interface. Physics lives in engine/*.js (browser) or sic_pvt.reactor (Python server).
(function () {
'use strict';
const $ = s => document.querySelector(s), $$ = s => [...document.querySelectorAll(s)];
const GE = window.SiCGeom, PH = window.SiCPhys, FU = window.SiCFurnace, EN = window.SiCEngine;
const MAT = PH.MATERIALS, MAT_KEYS = Object.keys(MAT);
const fmt = (v, d = 1) => v == null || !isFinite(v) ? '—' : (+v).toFixed(d);
const fmtE = v => v == null || !isFinite(v) ? '—' : (v === 0 ? '0' : (Math.abs(v) < 1e-2 || Math.abs(v) >= 1e4 ? v.toExponential(1) : v.toPrecision(3)));
const clone = o => JSON.parse(JSON.stringify(o));
const S = { furnaces: [], cur: null, geo: null, sel: null, steady: null, result: null, engine: 'browser', busy: false, geoMode: 'material', fldMode: 'T' };

// ------------------------------------------------------------------ engine plumbing (worker, main thread, or Python)
let worker = null, jobId = 0; const jobs = new Map();
try {
  const src = document.getElementById('engine-src').textContent + `
self.onmessage = e => { const m = e.data; try {
  if (m.cmd === 'steady') postMessage({ id: m.id, type: 'done', res: SiCEngine.steadyCase(m.spec, m.T, m.P) });
  else if (m.cmd === 'run') { let last = 0, lastProf = null; const res = SiCEngine.runCase(m.spec, m.opts || {}, (f, row, snap, prof) => { const now = Date.now(); const newProf = prof && prof !== lastProf; if (snap || newProf || now - last > 120 || f >= 1) { last = now; if (newProf) lastProf = prof; postMessage({ id: m.id, type: 'progress', f, row, snap: snap || null, prof: newProf ? prof : null }); } }); postMessage({ id: m.id, type: 'done', res }); }
} catch (err) { postMessage({ id: m.id, type: 'error', error: String(err && err.stack || err) }); } };`;
  worker = new Worker(URL.createObjectURL(new Blob([src], { type: 'text/javascript' })));
  worker.onmessage = e => { const m = e.data, j = jobs.get(m.id); if (!j) return; if (m.type === 'progress') j.progress && j.progress(m.f, m.row, m.snap, m.prof); else { jobs.delete(m.id); m.type === 'done' ? j.resolve(m.res) : j.reject(new Error(m.error)); } };
  worker.onerror = () => { worker = null; };
} catch (e) { worker = null; }
function callBrowser(cmd, payload, progress) {
  if (worker) return new Promise((resolve, reject) => { const id = ++jobId; jobs.set(id, { resolve, reject, progress }); worker.postMessage(Object.assign({ cmd, id }, payload)); });
  return new Promise((resolve, reject) => setTimeout(() => { try { resolve(cmd === 'steady' ? EN.steadyCase(payload.spec, payload.T, payload.P) : EN.runCase(payload.spec, payload.opts || {}, progress)); } catch (e) { reject(e); } }, 30));
}
async function callPython(path, body) { const r = await fetch(path, { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body) }); const j = await r.json(); if (!r.ok || j.error) throw new Error(j.error || r.statusText); return j; }
async function steadyCall(spec, T, P) { return normalize(S.engine === 'python' ? await callPython('/api/steady', { spec, T_set_C: T, pressure_pa: P }) : await callBrowser('steady', { spec, T, P })); }
async function runCall(spec, opts, progress) {
  if (S.engine !== 'python') return normalize(await callBrowser('run', { spec, opts }, progress));
  const { job } = await callPython('/api/run', { spec, options: opts });
  for (;;) { await new Promise(r => setTimeout(r, 700)); const j = await (await fetch('/api/job/' + job)).json(); progress && progress(j.progress, j.last || {}); if (j.done) { if (j.error) throw new Error(j.error); const res = normalize(j.result); res.engine = 'python'; return res; } }
}
const flat = a => Array.isArray(a) && Array.isArray(a[0]) ? a.flat() : a;
function normalize(res) {
  if (!res) return res; const g = res.geometry;
  if (g) { g.NR = g.rf_mm.length - 1; g.NZ = g.zf_mm.length - 1; g.material_index = flat(g.material_index); g.region = flat(g.region); }
  const fixSnap = s => { if (!s) return; s.T_K = flat(s.T_K); s.Q_W_m3 = flat(s.Q_W_m3); if (s.p_Pa) for (const k in s.p_Pa) s.p_Pa[k] = flat(s.p_Pa[k]); };
  if (Array.isArray(res.fields)) res.fields.forEach(fixSnap); else if (res.fields) fixSnap(res.fields);
  if (res.front && res.front.faces) res.front = res.front.faces;
  return res;
}
async function detectPython() {
  if (!/^https?:/.test(location.protocol)) return;
  try { const ctl = new AbortController(); setTimeout(() => ctl.abort(), 1500); const r = await fetch('/api/info', { signal: ctl.signal }); if (!r.ok) return; const j = await r.json(); if (j.engine === 'python') { S.engine = 'python'; S.pyInfo = j; } } catch (e) { /* no server */ }
  renderEngineChip();
}
function renderEngineChip() { const c = $('#engineChip'); c.classList.toggle('on', S.engine === 'python'); c.querySelector('span').textContent = S.engine === 'python' ? 'Engine: Python (local server)' : 'Engine: browser'; c.title = S.engine === 'python' ? 'Runs go to sic_pvt.reactor on your machine' : 'Runs in this page (same algorithms as the Python package). Start `sic-pvt studio` to use Python.'; }

// ------------------------------------------------------------------ furnaces
function loadExamples() {
  let ex = []; try { ex = JSON.parse($('#examples').textContent); } catch (e) { ex = []; }
  S.furnaces = ex.map(e => ({ name: e.spec.name, spec: e.spec, log: e.log || null, source: e.source || 'example' }));
  renderFurnaceSel();
  if (S.furnaces.length) selectFurnace(0);
}
function renderFurnaceSel() { $('#furnaceSel').innerHTML = S.furnaces.map((f, k) => `<option value="${k}">${esc(f.name)}</option>`).join(''); if (S.cur) $('#furnaceSel').value = S.furnaces.indexOf(S.cur); }
const esc = s => String(s).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' })[c]);
function selectFurnace(k) {
  S.cur = S.furnaces[k]; $('#furnaceSel').value = k; S.sel = null; S.steady = null; S.result = S.cur.result || null; S.grid = null;
  if (S.cur.spec.recipe && S.cur.spec.recipe.Tset) { $('#st_T').value = S.cur.spec.recipe.Tset; $('#st_P').value = S.cur.spec.recipe.Pgrow ?? 267; }
  regrid(); renderSettings(); renderRecipe(); renderAll(); Play.onFurnace();
}
function regrid() { try { S.grid = GE.regionGridFor(S.cur.spec); S.gridErr = null; } catch (e) { S.grid = null; S.gridErr = e.message; } resolveCur(); }
function resolveCur() { S.geo = S.grid ? GE.resolve(S.cur.spec, MAT, S.grid) : null; }
function specChanged(kind) { S.steady = null; if (kind === 'grid') regrid(); else resolveCur(); S.cur.dirty = true; renderFurnacePage(); Play.onFurnace(true); }

// ------------------------------------------------------------------ geometry canvas
function fitCanvas(cv) { const dpr = window.devicePixelRatio || 1, w = cv.clientWidth, h = +cv.getAttribute('height'); if (cv.width !== Math.round(w * dpr) || cv.height !== Math.round(h * dpr)) { cv.width = Math.round(w * dpr); cv.height = Math.round(h * dpr); cv.style.height = h + 'px'; } const ctx = cv.getContext('2d'); ctx.setTransform(dpr, 0, 0, dpr, 0, 0); return { ctx, w, h }; }
function mapper(g, w, h, pad = 28, mirror = 0.35) {
  const r0 = 0, r1 = g.rf[g.NR], z0 = g.zf[0], z1 = g.zf[g.NZ], spanR = (r1 - r0) * (1 + mirror);
  const s = Math.min((w - 2 * pad) / spanR, (h - 2 * pad) / (z1 - z0)), ox = pad + (w - 2 * pad - spanR * s) / 2 + (r1 - r0) * mirror * s, oy = h - pad - (h - 2 * pad - (z1 - z0) * s) / 2;
  return { s, X: r => ox + r * s, Y: z => oy - (z - z0) * s, R: x => (x - ox) / s, Z: y => z0 + (oy - y) / s, ox, mirror };
}
const lerp = (a, b, t) => a + (b - a) * t;
const CMAPS = {
  heat: [[0, [20, 16, 40]], [0.25, [86, 26, 104]], [0.5, [187, 55, 84]], [0.75, [246, 136, 42]], [1, [252, 238, 160]]],
  vap: [[0, [247, 251, 255]], [0.5, [107, 174, 214]], [1, [8, 48, 107]]],
  div: [[0, [49, 54, 149]], [0.5, [247, 247, 247]], [1, [165, 0, 38]]],
};
function cmap(name, t) { const st = CMAPS[name]; t = Math.min(1, Math.max(0, t)); let k = 0; while (k < st.length - 2 && t > st[k + 1][0]) k++; const [ta, ca] = st[k], [tb, cb] = st[k + 1], u = (t - ta) / (tb - ta); return `rgb(${Math.round(lerp(ca[0], cb[0], u))},${Math.round(lerp(ca[1], cb[1], u))},${Math.round(lerp(ca[2], cb[2], u))})`; }
function mixWhite(col, a) {   // blend toward the dark panel colour (name kept from Studio 6)
  let r, g, b; if (col[0] === '#') { const n = parseInt(col.slice(1), 16); r = n >> 16; g = (n >> 8) & 255; b = n & 255; } else { [r, g, b] = col.match(/\d+/g).map(Number); }
  const bg = [17, 23, 32], m = (v, q) => Math.round(bg[q] + (v - bg[q]) * a); return `rgb(${m(r, 0)},${m(g, 1)},${m(b, 2)})`;
}
const THEME = { text: '#8d99a8', ink: '#e7edf5', grid: '#1b232e', frame: '#2a3542', gas: '#16202b', cavity: '#1a2a3a', axis: '#5d6876' };
function hexA(hex, a) { const n = parseInt(hex.slice(1), 16); return `rgba(${n >> 16},${(n >> 8) & 255},${n & 255},${a})`; }

function drawGeo(cv, opts) {
  const { ctx, w, h } = fitCanvas(cv), g = opts.grid; ctx.clearRect(0, 0, w, h);
  if (!g) { ctx.fillStyle = '#9aa0a6'; ctx.fillText(S.gridErr || 'no geometry', 20, 30); return null; }
  const M = mapper(g, w, h), { NR, NZ, rf, zf } = g;
  for (const side of [-1, 1]) {
    for (let j = 0; j < NZ; j++) for (let i = 0; i < NR; i++) {
      const k = j * NR + i; let col = opts.color(k); if (!col) continue; if (side < 0) col = mixWhite(col, 0.32);
      const xa = side > 0 ? M.X(rf[i]) : M.X(-rf[i + 1]), xb = side > 0 ? M.X(rf[i + 1]) : M.X(-rf[i]);
      if (side < 0 && -rf[i] < -(rf[NR] * M.mirror)) continue;
      ctx.fillStyle = col; ctx.fillRect(Math.floor(xa), Math.floor(M.Y(zf[j + 1])), Math.ceil(xb - xa) + 1, Math.ceil(M.Y(zf[j]) - M.Y(zf[j + 1])) + 1);
    }
  }
  // region outlines
  const reg = opts.region; ctx.strokeStyle = 'rgba(0,0,0,.55)'; ctx.lineWidth = 0.8; ctx.beginPath();
  for (let j = 0; j < NZ; j++) for (let i = 0; i < NR; i++) { const k = j * NR + i;
    if (i + 1 < NR && reg[k] !== reg[k + 1]) { ctx.moveTo(M.X(rf[i + 1]), M.Y(zf[j])); ctx.lineTo(M.X(rf[i + 1]), M.Y(zf[j + 1])); }
    if (j + 1 < NZ && reg[k] !== reg[k + NR]) { ctx.moveTo(M.X(rf[i]), M.Y(zf[j + 1])); ctx.lineTo(M.X(rf[i + 1]), M.Y(zf[j + 1])); } }
  ctx.stroke();
  if (opts.selected != null) { ctx.strokeStyle = '#1f6feb'; ctx.lineWidth = 2.2; ctx.beginPath();
    for (let j = 0; j < NZ; j++) for (let i = 0; i < NR; i++) { const k = j * NR + i; if (reg[k] !== opts.selected) continue;
      if (i + 1 >= NR || reg[k + 1] !== reg[k]) { ctx.moveTo(M.X(rf[i + 1]), M.Y(zf[j])); ctx.lineTo(M.X(rf[i + 1]), M.Y(zf[j + 1])); }
      if (i === 0 || reg[k - 1] !== reg[k]) { ctx.moveTo(M.X(rf[i]), M.Y(zf[j])); ctx.lineTo(M.X(rf[i]), M.Y(zf[j + 1])); }
      if (j + 1 >= NZ || reg[k + NR] !== reg[k]) { ctx.moveTo(M.X(rf[i]), M.Y(zf[j + 1])); ctx.lineTo(M.X(rf[i + 1]), M.Y(zf[j + 1])); }
      if (j === 0 || reg[k - NR] !== reg[k]) { ctx.moveTo(M.X(rf[i]), M.Y(zf[j])); ctx.lineTo(M.X(rf[i + 1]), M.Y(zf[j])); } }
    ctx.stroke(); }
  // axis and scale
  ctx.setLineDash([5, 4]); ctx.strokeStyle = THEME.axis; ctx.lineWidth = 1; ctx.beginPath(); ctx.moveTo(M.X(0), M.Y(zf[0]) + 6); ctx.lineTo(M.X(0), M.Y(zf[NZ]) - 6); ctx.stroke(); ctx.setLineDash([]);
  ctx.fillStyle = THEME.text; ctx.font = '11px "Inter Variable", Inter, system-ui'; const bar = niceStep((rf[NR]) / 3); ctx.fillRect(M.X(0), h - 14, bar * M.s, 2); ctx.fillText(`${bar} mm`, M.X(0) + bar * M.s + 6, h - 9);
  if (opts.marks) opts.marks(ctx, M);
  return M;
}
function niceStep(x) { const p = 10 ** Math.floor(Math.log10(x)); return [1, 2, 5, 10].map(k => k * p).find(v => v >= x) || p * 10; }
function cellAt(M, g, x, y) { const r = M.R(x), z = M.Z(y); if (r < 0 || r > g.rf[g.NR] || z < g.zf[0] || z > g.zf[g.NZ]) return null; const [j, i] = GE.cellOf(g, r, z); return { j, i, k: j * g.NR + i, r, z }; }

// ------------------------------------------------------------------ furnace page
let geoM = null;
function geoColor() {
  const g = S.grid, geo = S.geo, mode = S.geoMode, st = S.steady && S.steady.fields;
  if (mode !== 'material' && st) {
    const v = mode === 'T' ? st.T_K : st.Q_W_m3; let lo = Infinity, hi = -Infinity;
    for (let k = 0; k < v.length; k++) if (v[k] > 0) { lo = Math.min(lo, v[k]); hi = Math.max(hi, v[k]); }
    if (mode === 'Q') { const lv = v.map(x => x > 0 ? Math.log10(x) : NaN); lo = Math.max(...lv.filter(isFinite)) - 4; hi = Math.max(...lv.filter(isFinite)); return k => geo.material[k] === 'ambient' ? null : geo.material[k] === 'coil' ? MAT.coil.color : (lv[k] > lo ? cmap('heat', (lv[k] - lo) / (hi - lo)) : '#151c26'); }
    return k => v[k] > 0 ? cmap('heat', (v[k] - lo) / (hi - lo)) : (geo.material[k] === 'ambient' ? null : (geo.material[k] === 'gas' ? THEME.gas : MAT[geo.material[k]].color));
  }
  return k => { const m = geo.material[k], ro = geo.role[k]; if (m === 'ambient') return null; let col = MAT[m].color; if (m === 'gas') col = THEME.gas; if (ro === 'growth_cavity') col = THEME.cavity; return col; };
}
function renderGeo() {
  const cv = $('#geo');
  geoM = drawGeo(cv, { grid: S.grid, region: S.grid ? S.grid.region : null, color: S.geo ? geoColor() : () => null, selected: S.sel,
    marks: (ctx, M) => { const sp = S.cur.spec.pyrometers || {}; ctx.fillStyle = '#ff8a3c'; ctx.font = '11px "Inter Variable", Inter, system-ui';
      for (const [nm, p] of Object.entries(sp)) { const pt = p.point || p, x = M.X(pt[0]), y = M.Y(pt[1]); ctx.beginPath(); ctx.moveTo(x, y); ctx.lineTo(x + 6, y + (p.look === 'up' ? 9 : -9)); ctx.lineTo(x - 6, y + (p.look === 'up' ? 9 : -9)); ctx.fill(); ctx.fillText(`${nm} pyrometer`, x + 9, y + (p.look === 'up' ? 14 : -6)); } } });
  const used = S.geo ? [...new Set(S.geo.material)].filter(m => m !== 'ambient') : [];
  $('#geoLegend').innerHTML = used.filter(m => m !== 'gas').map(m => `<span><i style="background:${MAT[m].color}"></i>${MAT[m].label}</span>`).join('') + (S.geo ? `<span><i style="background:${THEME.gas}"></i>gas</span><span><i style="background:${THEME.cavity}"></i>growth cavity</span>` : '');
  $('#geoTitle').textContent = S.cur.name;
  $('#geoInfo').textContent = S.grid ? `${S.grid.NR} × ${S.grid.NZ} cells · ${S.grid.info.length - 1} regions` : '';
  $('#geoHint').textContent = S.geoMode === 'material' ? 'Click a region to edit it.' : (S.steady ? 'Steady-state field. Click a region to edit it.' : 'Solve a steady state first (right).');
}
function renderInspector() {
  const r = S.sel != null && S.grid ? S.grid.info.find(x => x.id === S.sel) : null, dis = !r || r.exterior;
  ['#regMat', '#regRole', '#regLabel'].forEach(s => $(s).disabled = dis);
  if (!r) { $('#regInfo').textContent = 'none selected'; $('#regLabel').value = ''; return; }
  const e = entryFor(r.id); $('#regInfo').textContent = `#${r.id} · ${fmt(r.area_mm2, 0)} mm² · point (${r.point[0].toFixed(1)}, ${r.point[1].toFixed(1)})`;
  $('#regMat').value = S.geo.regionMaterial.get(r.id) || 'graphite'; $('#regRole').value = S.geo.regionRole.get(r.id) || ''; $('#regLabel').value = e ? (e.label || '') : '';
}
function entryFor(rid) { return (S.cur.spec.regions || []).find(e => GE.regionAt(S.grid, e.point[0], e.point[1]) === rid); }
function editRegion(field, value) {
  const r = S.grid.info.find(x => x.id === S.sel); if (!r || r.exterior) return; S.cur.spec.regions = S.cur.spec.regions || [];
  let e = entryFor(r.id); if (!e) { e = { point: r.point, material: S.geo.regionMaterial.get(r.id) || 'graphite', role: '', label: '' }; S.cur.spec.regions.push(e); }
  e[field] = value; delete e.guess;
  if (field === 'role' && value === 'seed' && e.material === 'graphite') e.material = 'sic_crystal';
  if (field === 'role' && value === 'growth_cavity') e.material = 'gas';
  specChanged();
}
function renderProblems() {
  const el = $('#problems'), p = S.geo ? S.geo.problems.slice() : [S.gridErr || 'no geometry'];
  const guesses = (S.cur.spec.regions || []).filter(e => e.guess).length; if (guesses) p.push(`${guesses} region(s) still carry a guessed material (graphite); check them`);
  el.innerHTML = p.length ? p.map(x => `<div class="prob">${esc(x)}</div>`).join('') : `<div class="ok">Ready: seed, source, coil and growth cavity are defined.</div>`;
}
function renderRegionTable() {
  if (!S.grid) { $('#regTable').innerHTML = ''; return; }
  const rows = S.grid.info.filter(r => !r.exterior).map(r => { const m = S.geo.regionMaterial.get(r.id), ro = S.geo.regionRole.get(r.id) || '', e = entryFor(r.id);
    return `<tr data-id="${r.id}" class="${r.id === S.sel ? 'sel' : ''}"><td>#${r.id}</td><td><span class="sw" style="background:${MAT[m].color}"></span>${MAT[m].label}${e && e.guess ? ' <span class="muted">(guess)</span>' : ''}</td><td>${ro}</td><td class="num">${fmt(r.area_mm2, 0)}</td><td class="muted">${esc(e ? e.label || '' : '')}</td></tr>`; });
  $('#regTable').innerHTML = `<tr><th>id</th><th>material</th><th>role</th><th class="num">mm²</th><th>label</th></tr>` + rows.join('');
  $('#regCount').textContent = `${rows.length}`;
}
const SETTINGS = [['#s_freq', 'coil.frequency_hz', 1e-3], ['#s_pmax', 'coil.max_power_W', 1e-3], ['#s_eff', 'coil.efficiency', 1], ['#s_shift', 'coil.shift_mm', 1], ['#s_feltk', 'thermal.felt_k_scale', 1], ['#s_age', 'ageing.rate_per_h', 1], ['#s_offcut', 'process.offcut_deg', 1], ['#s_alpha', 'process.condensation_coefficient', 1], ['#s_wstick', 'process.wall_sticking', 1], ['#s_wperm', 'process.wall_permeance_m_s', 1], ['#s_hr', 'grid.max_cell_mm.0', 1], ['#s_hz', 'grid.max_cell_mm.1', 1]];
const DEFAULTS = { 'coil.frequency_hz': 1e4, 'coil.max_power_W': 49500, 'coil.efficiency': 0.58, 'coil.shift_mm': 0, 'thermal.felt_k_scale': 0.8, 'ageing.rate_per_h': 0.07, 'process.offcut_deg': 4, 'process.condensation_coefficient': 0.1, 'process.wall_sticking': 0.02, 'process.wall_permeance_m_s': 1e-3, 'grid.max_cell_mm.0': 3.6, 'grid.max_cell_mm.1': 4.2 };
function getPath(o, p) { return p.split('.').reduce((a, k) => a == null ? undefined : a[k], o); }
function setPath(o, p, v) { const ks = p.split('.'); let a = o; for (let i = 0; i < ks.length - 1; i++) { if (a[ks[i]] == null) a[ks[i]] = /^\d+$/.test(ks[i + 1]) ? [3.6, 4.2] : {}; a = a[ks[i]]; } a[ks[ks.length - 1]] = v; }
function renderSettings() { for (const [sel, p, sc] of SETTINGS) { const v = getPath(S.cur.spec, p) ?? DEFAULTS[p]; $(sel).value = +(v * sc).toPrecision(6); }
  const pr = S.cur.spec.process || {}; $('#s_surf').value = pr.surface_model || 'stoichiometric'; $('#s_wall').value = pr.wall_condition || 'reactive'; }
function renderFurnacePage() { renderGeo(); renderInspector(); renderProblems(); renderRegionTable(); renderSteadyOut(); }
function renderSteadyOut() {
  const r = S.steady, el = $('#steadyOut'); if (!r) { el.innerHTML = '<span class="muted">Solves heat transfer and vapour transport at a fixed setpoint: power, temperatures, σ_v and growth rate at the seed.</span>'; $('#steadyInfo').textContent = ''; return; }
  const f = r.front || [], f0 = f[0], f1 = f[f.length - 1], py = r.pyrometers || {};
  el.innerHTML = `<table class="tbl"><tr><td>Load / generator power</td><td class="num">${fmt(r.power_W / 1e3, 2)} / ${fmt(r.generator_W / 1e3, 2)} kW</td></tr>` +
    Object.entries(py).map(([k, v]) => `<tr><td>Pyrometer ${k} (reads)</td><td class="num">${fmt(v - 273.15)} °C</td></tr>`).join('') +
    (f0 ? `<tr><td>Seed centre: T · σ_v · rate</td><td class="num">${fmt(f0.T_K - 273.15)} °C · ${fmtE(f0.sigma_v)} · ${fmt(f0.rate_mm_h, 3)} mm/h</td></tr><tr><td>Seed edge: T · σ_v · rate</td><td class="num">${fmt(f1.T_K - 273.15)} °C · ${fmtE(f1.sigma_v)} · ${fmt(f1.rate_mm_h, 3)} mm/h</td></tr>` : '<tr><td colspan=2 class="muted">no growth front (check seed role and growth cavity)</td></tr>') + '</table>';
  $('#steadyInfo').textContent = r.engine === 'python' ? 'Python' : '';
}

// ------------------------------------------------------------------ import / export
function importText(name, text) {
  if (/\.json$/i.test(name)) {
    const j = JSON.parse(text); if (j.schema === 'sic_pvt.reactor_result.v1') { S.result = normalize(j); S.cur.result = S.result; renderResults(); go('run'); return; }
    if (!j.geometry || !(j.geometry.segments || j.geometry.dxf_text)) throw new Error('This furnace.json references an external DXF. Drop the DXF instead, or save the spec from the studio (it embeds the geometry).');
    S.furnaces.push({ name: j.name || name, spec: j, source: 'file' }); renderFurnaceSel(); selectFurnace(S.furnaces.length - 1); return;
  }
  const d = GE.readDxf(text), fr = GE.dropFrame(d.segments);
  const spec = { schema: 'sic_pvt.furnace.v1', name: name.replace(/\.dxf$/i, ''), geometry: { segments: fr.segments.map(s => s.map(v => +v.toFixed(6))), axis_x_mm: 0, tol_mm: 0.05, drop_frame: false },
    grid: { max_cell_mm: [3.6, 4.2] }, regions: [], coil: { frequency_hz: 10000, max_power_W: 49500, efficiency: 0.6, shift_mm: 0 },
    pyrometers: {}, boundary: { T_ambient_K: 300, T_cold_K: 300, contact_htc: 200, view_factor_scale: 1 }, thermal: { felt_k_scale: 0.8 }, ageing: { rate_per_h: 0 }, process: { offcut_deg: 4, condensation_coefficient: 0.1 }, recipe: {} };
  const g = GE.buildRegionGrid(spec.geometry.segments, { max_cell_mm: spec.grid.max_cell_mm });
  spec.regions = GE.guessRegions(g, d.loops).filter(x => x.inherit == null && x.material !== 'ambient').map(x => ({ point: x.point, material: x.material, role: '', label: x.label, ...(x.guess ? { guess: true } : {}) }));
  // pyrometer guesses: on the axis above and below the drawing
  const zs = spec.geometry.segments.flatMap(s => [s[1], s[3]]); spec.pyrometers = { top: { point: [0.5, Math.max(...zs) - 1], look: 'down', control: true }, bottom: { point: [0.5, Math.min(...zs) + 1], look: 'up' } };
  S.furnaces.push({ name: spec.name + ' (imported)', spec, source: 'dxf', warnings: d.warnings.concat(fr.dropped ? [`ignored ${fr.dropped} frame/axis lines`] : []) });
  renderFurnaceSel(); selectFurnace(S.furnaces.length - 1); go('furnace');
}
let dlNs; if (window.claude && typeof window.claude.use === 'function') window.claude.use('downloads').then(ns => { dlNs = ns; }).catch(() => { dlNs = null; });
function download(name, text, type = 'application/json') {
  if (dlNs) { dlNs.save({ filename: name, data: text }).catch(() => {}); return; }   // inside the Claude artifact viewer
  downloadLink(name, text, type);
}
function downloadLink(name, text, type) { const a = document.createElement('a'); a.href = URL.createObjectURL(new Blob([text], { type })); a.download = name; document.body.appendChild(a); a.click(); setTimeout(() => { URL.revokeObjectURL(a.href); a.remove(); }, 500); }
function dxfText(segs) { const o = ['0', 'SECTION', '2', 'HEADER', '9', '$INSUNITS', '70', '4', '0', 'ENDSEC', '0', 'SECTION', '2', 'ENTITIES']; for (const [a, b, c, d] of segs) o.push('0', 'LINE', '8', '0', '10', a, '20', b, '30', '0', '11', c, '21', d, '31', '0'); o.push('0', 'ENDSEC', '0', 'EOF'); return o.join('\n') + '\n'; }

// ------------------------------------------------------------------ steady + run
async function doSteady() {
  if (S.busy || !S.geo) return; S.busy = true; $('#steadyBtn').disabled = true; $('#steadyOut').innerHTML = '<span class="muted">solving…</span>';
  try { const t0 = performance.now(); S.steady = await steadyCall(S.cur.spec, +$('#st_T').value, +$('#st_P').value); S.steady.engine = S.engine; S.steady.ms = performance.now() - t0; if (S.geoMode === 'material') setGeoMode('T'); }
  catch (e) { $('#steadyOut').innerHTML = `<div class="prob">${esc(e.message)}</div>`; S.busy = false; $('#steadyBtn').disabled = false; return; }
  S.busy = false; $('#steadyBtn').disabled = false; renderFurnacePage(); $('#steadyInfo').textContent = `${(S.steady.ms / 1000).toFixed(1)} s · ${S.engine}`;
}
const RECIPE_FIELDS = [['Tset', 'Growth setpoint (°C)', 1], ['tHeat', 'Heat-up (h)', 0.1], ['tPump', 'Pump-down (h)', 0.1], ['Pgrow', 'Growth Ar pressure (Pa)', 1], ['tGrow', 'Growth time (h)', 0.1], ['Tset2', 'Second step (°C)', 1], ['tGrow2', 'Second step time (h)', 0.1], ['tCool', 'Cool-down (h)', 0.5], ['Phigh', 'Heat-up pressure (Pa)', 100], ['Pcool', 'Cool-down pressure (Pa)', 100], ['Tend', 'Cool-down end (°C)', 10], ['coolSteps', 'Cool-down steps', 1]];
function renderRecipe() { const R = Object.assign({}, FU.RECIPE_DEFAULTS, S.cur.spec.recipe || {}); $('#recipeForm').innerHTML = RECIPE_FIELDS.map(([k, l, st]) => `<label class="f">${l}<input type="number" data-k="${k}" step="${st}" value="${R[k]}"></label>`).join(''); }
async function doRun() {
  if (S.busy || !S.geo) return; if (S.geo.problems.some(p => /seed|source|coil|cavity/.test(p))) { $('#runStatus').textContent = 'fix the checks on the Furnace tab first'; return; }
  S.busy = true; $('#runBtn').disabled = true; $('#furnaceSel').disabled = true; const t0 = performance.now(), cur = S.cur; $('#runBar').style.width = '0%'; $('#runStatus').textContent = 'starting…';
  try {
    // live partial result: the Boule, Morphology and Atoms windows follow the run while it is computing
    S.cur.result = null; S.live = { cur: S.cur, series: [], seed_profiles: [], summary: { runtime_s: 'live' } };
    S.result = await runCall(S.cur.spec, { output_every_h: 0.5, fields_every_h: 0.5 }, (f, row, snap, prof) => {
      $('#runBar').style.width = `${(100 * f).toFixed(1)}%`; $('#runStatus').textContent = `${(100 * f).toFixed(0)}% · t = ${fmt(row.t_h, 1)} h · ${row.stage || ''}`;
      const L = S.live; if (row && row.t_h != null && (!L.series.length || row.t_h > L.series[L.series.length - 1].t_h)) L.series.push(row);
      if (prof && (!L.seed_profiles.length || prof.t_h > L.seed_profiles[L.seed_profiles.length - 1].t_h)) { L.seed_profiles.push(prof); L.summary.runtime_s = 'live' + L.seed_profiles.length; Views.onLive(); }
      Play.live(f, row, snap); });
    S.result.engine = S.result.engine || S.engine; cur.result = S.result;
    $('#runStatus').textContent = `done in ${((performance.now() - t0) / 1000).toFixed(1)} s (${S.result.engine})`; $('#runBar').style.width = '100%';
  } catch (e) { $('#runStatus').textContent = 'error: ' + e.message.split('\n')[0]; console.error(e); }
  S.busy = false; S.live = null; $('#runBtn').disabled = false; $('#furnaceSel').disabled = false; renderResults(); if (S.cur === cur) Play.done();
}

// ------------------------------------------------------------------ charts
function chart(cv, cfg) {
  const { ctx, w, h } = fitCanvas(cv); ctx.clearRect(0, 0, w, h); const L = 48, Rm = cfg.right ? 48 : 14, T = 28, B = 30, pw = w - L - Rm, ph = h - T - B;
  const ser = cfg.series.filter(s => s.x && s.x.length), all = side => ser.filter(s => (s.axis || 'l') === side).flatMap(s => s.y.filter(v => v != null && isFinite(v)));
  if (!ser.length) { ctx.fillStyle = THEME.text; ctx.font = '12px "Inter Variable", Inter, system-ui'; ctx.fillText(cfg.empty || 'run a recipe to see this', L, T + 20); return; }
  const xs = ser.flatMap(s => s.x), x0 = cfg.xlim ? cfg.xlim[0] : Math.min(...xs), x1 = cfg.xlim ? cfg.xlim[1] : Math.max(...xs);
  const rng = (vals, lim, log) => { if (lim) return lim; if (!vals.length) return [0, 1]; let a = Math.min(...vals), b = Math.max(...vals); if (log) { a = Math.max(a, b * 1e-6); return [Math.log10(a), Math.log10(b)]; } if (a === b) { a -= 1; b += 1; } const p = (b - a) * 0.06; return [cfg.zero ? Math.min(0, a) : a - p, b + p]; };
  const [l0, l1] = rng(all('l'), cfg.ylim, cfg.log), [r0, r1] = rng(all('r'), cfg.ylim2, false);
  const X = x => L + (x - x0) / (x1 - x0 || 1) * pw, Yl = y => T + ph - ((cfg.log ? Math.log10(Math.max(y, 1e-300)) : y) - l0) / (l1 - l0 || 1) * ph, Yr = y => T + ph - (y - r0) / (r1 - r0 || 1) * ph;
  ctx.font = '11px "Inter Variable", Inter, system-ui'; ctx.fillStyle = THEME.text; ctx.strokeStyle = THEME.grid; ctx.lineWidth = 1;
  for (const v of ticks(l0, l1, 4)) { const y = T + ph - (v - l0) / (l1 - l0) * ph; ctx.beginPath(); ctx.moveTo(L, y); ctx.lineTo(L + pw, y); ctx.stroke(); ctx.textAlign = 'right'; ctx.fillText(cfg.log ? `1e${v}` : tickLabel(v), L - 6, y + 4); }
  if (cfg.right) for (const v of ticks(r0, r1, 4)) { const y = T + ph - (v - r0) / (r1 - r0) * ph; ctx.textAlign = 'left'; ctx.fillText(tickLabel(v), L + pw + 6, y + 4); }
  for (const v of ticks(x0, x1, 6)) { const x = X(v); ctx.textAlign = 'center'; ctx.fillText(tickLabel(v), x, T + ph + 16); }
  ctx.textAlign = 'left'; if (cfg.xlabel) { ctx.fillText(cfg.xlabel, L + pw - ctx.measureText(cfg.xlabel).width, h - 2); }
  ctx.strokeStyle = THEME.frame; ctx.strokeRect(L, T, pw, ph);
  for (const s of ser) { const Y = (s.axis || 'l') === 'r' ? Yr : Yl; ctx.strokeStyle = s.color; ctx.lineWidth = s.width || 1.6; ctx.setLineDash(s.dash || []); ctx.beginPath(); let pen = false;
    for (let k = 0; k < s.x.length; k++) { const v = s.y[k]; if (v == null || !isFinite(v) || (cfg.log && v <= 0)) { pen = false; continue; } const px = X(s.x[k]), py = Y(v); if (px < L - 1 || px > L + pw + 1) { pen = false; continue; } pen ? ctx.lineTo(px, py) : ctx.moveTo(px, py); pen = true; }
    ctx.stroke(); ctx.setLineDash([]); if (s.dots) { ctx.fillStyle = s.color; for (let k = 0; k < s.x.length; k++) if (isFinite(s.y[k])) { ctx.beginPath(); ctx.arc(X(s.x[k]), Y(s.y[k]), 2.2, 0, 7); ctx.fill(); } } }
  if (cfg.vline != null) { ctx.strokeStyle = THEME.ink; ctx.setLineDash([3, 3]); ctx.beginPath(); ctx.moveTo(X(cfg.vline), T); ctx.lineTo(X(cfg.vline), T + ph); ctx.stroke(); ctx.setLineDash([]); }
  let lx = L; for (const s of ser) if (s.label) { ctx.fillStyle = s.color; ctx.fillRect(lx, 9, 14, 3); ctx.fillStyle = THEME.ink; ctx.textAlign = 'left'; ctx.fillText(s.label, lx + 18, 14); lx += 26 + ctx.measureText(s.label).width; }
}
function ticks(a, b, n) { const sp = b - a || 1, s0 = sp / n, p = 10 ** Math.floor(Math.log10(s0)), st = [1, 2, 2.5, 5, 10].map(k => k * p).find(s => s >= s0); const o = []; for (let v = Math.ceil(a / st) * st; v <= b + 1e-9; v += st) o.push(+v.toPrecision(10)); return o; }
function tickLabel(v) { const a = Math.abs(v); return a !== 0 && (a < 1e-3 || a >= 1e5) ? v.toExponential(1).replace('.0e', 'e') : +v.toPrecision(4) + ''; }

// ------------------------------------------------------------------ results
function renderResults() { renderRunCharts(); renderTiles(); setupFields(); setupSeed(); }
function renderTiles() {
  const r = S.result; if (!r) { $('#tiles').innerHTML = ''; return; } const s = r.summary;
  const t = [[fmt(s.final_thickness_center_mm, 1) + ' mm', 'boule thickness, centre'], [fmt(s.final_thickness_edge_mm, 1) + ' mm', 'boule thickness, edge'], [fmtE(s.peak_sigma_v), 'peak σ_v at the seed'], [fmtE(s.expected_2D_nuclei_total), 'expected 2D nuclei (default kinetics)'], [fmt(100 * s.P_step_flow_only, 1) + ' %', 'P(step flow only)'], [fmt(s.max_generator_kW, 1) + ' kW', 'max generator power'], [s.final_source_utilization != null ? fmt(100 * s.final_source_utilization, 0) + ' %' : '—', 'source used'], [s.final_source_graphitized_frac != null ? fmt(100 * s.final_source_graphitized_frac, 0) + ' %' : '—', 'source graphitized'], [s.final_poly_mass_g != null ? fmt(s.final_poly_mass_g, 0) + ' g' : '—', 'polycrystal deposit'], [fmt(s.runtime_s, 1) + ' s', `runtime (${r.engine || 'browser'})`]];
  $('#tiles').innerHTML = t.map(([b, l]) => `<div class="tile"><b>${b}</b><span>${l}</span></div>`).join('');
}
function renderRunCharts() {
  const r = S.result, sr = r ? r.series : [], t = sr.map(x => x.t_h), lg = S.cur.log, py = Object.keys(sr[0] || {}).filter(k => /^pyro_.*_K$/.test(k));
  const C = v => v == null ? null : v - 273.15, seriesT = [];
  py.forEach((k, q) => seriesT.push({ x: t, y: sr.map(x => C(x[k])), color: q ? '#8a6d3b' : '#d9622b', label: k.replace(/^pyro_|_K$/g, '') + ' pyrometer' }));
  if (sr.length) { seriesT.push({ x: t, y: sr.map(x => C(x.Tsp_K)), color: '#e7edf5', dash: [4, 3], width: 1, label: 'setpoint' }); seriesT.push({ x: t, y: sr.map(x => C(x.seed_T_K)), color: '#33e0a6', label: 'seed (true)' }); }
  if (lg) seriesT.push({ x: lg.t, y: lg.pyro, color: '#8d99a8', width: 1, label: 'log pyrometer' });
  chart($('#chT'), { series: seriesT, xlabel: 'h' });
  const sP = [{ x: t, y: sr.map(x => x.generator_W / 1e3), color: '#ff8a3c', label: 'model' }]; if (lg && lg.kw) sP.push({ x: lg.t, y: lg.kw, color: '#8d99a8', width: 1, label: 'log' });
  chart($('#chP'), { series: sP, xlabel: 'h', zero: true });
  chart($('#chS'), { series: [{ x: t, y: sr.map(x => x.sigma_v_center), color: '#43d9ff', label: 'centre' }, { x: t, y: sr.map(x => x.sigma_v_edge), color: '#2b7fa6', label: 'edge' }], xlabel: 'h', zero: true });
  chart($('#chG'), { series: [{ x: t, y: sr.map(x => x.rate_center_mm_h), color: '#33e0a6', label: 'rate, centre (mm/h)' }, { x: t, y: sr.map(x => x.thickness_center_mm), color: '#e7edf5', axis: 'r', label: 'thickness (mm)' }], xlabel: 'h', right: true, zero: true });
  chart($('#chA'), { series: [{ x: t, y: sr.map(x => x.a_C_center), color: '#ffc04d', label: 'a_C centre' }, { x: t, y: sr.map(x => x.a_C_edge), color: '#ff8a3c', label: 'a_C edge' }, { x: t, y: sr.map(x => x.a_Si_max), color: '#8f7bff', label: 'a_Si max' }], xlabel: 'h', ylim: [0, 1.05] });
  chart($('#chW'), { series: [{ x: t, y: sr.map(x => x.Si_wall_uptake_mol_s), color: '#8f7bff', label: 'wall uptake' }, { x: t, y: sr.map(x => x.Si_leak_mol_s), color: '#43d9ff', label: 'leak' }], xlabel: 'h', zero: true });
  const pc = v => v == null ? null : 100 * v;
  chart($('#chSrc'), { series: [{ x: t, y: sr.map(x => pc(x.source_graphitized_frac)), color: '#9aa0a8', label: 'graphitized' }, { x: t, y: sr.map(x => pc(x.source_SiC_left_frac)), color: '#7f9b5a', label: 'SiC left' }, { x: t, y: sr.map(x => x.source_recryst_g), color: '#d7e3c4', axis: 'r', label: 'recrystallized (g)' }], xlabel: 'h', right: true, zero: true });
  chart($('#chPoly'), { series: [{ x: t, y: sr.map(x => x.poly_mass_g), color: '#b5c24a', label: 'mass (g)' }, { x: t, y: sr.map(x => x.poly_seed_edge_mm), color: '#ff8a3c', axis: 'r', label: 'seed edge (mm)' }, { x: t, y: sr.map(x => x.poly_walls_mm), color: '#43d9ff', axis: 'r', label: 'walls (mm)' }], xlabel: 'h', right: true, zero: true });
}

// ---- fields
function setupFields() {
  const F = S.result ? S.result.fields : [], n = F.length; let pick = n - 1;
  for (let k = n - 1; k >= 0; k--) if (F[k].p_Pa) { pick = k; break; }   // last snapshot that still has the vapour field
  $('#fldSlider').max = Math.max(0, n - 1); $('#fldSlider').value = Math.max(0, pick); renderFields();
}
function fieldData() {
  const r = S.result; if (!r || !r.fields.length) return null; const snap = r.fields[+$('#fldSlider').value], g = r.geometry, mats = g.materials, mi = g.material_index;
  const N = g.NR * g.NZ, mode = S.fldMode, v = new Float64Array(N).fill(NaN);
  for (let k = 0; k < N; k++) {
    const m = mats[mi[k]]; if (m === 'ambient' || m === 'coil') continue;
    if (mode === 'T') v[k] = snap.T_K[k] > 0 ? snap.T_K[k] - 273.15 : NaN;
    else if (mode === 'Q') v[k] = snap.Q_W_m3[k] > 0 ? Math.log10(snap.Q_W_m3[k]) : NaN;
    else if (mode === 'G' || mode === 'E') continue;
    else if (snap.p_Pa) { const pS = snap.p_Pa; if (!(pS.SiC2[k] > 0)) continue; if (mode === 'S') { const pe = PH.peq(snap.T_K[k]); v[k] = (pS.Si2C[k] + 2 * pS.SiC2[k]) / (pe.Si2C + 2 * pe.SiC2) - 1; } else v[k] = pS[mode][k]; }
  }
  if ((mode === 'G' || mode === 'E') && snap.bed) { const b = snap.bed; for (let q = 0; q < b.j.length; q++) v[b.j[q] * g.NR + b.i[q]] = mode === 'G' ? b.graphitized[q] : b.porosity[q]; }
  if (mode === 'G' && snap.poly) for (const [j, i] of snap.poly.cells) v[j * g.NR + i] = -0.25;   // polycrystal cells, below the scale
  return { snap, g, v, mats, mi };
}
function renderFields() {
  const d = fieldData(), cv = $('#fld');
  if (!d) { const { ctx, w } = fitCanvas(cv); ctx.clearRect(0, 0, w, 700); ctx.fillStyle = THEME.text; ctx.font = '12px "Inter Variable", Inter, system-ui'; ctx.fillText('Run a recipe to see the fields.', 20, 30); $('#fldTime').textContent = ''; chart($('#fldAxis'), { series: [] }); return; }
  const fin = [...d.v].filter(isFinite);
  if (!fin.length && (S.fldMode === 'G' || S.fldMode === 'E')) { const { ctx, w } = fitCanvas(cv); ctx.clearRect(0, 0, w, 700); ctx.fillStyle = THEME.text; ctx.font = '12px "Inter Variable", Inter, system-ui'; ctx.fillText(`No source-bed data at t = ${fmt(d.snap.t_h, 1)} h: the bed starts evolving once vapour transport is solved. Move the slider into growth.`, 20, 30); $('#fldTime').textContent = `t = ${fmt(d.snap.t_h, 2)} h`; S.fldRange = null; return; }
  if (!fin.length) { const { ctx, w } = fitCanvas(cv); ctx.clearRect(0, 0, w, 700); ctx.fillStyle = THEME.text; ctx.font = '12px "Inter Variable", Inter, system-ui'; ctx.fillText(`No ${S.fldMode === 'T' || S.fldMode === 'Q' ? 'data' : 'vapour field'} at t = ${fmt(d.snap.t_h, 1)} h: transport is solved while the seed is above 1700 °C. Move the slider into the growth phase.`, 20, 30); $('#fldTime').textContent = `t = ${fmt(d.snap.t_h, 2)} h`; S.fldRange = null; return; }
  let lo = Math.min(...fin), hi = Math.max(...fin); const name = S.fldMode === 'S' ? 'div' : (S.fldMode === 'SiC2' || S.fldMode === 'Si' || S.fldMode === 'E') ? 'vap' : 'heat';
  if (S.fldMode === 'G') { lo = 0; hi = 1; } if (S.fldMode === 'E') { lo = 0.3; hi = 0.7; }
  if (S.fldMode === 'Q') lo = hi - 4; if (S.fldMode === 'S') { const m = Math.max(Math.abs(lo), Math.abs(hi)) || 1e-3; lo = -m; hi = m; }
  const g = { rf: d.g.rf_mm, zf: d.g.zf_mm, NR: d.g.NR, NZ: d.g.NZ }, inv = S.fldMode === 'G' ? t => 1 - t : t => t;   // graphitized = dark
  S.fldMap = drawGeo(cv, { grid: g, region: d.g.region, color: k => isFinite(d.v[k]) ? (S.fldMode === 'G' && d.v[k] < 0 ? '#b5c24a' : cmap(name, inv(Math.max(0, Math.min(1, (d.v[k] - lo) / (hi - lo || 1)))))) : (d.mats[d.mi[k]] === 'ambient' ? null : (d.mats[d.mi[k]] === 'coil' ? MAT.coil.color : '#151c26')) });
  S.fldRange = [lo, hi, name, d];
  $('#fldTime').textContent = `t = ${fmt(d.snap.t_h, 2)} h`;
  const { ctx, w } = fitCanvas($('#fldBar')); ctx.clearRect(0, 0, w, 46); for (let x = 0; x < w; x++) { ctx.fillStyle = cmap(name, inv(x / w)); ctx.fillRect(x, 0, 1, 18); }
  ctx.fillStyle = THEME.ink; ctx.font = '11px "Inter Variable", Inter, system-ui'; const lab = v => S.fldMode === 'Q' ? `1e${v.toFixed(1)} W/m³` : S.fldMode === 'T' ? `${v.toFixed(0)} °C` : S.fldMode === 'S' ? v.toExponential(1) : S.fldMode === 'G' ? `${(100 * v).toFixed(0)} % graphitized` : S.fldMode === 'E' ? `porosity ${v.toFixed(2)}` : `${v.toFixed(2)} Pa`;
  ctx.textAlign = 'left'; ctx.fillText(lab(lo), 0, 34); ctx.textAlign = 'right'; ctx.fillText(lab(hi), w, 34);
  $('#fldNote').textContent = { T: 'True temperature (not pyrometer readings).', Q: 'Induction heat density, log scale over four decades.', SiC2: 'SiC₂ partial pressure in the growth cavity.', Si: 'Si partial pressure in the growth cavity.', S: 'Local carbon-carrier supersaturation (p_Si₂C + 2p_SiC₂)/(equilibrium at the local T) − 1; red = supersaturated, blue = undersaturated.', G: 'Graphitized share of the solid in each source (and plate) cell: carbon residue / (SiC + carbon). Olive cells are polycrystal.', E: 'Porosity of the source bed and plate: 0.65 fresh powder, down to 0.35 where it recrystallized.' }[S.fldMode];
  const ax = []; for (let j = 0; j < g.NZ; j++) { const v = d.snap.T_K[j * g.NR]; if (v > 0) ax.push([(g.zf[j] + g.zf[j + 1]) / 2, v - 273.15]); }
  chart($('#fldAxis'), { series: [{ x: ax.map(p => p[0]), y: ax.map(p => p[1]), color: '#ff8a3c', label: 'T(r=0)' }], xlabel: 'z (mm)' });
}

// ---- seed & nucleation (kinetics re-evaluated in the page for either engine)
function kinFromUI() { return PH.kinParams({ edge_eV: +$('#k_edge').value, xs_ref: +$('#k_xs').value * 1e-9, d_desc: +$('#k_es').value ? Infinity : 0 }); }
function setupSeed() {
  const P = S.result ? S.result.seed_profiles : [], n = P.length; let pick = n - 1, best = -Infinity;
  P.forEach((p, k) => { const m = Math.max(...p.sigma_v); if (m > best) { best = m; pick = k; } });   // open on the highest-σ profile
  $('#seedSlider').max = Math.max(0, n - 1); $('#seedSlider').value = Math.max(0, pick); renderSeed();
}
function renderSeed() {
  const r = S.result, P = r ? r.seed_profiles : [];
  if (!P.length) { ['#chSeedT', '#chSeedS', '#chSeedG', '#chSeedA', '#chMap'].forEach(s => chart($(s), { series: [], empty: 'run a recipe to see the seed' })); $('#nucTiles').innerHTML = ''; $('#seedTime').textContent = ''; return; }
  const kin = kinFromUI(), off = (S.cur.spec.process || {}).offcut_deg ?? 4, L = 2.51325e-10 / Math.tan(off * Math.PI / 180) * Math.max(1, +$('#k_mult').value), polys = ['4H', '6H', '3C'];
  const idx = +$('#seedSlider').value, pr = P[idx];
  // hazard over the whole run with the current parameters
  const haz = { '4H': 0, '6H': 0, '3C': 0 };
  for (let q = 0; q < P.length; q++) { const p = P[q], dt = (q ? P[q].t_h - P[q - 1].t_h : 0.25) * 3600, rr = p.r_mm, R = (S.result.summary.seed_diameter_mm || 2 * rr[rr.length - 1]) / 2;
    for (let i = 0; i < rr.length; i++) { const a = i ? (rr[i] + rr[i - 1]) / 2 : 0, b = i < rr.length - 1 ? (rr[i] + rr[i + 1]) / 2 : R, area = Math.PI * ((b * 1e-3) ** 2 - (a * 1e-3) ** 2), lk = PH.localKinetics(Math.max(0, p.sigma_v[i]), p.T_K[i], L, kin, polys); for (const al of polys) haz[al] += lk.rates[al] * area * dt; } }
  const tot = haz['4H'] + haz['6H'] + haz['3C'];
  $('#nucTiles').innerHTML = [[fmtE(haz['4H']), 'expected 4H 2D nuclei'], [fmtE(haz['6H']), 'expected 6H nuclei'], [fmtE(haz['3C']), 'expected 3C nuclei'], [fmt(100 * Math.exp(-tot), 1) + ' %', 'P(step flow only)'], [fmt(L * 1e9, 2) + ' nm', 'terrace width']].map(([b, l]) => `<div class="tile"><b>${b}</b><span>${l}</span></div>`).join('');
  $('#seedTime').textContent = `profile at t = ${fmt(pr.t_h, 2)} h`;
  const sm = pr.r_mm.map((_, i) => PH.localKinetics(Math.max(0, pr.sigma_v[i]), pr.T_K[i], L, kin, ['4H']).smax);
  chart($('#chSeedT'), { series: [{ x: pr.r_mm, y: pr.T_K.map(v => v - 273.15), color: '#ff8a3c', label: 'front temperature' }], xlabel: 'r (mm)' });
  chart($('#chSeedS'), { series: [{ x: pr.r_mm, y: pr.sigma_v.map(v => Math.max(v, 1e-6)), color: '#43d9ff', label: 'σ_v' }, { x: pr.r_mm, y: sm.map(v => Math.max(v, 1e-8)), color: '#ff5a5f', label: 'σ_s,max (terrace centre)' }], xlabel: 'r (mm)', log: true });
  const b = r.boule, cols = b.seed_columns.map(i => [b.r_mm[i], b.thickness_mm[i]]);
  chart($('#chSeedG'), { series: [{ x: pr.r_mm, y: pr.rate_mm_h, color: '#33e0a6', label: 'rate now (mm/h)' }, { x: cols.map(c => c[0]), y: cols.map(c => c[1]), color: '#e7edf5', axis: 'r', label: 'final thickness (mm)' }], xlabel: 'r (mm)', right: true, zero: true });
  if (pr.a_C) chart($('#chSeedA'), { series: [{ x: pr.r_mm, y: pr.a_C, color: '#ffc04d', label: 'a_C' }, { x: pr.r_mm, y: pr.a_Si, color: '#8f7bff', label: 'a_Si' }], xlabel: 'r (mm)', ylim: [0, 1.05] });
  drawRegimeMap(pr, kin, off);
}
function drawRegimeMap(pr, kin, off) {
  const cv = $('#chMap'), { ctx, w, h } = fitCanvas(cv); ctx.clearRect(0, 0, w, h); const L0 = 48, T0 = 12, pw = w - L0 - 70, ph = h - T0 - 30, Tm = pr.T_K.reduce((a, b) => a + b, 0) / pr.T_K.length;
  const nx = 48, ny = 40, mx0 = 0, mx1 = Math.log10(64), sy0 = -3, sy1 = 1.3, bl = 2.51325e-10 / Math.tan(off * Math.PI / 180);
  for (let a = 0; a < nx; a++) for (let c = 0; c < ny; c++) { const m = 10 ** (mx0 + (a + 0.5) / nx * (mx1 - mx0)), s = 10 ** (sy0 + (c + 0.5) / ny * (sy1 - sy0)), rate = PH.localKinetics(s, Tm, m * bl, kin, ['4H']).rates['4H'] * 1e-4 * 3600, lv = rate > 0 ? Math.log10(rate) : -12;
    ctx.fillStyle = lv < -6 ? '#0f151d' : cmap('heat', (lv + 6) / 14); ctx.fillRect(L0 + a * pw / nx, T0 + ph - (c + 1) * ph / ny, pw / nx + 1, ph / ny + 1); }
  const X = m => L0 + (Math.log10(m) - mx0) / (mx1 - mx0) * pw, Y = s => T0 + ph - (Math.log10(Math.max(s, 1e-3)) - sy0) / (sy1 - sy0) * ph;
  ctx.strokeStyle = THEME.frame; ctx.strokeRect(L0, T0, pw, ph); ctx.fillStyle = THEME.text; ctx.font = '11px "Inter Variable", Inter, system-ui';
  for (const m of [1, 2, 4, 8, 16, 32, 64]) { ctx.textAlign = 'center'; ctx.fillText(m, X(m), T0 + ph + 14); }
  ctx.fillText('terrace width (× single bilayer)', L0 + pw / 2, h - 2);
  for (const e of [-3, -2, -1, 0, 1]) { ctx.textAlign = 'right'; ctx.fillText(`1e${e}`, L0 - 6, Y(10 ** e) + 4); }
  ctx.save(); ctx.translate(12, T0 + ph / 2); ctx.rotate(-Math.PI / 2); ctx.textAlign = 'center'; ctx.fillText('σ_v', 0, 0); ctx.restore();
  const mult = Math.max(1, +$('#k_mult').value); ctx.fillStyle = '#4ea1ff'; for (const s of pr.sigma_v) { ctx.beginPath(); ctx.arc(X(mult), Y(Math.max(s, 1e-3)), 3, 0, 7); ctx.fill(); }
  for (let k = 0; k <= 7; k++) { const lv = -6 + 2 * k; ctx.fillStyle = cmap('heat', (lv + 6) / 14); ctx.fillRect(w - 58, T0 + ph - (k + 1) * ph / 8, 12, ph / 8); ctx.fillStyle = THEME.text; ctx.textAlign = 'left'; ctx.fillText(lv, w - 42, T0 + ph - k * ph / 8 - 2); }
}

// ------------------------------------------------------------------ log import (CSV: time, pyrometer, power, pressure)
function parseLog(text, name) {
  if (/\.json$/i.test(name)) { const j = JSON.parse(text); return { t: j.t, pyro: j.pyro, kw: j.kw, torr: j.torr }; }
  const rows = text.trim().split(/\r?\n/).map(l => l.split(/[,;\t]/)); const hd = rows[0].map(x => x.trim().toLowerCase()), find = re => hd.findIndex(x => re.test(x));
  const it = find(/^t|time|hour/), ip = find(/pyro|temp/), ik = find(/kw|power/), iq = find(/torr|press|pa\b/); if (it < 0 || ip < 0) throw new Error('CSV needs a time column and a pyrometer/temperature column');
  const num = (r, i) => i < 0 ? null : parseFloat(r[i]); let t = rows.slice(1).map(r => num(r, it)); const big = Math.max(...t.filter(isFinite)) > 500; if (big) t = t.map(v => v / 3600);
  const t0 = t.find(isFinite); return { t: t.map(v => v - t0), pyro: rows.slice(1).map(r => num(r, ip)), kw: ik >= 0 ? rows.slice(1).map(r => num(r, ik)) : null };
}

// ------------------------------------------------------------------ wiring
const SUBS = ['geo', 'run', 'fields', 'seed'];   // Analyze sub-pages (ids must not clash with VIEWS)
const VIEWS = ['furnace', 'boule', 'morphology', 'atoms'];
function go(tab) {
  if (tab === 'play') tab = 'furnace';
  const top = SUBS.includes(tab) ? 'analyze' : VIEWS.includes(tab) ? 'play' : tab;
  $$('#tabs button').forEach(b => b.classList.toggle('on', b.dataset.tab === (top === 'play' ? tab : top))); $$('.page').forEach(p => p.classList.toggle('on', p.id === 'page-' + top));
  if (top === 'analyze') { const sub = SUBS.includes(tab) ? tab : (S.sub || 'geo'); S.sub = sub; $$('#subnav button').forEach(b => b.classList.toggle('on', b.dataset.sub === sub)); $$('.sub').forEach(p => p.classList.toggle('on', p.id === 'page-' + sub));
    if (sub === 'run') renderRunCharts(); if (sub === 'fields') renderFields(); if (sub === 'seed') renderSeed(); if (sub === 'geo') renderGeo(); }
  if (top === 'play') { Views.setView(tab); if (Play.scene && tab === 'furnace') setTimeout(() => Play.scene.resize(), 0); } else Views.setView('furnace-hidden');
}
function setGeoMode(m) { S.geoMode = m; $$('#geoMode button').forEach(b => b.classList.toggle('on', b.dataset.m === m)); renderGeo(); }
function renderAll() { renderFurnacePage(); renderResults(); }
function wire() {
  $$('#tabs button').forEach(b => b.onclick = () => go(b.dataset.tab));
  $$('#subnav button').forEach(b => b.onclick = () => go(b.dataset.sub));
  $('#s_surf').onchange = e => { S.cur.spec.process = S.cur.spec.process || {}; S.cur.spec.process.surface_model = e.target.value; specChanged(); };
  $('#s_wall').onchange = e => { S.cur.spec.process = S.cur.spec.process || {}; S.cur.spec.process.wall_condition = e.target.value; specChanged(); };
  $('#furnaceSel').onchange = e => selectFurnace(+e.target.value);
  $$('#geoMode button').forEach(b => b.onclick = () => setGeoMode(b.dataset.m));
  $$('#fldMode button').forEach(b => b.onclick = () => { S.fldMode = b.dataset.m; $$('#fldMode button').forEach(x => x.classList.toggle('on', x === b)); renderFields(); });
  $('#regMat').innerHTML = MAT_KEYS.filter(k => k !== 'ambient').map(k => `<option value="${k}">${MAT[k].label}</option>`).join('') + `<option value="ambient">Outside (not modelled)</option>`;
  $('#regMat').onchange = e => editRegion('material', e.target.value); $('#regRole').onchange = e => editRegion('role', e.target.value); $('#regLabel').onchange = e => editRegion('label', e.target.value);
  const cv = $('#geo'), tip = $('#geoTip');
  cv.onmousemove = e => { if (!geoM || !S.grid) return; const b = cv.getBoundingClientRect(), c = cellAt(geoM, S.grid, e.clientX - b.left, e.clientY - b.top); if (!c) { tip.style.display = 'none'; return; }
    const rid = S.grid.region[c.k], m = S.geo.material[c.k], ro = S.geo.role[c.k], st = S.steady && S.steady.fields ? S.steady.fields.T_K[c.k] : 0;
    tip.innerHTML = `#${rid} · ${MAT[m].label}${ro ? ' · ' + ro : ''}<br>r ${c.r.toFixed(1)} mm, z ${c.z.toFixed(1)} mm${st > 0 ? `<br>${(st - 273.15).toFixed(0)} °C` : ''}`; tip.style.display = 'block'; tip.style.left = (e.clientX - b.left) + 'px'; tip.style.top = (e.clientY - b.top) + 'px'; };
  cv.onmouseleave = () => tip.style.display = 'none';
  cv.onclick = e => { if (!geoM || !S.grid) return; const b = cv.getBoundingClientRect(), c = cellAt(geoM, S.grid, e.clientX - b.left, e.clientY - b.top); if (!c) return; const rid = S.grid.region[c.k]; S.sel = rid === S.grid.exterior ? null : rid; renderFurnacePage(); };
  $('#regTable').onclick = e => { const tr = e.target.closest('tr[data-id]'); if (!tr) return; S.sel = +tr.dataset.id; renderFurnacePage(); };
  const fcv = $('#fld'), ftip = $('#fldTip');
  fcv.onmousemove = e => { if (!S.fldMap || !S.fldRange) return; const d = S.fldRange[3], g = { rf: d.g.rf_mm, zf: d.g.zf_mm, NR: d.g.NR, NZ: d.g.NZ }, b = fcv.getBoundingClientRect(), c = cellAt(S.fldMap, g, e.clientX - b.left, e.clientY - b.top); if (!c || !isFinite(d.v[c.k])) { ftip.style.display = 'none'; return; }
    const v = d.v[c.k], txt = S.fldMode === 'T' ? `${v.toFixed(0)} °C` : S.fldMode === 'Q' ? `${(10 ** v).toExponential(2)} W/m³` : S.fldMode === 'S' ? `σ = ${v.toExponential(2)}` : S.fldMode === 'G' ? (v < 0 ? 'polycrystal' : `${(100 * v).toFixed(0)} % graphitized`) : S.fldMode === 'E' ? `porosity ${v.toFixed(3)}` : `${v.toFixed(2)} Pa`;
    ftip.innerHTML = `${txt}<br>r ${c.r.toFixed(1)}, z ${c.z.toFixed(1)} mm`; ftip.style.display = 'block'; ftip.style.left = (e.clientX - b.left) + 'px'; ftip.style.top = (e.clientY - b.top) + 'px'; };
  fcv.onmouseleave = () => ftip.style.display = 'none';
  $('#fldSlider').oninput = renderFields; $('#seedSlider').oninput = renderSeed;
  ['#k_edge', '#k_xs', '#k_mult', '#k_es'].forEach(s => $(s).onchange = renderSeed);
  for (const [sel, p, sc] of SETTINGS) $(sel).onchange = e => { const v = +e.target.value / sc; if (!isFinite(v)) return; setPath(S.cur.spec, p, v); specChanged(/^grid/.test(p) ? 'grid' : ''); };
  $('#recipeForm').onchange = e => { const k = e.target.dataset.k; if (!k) return; S.cur.spec.recipe = S.cur.spec.recipe || {}; S.cur.spec.recipe[k] = +e.target.value; Play.syncConsole(); };
  $('#steadyBtn').onclick = doSteady; $('#runBtn').onclick = doRun;
  $('#saveSpec').onclick = () => { const s = clone(S.cur.spec); download((s.name || 'furnace').replace(/[^\w.-]+/g, '_') + '.furnace.json', JSON.stringify(s, null, 1)); };
  $('#saveDxf').onclick = () => { try { download((S.cur.spec.name || 'furnace').replace(/[^\w.-]+/g, '_') + '.dxf', dxfText(GE.specSegments(S.cur.spec)), 'application/dxf'); } catch (e) { alertBox(e.message); } };
  $('#saveRes').onclick = () => { if (S.result) download('result.json', JSON.stringify(S.result)); };
  const drop = $('#drop'), file = $('#file');
  drop.onclick = () => file.click(); drop.onkeydown = e => { if (e.key === 'Enter' || e.key === ' ') file.click(); };
  file.onchange = () => readFile(file.files[0]);
  drop.ondragover = e => { e.preventDefault(); drop.classList.add('hot'); }; drop.ondragleave = () => drop.classList.remove('hot');
  drop.ondrop = e => { e.preventDefault(); drop.classList.remove('hot'); if (e.dataTransfer.files[0]) readFile(e.dataTransfer.files[0]); };
  $('#logBtn').onclick = () => $('#logFile').click();
  $('#logFile').onchange = () => { const f = $('#logFile').files[0]; if (!f) return; f.text().then(t => { try { S.cur.log = parseLog(t, f.name); renderRunCharts(); } catch (e) { $('#runStatus').textContent = e.message; } }); };
  window.addEventListener('resize', () => { clearTimeout(window._rz); window._rz = setTimeout(() => { renderGeo(); renderResults(); }, 120); });
}
function alertBox(msg) { $('#problems').insertAdjacentHTML('afterbegin', `<div class="prob">${esc(msg)}</div>`); }
function readFile(f) { if (!f) return; f.text().then(t => { try { importText(f.name, t); } catch (e) { go('geo'); alertBox(e.message); } }); }

%%PLAY%%
%%VIEWS%%
wire(); Play.init(); loadExamples(); renderEngineChip(); detectPython();
window.SiCStudio = { S, importText, doSteady, doRun, go, Play };
})();
