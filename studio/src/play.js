// ---------------------------------------------------------------- SiC Growth Studio: the live furnace screen
// (inserted into app.js's scope by scripts/build_studio.py; uses S, $, fmt, doRun, steadyCall …)
const Play = (() => {
  const P = { scene: null, prev: null, playTimer: null, milestones: new Set() };
  const LOGP = [Math.log(30), Math.log(20000)];
  const pFromSlider = s => Math.exp(LOGP[0] + s * (LOGP[1] - LOGP[0])), sliderFromP = p => (Math.log(p) - LOGP[0]) / (LOGP[1] - LOGP[0]);
  const GAUGES = [
    { id: 'T', name: 'Seed temperature', unit: '°C', range: () => { const T = (S.cur.spec.recipe || {}).Tset ?? 2050; return [T - 150, T + 300]; }, val: r => r.seed_T_K - 273.15, zones: null, dec: 0 },
    { id: 'rate', name: 'Growth rate', unit: 'mm/h', range: () => [0, 1.5], val: r => r.rate_center_mm_h, zones: [[0, 0.08, 'warn'], [0.08, 1.0, 'ok'], [1.0, 1.5, 'warn']], dec: 2 },
    { id: 'thick', name: 'Boule centre', unit: 'mm', range: () => [0, 40], val: r => r.thickness_center_mm, zones: null, dec: 1, color: '#33e0a6' },
    { id: 'sig', name: 'Supersaturation σ', unit: 'SiC', log: [1e-3, 1], val: r => r.sigma_v_center, zones: [[1e-3, 0.15, 'ok'], [0.15, 0.4, 'warn'], [0.4, 1, 'bad']], dec: 3 },
    { id: 'poly', name: '2D nucleation margin', unit: 'facet/onset', range: () => [0, 1.5], val: r => r.margin_4H != null ? Math.max(r.margin_4H, r.margin_6H || 0, r.margin_3C || 0) : (r.expected_nuclei_so_far != null ? null : null), zones: [[0, 0.5, 'ok'], [0.5, 1, 'warn'], [1, 1.5, 'bad']], dec: 2 },
    { id: 'sid', name: 'Si droplets', unit: 'a_Si', range: () => [0, 1], val: r => r.a_Si_max, zones: [[0, 0.7, 'ok'], [0.7, 0.95, 'warn'], [0.95, 1, 'bad']], dec: 2 },
    { id: 'cin', name: 'Graphite inclusions', unit: 'a_C', range: () => [0.5, 1], val: r => r.a_C_max, zones: [[0.5, 0.97, 'ok'], [0.97, 0.999, 'warn'], [0.999, 1, 'bad']], dec: 3, bad: r => r.faces_C_rich > 0 },
    { id: 'shape', name: 'Front shape', unit: 'edge/centre', range: () => [0, 1.4], val: r => r.rate_center_mm_h > 0.02 ? r.rate_edge_mm_h / r.rate_center_mm_h : null, zones: [[0, 0.55, 'warn'], [0.55, 1.0, 'ok'], [1.0, 1.4, 'bad']], dec: 2 },
    { id: 'wall', name: 'Seed-edge polycrystal', unit: 'S', range: () => [1, 1.6], val: r => r.S_edge_max, zones: [[1, 1.3, 'ok'], [1.3, 1.43, 'warn'], [1.43, 1.6, 'bad']], dec: 3 },
    { id: 'graph', name: 'Source graphitized', unit: '% of volume', range: () => [0, 100], val: r => r.source_graphitized_frac != null ? 100 * r.source_graphitized_frac : null, zones: [[0, 40, 'ok'], [40, 75, 'warn'], [75, 100, 'bad']], dec: 0 },
    { id: 'left', name: 'Source SiC left', unit: '% of charge', range: () => [0, 100], val: r => r.source_SiC_left_frac != null ? 100 * r.source_SiC_left_frac : null, zones: [[0, 15, 'bad'], [15, 35, 'warn'], [35, 100, 'ok']], dec: 0 },
    { id: 'pcr', name: 'Polycrystal deposit', unit: 'g', log: [0.1, 1000], val: r => r.poly_mass_g, zones: [[0.1, 50, 'ok'], [50, 300, 'warn'], [300, 1000, 'bad']], dec: 0, zeroText: 'none' },
  ];
  const ZC = { ok: '#33e0a6', warn: '#ffb547', bad: '#ff5a5f' };
  const A0 = 200, A1 = -20;
  const pol = (cx, cy, r, a) => [cx + r * Math.cos(a * Math.PI / 180), cy - r * Math.sin(a * Math.PI / 180)];
  const arc = (r, a, b) => { const [x0, y0] = pol(50, 52, r, a), [x1, y1] = pol(50, 52, r, b), large = Math.abs(a - b) > 180 ? 1 : 0; return `M${x0.toFixed(2)} ${y0.toFixed(2)} A${r} ${r} 0 ${large} 1 ${x1.toFixed(2)} ${y1.toFixed(2)}`; };
  function frac(g, v) { if (g.log) { const [lo, hi] = g.log; return Math.max(0, Math.min(1, (Math.log10(Math.max(v, lo)) - Math.log10(lo)) / (Math.log10(hi) - Math.log10(lo)))); } const [lo, hi] = g.range(); return Math.max(0, Math.min(1, (v - lo) / (hi - lo))); }
  function buildGauges() {
    $('#gauges').innerHTML = GAUGES.map(g => {
      const zones = (g.zones || []).map(([a, b, z]) => `<path d="${arc(41, A0 + (A1 - A0) * frac(g, a), A0 + (A1 - A0) * frac(g, b))}" stroke="${ZC[z]}" stroke-width="2" fill="none" opacity=".45"/>`).join('');
      return `<div class="gauge" id="g_${g.id}"><svg viewBox="0 0 100 74"><path d="${arc(34, A0, A1)}" stroke="#1a2330" stroke-width="7" fill="none" stroke-linecap="round"/>${zones}<path class="va" d="" stroke="#5d6876" stroke-width="7" fill="none" stroke-linecap="round"/></svg><div class="v">—</div><div class="u">${g.unit}</div><div class="n">${g.name}</div></div>`;
    }).join('');
  }
  function setGauge(g, v, row) {
    const el = $('#g_' + g.id); if (!el) return; const va = el.querySelector('.va'), tv = el.querySelector('.v');
    if (v == null || !isFinite(v)) { va.setAttribute('d', ''); tv.textContent = '—'; tv.style.color = ''; return; }
    const f = frac(g, v), a = A0 + (A1 - A0) * Math.max(0.004, f);
    let zone = g.zones ? (g.zones.find(([lo, hi]) => v >= lo && v < hi) || g.zones[v < g.zones[0][0] ? 0 : g.zones.length - 1])[2] : null;
    if (g.bad && row && g.bad(row)) zone = 'bad';
    const col = zone ? ZC[zone] : (g.color || '#ff8a3c');
    va.setAttribute('d', arc(34, A0, a)); va.setAttribute('stroke', col); va.style.filter = `drop-shadow(0 0 3px ${col})`;
    tv.textContent = g.zeroText && v <= 0 ? g.zeroText : (g.log && v > 0 && v < 0.01 ? v.toExponential(0) : (+v).toFixed(g.dec)); tv.style.color = zone === 'bad' ? ZC.bad : '';
  }
  function hud(row) { for (const g of GAUGES) setGauge(g, row ? g.val(row) : null, row); $('#hudTime').textContent = row && row.t_h != null ? `t = ${fmt(row.t_h, 1)} h` : ''; }
  function ticker(row, live) {
    $('#tkDot').classList.toggle('live', !!live);
    if (!row) { $('#tkText').textContent = 'Ready. Set the recipe and press Run.'; return; }
    const py = Object.keys(row).find(k => /^pyro_.*_K$/.test(k) && /top/.test(k)) || Object.keys(row).find(k => /^pyro_.*_K$/.test(k));
    const bits = [`<b>${row.stage || 'Steady'}</b>`, row.t_h != null ? `t ${fmt(row.t_h, 1)} h` : null, py ? `pyrometer ${fmt(row[py] - 273.15, 0)} °C` : null, row.P_Pa != null ? `${fmt(row.P_Pa / 133.322, row.P_Pa < 1333 ? 1 : 0)} Torr` : null, row.generator_W != null ? `${fmt(row.generator_W / 1e3, 1)} kW` : null, row.rate_center_mm_h != null ? `${fmt(row.rate_center_mm_h, 2)} mm/h` : null];
    $('#tkText').innerHTML = bits.filter(Boolean).join(' &nbsp;·&nbsp; ');
  }
  function toast(msg, kind = '') { const el = document.createElement('div'); el.className = 'toast ' + kind; el.textContent = msg; const box = $('#toasts'); box.prepend(el); while (box.children.length > 4) box.lastChild.remove(); setTimeout(() => { el.style.transition = 'opacity .6s'; el.style.opacity = '0'; setTimeout(() => el.remove(), 650); }, 5200); }
  function events(row) {
    const p = P.prev || {};
    if (row.stage && row.stage !== p.stage) toast({ 'Heat-up': 'Heat-up: the coil is driving the crucible toward the setpoint', 'Pump-down': 'Pump-down: argon pressure falling to the growth pressure', Growth: 'Growth: vapour is crossing to the seed', 'Growth 2': 'Second growth step', 'Cool-down': 'Cool-down: pressure back up, growth stops', Off: 'Power off' }[row.stage] || row.stage);
    if (row.sigma_v_center != null && p.sigma_v_center == null) toast('Sublimation started: the source is evaporating', '');
    if (row.faces_C_rich > 0 && !(p.faces_C_rich > 0)) toast(`Front turned carbon-rich: graphite inclusion risk (${row.faces_C_rich} front cells)`, 'bad');
    if (row.faces_Si_rich > 0 && !(p.faces_Si_rich > 0)) toast(`Front turned silicon-rich: Si droplet risk (${row.faces_Si_rich} front cells)`, 'bad');
    const mg = r => Math.max(r.margin_4H || 0, r.margin_6H || 0, r.margin_3C || 0);
    if (mg(row) >= 0.5 && !(mg(p) >= 0.5)) toast(`Facet supersaturation at ${(100 * mg(row)).toFixed(0)} % of the 2D-nucleation onset`, 'warn');
    if (mg(row) >= 1 && !(mg(p) >= 1)) toast('Facet above the 2D-nucleation onset: islands and foreign polytypes likely', 'bad');
    if ((row.facet_diameter_mm || 0) > 0 && !((p.facet_diameter_mm || 0) > 0) && row.stage && row.stage.startsWith('Growth')) toast(`A (000-1) facet opened: ${row.facet_diameter_mm.toFixed(0)} mm, ${(row.facet_offset_mm || 0).toFixed(0)} mm off-centre`, '');
    if ((row.S_edge_max || 0) >= 1.43 && !((p.S_edge_max || 0) >= 1.43)) toast('Seed edge above the Yang onset (S ≥ 1.43): polycrystalline rim risk', 'bad');
    if (row.rate_center_mm_h > 0 && row.rate_edge_mm_h > row.rate_center_mm_h && !(p.rate_edge_mm_h > p.rate_center_mm_h)) toast('Front turning concave: the edge grows faster than the centre', 'warn');
    for (const m of [5, 10, 15, 20, 30]) if ((row.thickness_center_mm || 0) >= m && !P.milestones.has(m)) { P.milestones.add(m); toast(`${m} mm of crystal grown`, 'good'); }
    const gf = 100 * (row.source_graphitized_frac || 0);
    for (const [m, txt, kind] of [[25, 'Source 25 % graphitized: the hot rim of the powder is turning to carbon', 'warn'], [50, 'Source half graphitized: vapour turns Si-poor as the carbon skeleton grows', 'warn'], [75, 'Source 75 % graphitized: supply is running out', 'bad']])
      if (gf >= m && !P.milestones.has('g' + m)) { P.milestones.add('g' + m); toast(txt, kind); }
    if ((row.source_porosity_min || 1) <= 0.36 && !P.milestones.has('dense')) { P.milestones.add('dense'); toast('A recrystallized, densified layer has formed in the source (porosity ≈ 35 %)', 'warn'); }
    if ((row.poly_faces_nucleated || 0) > 0 && !((p.poly_faces_nucleated || 0) > 0)) toast(`Polycrystal nucleated on ${row.poly_faces_nucleated} graphite faces (siliconized walls, holder, plate)`, 'warn');
    for (const m of [1, 10, 25, 50]) if ((row.poly_cells || 0) >= m && !P.milestones.has('pc' + m)) { P.milestones.add('pc' + m); toast(m === 1 ? 'Polycrystal crust has filled its first cavity cell' : `Polycrystal crust now fills ${m} cavity cells`, m >= 25 ? 'bad' : 'warn'); }
    if ((row.poly_seed_edge_mm || 0) >= 1 && !P.milestones.has('pe1')) { P.milestones.add('pe1'); toast(`Polycrystal at the seed edge is ${row.poly_seed_edge_mm.toFixed(1)} mm thick: it can grow into the boule rim`, 'bad'); }
    P.prev = row;
  }
  function stageList() {
    const R = Object.assign({}, FU.RECIPE_DEFAULTS, S.cur.spec.recipe || {});
    if (R.points) return [{ name: 'Recipe', t: FU.recipeDuration(R), c: '#1b2a3a' }];
    return [{ name: 'Heat-up', t: R.tHeat, c: '#3a1d0e' }, { name: 'Hold', t: R.tHold || 0, c: '#2b2440' }, { name: 'Pump', t: R.tPump, c: '#16304a' }, { name: 'Growth', t: R.tGrow, c: '#0f4434' }, { name: 'Growth 2', t: R.tGrow2 || 0, c: '#145a45' }, { name: 'Cool-down', t: R.tCool, c: '#1e2732' }].filter(s => s.t > 0);
  }
  function renderStages() {
    const st = stageList(), tot = st.reduce((a, s) => a + s.t, 0); let x = 0;
    $('#stages').innerHTML = st.map(s => { const w = 100 * s.t / tot, h = `<i style="left:${x}%;width:${w}%;background:${s.c}">${w > 7 ? s.name : ''}</i>`; x += w; return h; }).join('') + '<div class="done" id="tlDone"></div><div class="head" id="tlHead" style="left:0"></div>';
    P.total = tot;
  }
  function playhead(t) { if (!P.total) return; const f = Math.max(0, Math.min(1, t / P.total)); const h = $('#tlHead'), d = $('#tlDone'); if (h) h.style.left = `calc(${100 * f}% - 1px)`; if (d) d.style.width = `${100 * f}%`; $('#tlTime').textContent = `${fmt(t, 1)} / ${fmt(P.total, 1)} h`; }
  function geoPayload() {
    const g = S.grid, geo = S.geo, mats = [...new Set(geo.material)].sort(), code = new Map(mats.map((m, k) => [m, k]));
    return { rf_mm: Array.from(g.rf), zf_mm: Array.from(g.zf), NR: g.NR, NZ: g.NZ, materials: mats, material_index: geo.material.map(m => code.get(m)), region: Array.from(g.region) };
  }
  function coldFrame() { const n = S.grid.NR * S.grid.NZ; return { t_h: 0, T_K: new Array(n).fill(300), boule_mm: new Array(S.grid.NR).fill(0) }; }
  function onFurnace(soft) {
    syncConsole(); renderStages(); playhead(0);
    if (!P.scene || !S.geo) return;
    if (soft && P.geoKey === keyOf()) return;
    P.geoKey = keyOf();
    P.scene.setGeometry(geoPayload(), S.geo.role.slice());
    const r = S.cur.result;
    if (r && r.fields && r.fields.length) { setupReplay(); showIndex(r.fields.length - 1); }
    else { P.scene.setFrame(coldFrame()); P.scene.vapourOn = false; P.scene.setPower(0); hud(null); ticker(null); $('#scrub').disabled = true; $('#tlPlay').disabled = true; }
  }
  function keyOf() { return S.grid ? `${S.cur.name}|${S.grid.NR}x${S.grid.NZ}|${S.geo.material.join('').length}|${JSON.stringify(S.cur.spec.regions || []).length}` : ''; }
  function syncConsole() {
    const R = Object.assign({}, FU.RECIPE_DEFAULTS, S.cur.spec.recipe || {}), sh = (S.cur.spec.coil || {}).shift_mm || 0;
    $('#rT').value = R.Tset; $('#rP').value = sliderFromP(R.Pgrow); $('#rG').value = R.tGrow; $('#rC').value = sh; $('#rPlate').checked = !!(S.cur.spec.process || {}).porous_plate; labels();
    $('#cName').textContent = S.cur.name.length > 26 ? S.cur.name.slice(0, 25) + '…' : S.cur.name;
  }
  function labels() { const p = pFromSlider(+$('#rP').value); $('#vT').textContent = `${$('#rT').value} °C`; $('#vP').textContent = `${(p / 133.322).toFixed(p < 1333 ? 2 : 0)} Torr · ${p.toFixed(0)} Pa`; $('#vG').textContent = `${(+$('#rG').value).toFixed(1)} h`; const c = +$('#rC').value; $('#vC').textContent = `${c > 0 ? '+' : ''}${c} mm`; }
  function fromConsole(e) {
    const R = S.cur.spec.recipe = S.cur.spec.recipe || {}; R.Tset = +$('#rT').value; if (R.Tset2 == null || e && e.target.id === 'rT') R.Tset2 = R.Tset2 != null ? R.Tset2 : R.Tset;
    R.Pgrow = Math.round(pFromSlider(+$('#rP').value)); R.tGrow = +$('#rG').value; S.cur.spec.coil = S.cur.spec.coil || {}; S.cur.spec.coil.shift_mm = +$('#rC').value;
    const pr = S.cur.spec.process = S.cur.spec.process || {}; if ($('#rPlate').checked) pr.porous_plate = pr.porous_plate || { gap_mm: 10, thickness_mm: 3, porosity: 0.4 }; else delete pr.porous_plate;
    labels(); renderStages(); renderRecipe(); renderSettings(); $('#st_T').value = R.Tset; $('#st_P').value = R.Pgrow;
  }
  function live(f, row, snap) {
    $('#playBar').style.width = `${(100 * f).toFixed(1)}%`; $('#playStatus').textContent = `${(100 * f).toFixed(0)} % simulated`;
    hud(row); ticker(row, true); events(row); playhead(row.t_h || 0);
    if (P.scene) { const Pm = (S.cur.spec.coil.max_power_W ?? 49500) * (S.cur.spec.coil.efficiency ?? 0.58); P.scene.setPower(row.power_W / Pm); P.scene.vapourOn = row.sigma_v_center != null; P.scene.vapourRate = Math.max(0.25, Math.min(2.5, (row.rate_center_mm_h || 0) / 0.4)); if (snap) P.scene.setFrame(snap); }
  }
  function setupReplay() { const r = S.cur.result || S.result; const n = r ? r.fields.length : 0; $('#scrub').max = Math.max(0, n - 1); $('#scrub').disabled = n < 2; $('#tlPlay').disabled = n < 2; }
  function rowAt(t) { const sr = (S.cur.result || S.result).series; let best = sr[0]; for (const r of sr) if (Math.abs(r.t_h - t) < Math.abs(best.t_h - t)) best = r; return best; }
  function showIndex(k) {
    const r = S.cur.result || S.result; if (!r || !r.fields.length) return; const fr = r.fields[k], row = rowAt(fr.t_h);
    $('#scrub').value = k; if (P.scene) { P.scene.setFrame(fr); P.scene.vapourOn = row.sigma_v_center != null && !!fr.p_Pa; const Pm = (S.cur.spec.coil.max_power_W ?? 49500) * (S.cur.spec.coil.efficiency ?? 0.58); P.scene.setPower((fr.power_W ?? row.power_W) / Pm); P.scene.vapourRate = Math.max(0.25, Math.min(2.5, (row.rate_center_mm_h || 0) / 0.4)); }
    hud(row); ticker(row, false); playhead(fr.t_h); Views.setTime(fr.t_h);
  }
  function done() {
    const r = S.cur.result || S.result; if (!r) return; setupReplay(); const s = r.summary;
    $('#playBar').style.width = '100%'; $('#playStatus').textContent = `Done in ${fmt(s.runtime_s, 1)} s. Scrub or replay the run below.`;
    const clean = s.expected_2D_nuclei_total < 0.05 && !s.hours_with_C_rich_front && !s.hours_with_Si_rich_front;
    toast(`${clean ? 'Clean run' : 'Run finished'}: ${fmt(s.final_thickness_center_mm, 1)} mm at the centre, ${fmt(s.final_thickness_edge_mm, 1)} mm at the edge${clean ? ', no inclusion or polytype flags' : ''}`, clean ? 'good' : 'warn');
    $('#tkDot').classList.remove('live');
    // stay on the frame with the most growth activity (end of growth)
    let k = r.fields.length - 1; for (let q = r.fields.length - 1; q >= 0; q--) { const st = rowAt(r.fields[q].t_h).stage || ''; if (r.fields[q].p_Pa && st.startsWith('Growth')) { k = q; break; } } Views.onResult(); showIndex(k);
  }
  async function steadyPlay() {
    if (S.busy || !S.geo) return; S.busy = true; $('#playSteady').disabled = true; $('#playStatus').textContent = 'solving the steady state…';
    try {
      const R = S.cur.spec.recipe || {}, T = R.Tset ?? 2050, Pa = R.Pgrow ?? 267; const st = await steadyCall(S.cur.spec, T, Pa); S.steady = st;
      const f = st.front || [], f0 = f[0] || {}, f1 = f[f.length - 1] || {}, mx = (k) => Math.max(...f.map(x => x[k]));
      const kin = PH.kinParams(), L = 2.51325e-10 / Math.tan(((S.cur.spec.process || {}).offcut_deg ?? 4) * Math.PI / 180);
      let rate1h = 0; f.forEach((x, i) => { const a = i ? (x.r_mm + f[i - 1].r_mm) / 2 : 0, b = i < f.length - 1 ? (x.r_mm + f[i + 1].r_mm) / 2 : x.r_mm; const lk = PH.localKinetics(Math.max(0, x.sigma_v), x.T_K, L, kin); rate1h += (lk.rates['4H'] + lk.rates['6H'] + lk.rates['3C']) * Math.PI * ((b * 1e-3) ** 2 - (a * 1e-3) ** 2) * 3600; });
      const row = { stage: 'Steady', seed_T_K: f.length ? f.reduce((a, x) => a + x.T_K, 0) / f.length : null, rate_center_mm_h: f0.rate_mm_h, rate_edge_mm_h: f1.rate_mm_h, thickness_center_mm: 0, sigma_v_center: f0.sigma_v, expected_nuclei_so_far: rate1h,
        a_Si_max: f.length ? mx('a_Si') : null, a_C_max: f.length ? mx('a_C') : null, faces_C_rich: f.filter(x => x.regime === 'C-rich').length, Si_wall_uptake_mol_s: st.balance ? st.balance.Si.wall : null, generator_W: st.generator_W, P_Pa: Pa, power_W: st.power_W };
      for (const [k, v] of Object.entries(st.pyrometers || {})) row[`pyro_${k}_K`] = v;
      if (P.scene) { P.scene.setFrame(st.fields); P.scene.vapourOn = f.length > 0; P.scene.vapourRate = Math.max(0.25, Math.min(2.5, (f0.rate_mm_h || 0) / 0.4)); const Pm = (S.cur.spec.coil.max_power_W ?? 49500) * (S.cur.spec.coil.efficiency ?? 0.58); P.scene.setPower(st.power_W / Pm); }
      hud(row); ticker(row, false); $('#hudTime').textContent = 'steady state';
      $('#playStatus').textContent = `Steady state: ${fmt(st.generator_W / 1e3, 1)} kW at the generator, ${fmt(f0.rate_mm_h, 2)} mm/h at the centre.`;
      renderFurnacePage(); Views.onResult();
    } catch (e) { $('#playStatus').textContent = 'error: ' + e.message.split('\n')[0]; }
    S.busy = false; $('#playSteady').disabled = false;
  }
  function init() {
    try { if (!window.THREE || !window.SiCScene3D) throw new Error('no three'); const t = document.createElement('canvas'); if (!(t.getContext('webgl2') || t.getContext('webgl'))) throw new Error('no webgl'); P.scene = SiCScene3D.create($('#stage')); }
    catch (e) { $('#nogl').style.display = 'flex'; P.scene = null; }
    buildGauges(); hud(null);
    ['#rT', '#rP', '#rG', '#rC', '#rPlate'].forEach(s => { $(s).oninput = labels; $(s).onchange = fromConsole; });
    $('#playRun').onclick = () => { fromConsole(); P.prev = null; P.milestones = new Set(); if (P.scene) { P.scene.setFrame(coldFrame()); } doRun(); };
    $('#playSteady').onclick = () => { fromConsole(); steadyPlay(); };
    $('#scrub').oninput = e => { stopReplay(); showIndex(+e.target.value); };
    $('#tlPlay').onclick = () => { if (P.playTimer) { stopReplay(); return; } const r = S.cur.result || S.result; if (!r) return; let k = +$('#scrub').value; if (k >= r.fields.length - 1) k = 0; $('#tlPlay').textContent = '❚❚';
      P.playTimer = setInterval(() => { if (k >= r.fields.length - 1) { stopReplay(); return; } showIndex(++k); }, 260); };
  }
  function stopReplay() { clearInterval(P.playTimer); P.playTimer = null; $('#tlPlay').textContent = '▶'; }
  return { init, onFurnace, syncConsole, live, done, hud, get scene() { return P.scene; } };
})();
