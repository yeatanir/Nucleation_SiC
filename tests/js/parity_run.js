// Short transient run in the browser engine; prints the nucleation-map summary (tests/test_reactor_studio.py).
const fs = require('fs'), path = require('path');
const root = path.resolve(__dirname, '..', '..');
const EN = require(path.join(root, 'studio/src/engine/engine.js'));
const name = process.argv[2], hours = +process.argv[3], every = +process.argv[4], spec = JSON.parse(fs.readFileSync(name));
if (spec.geometry.dxf) spec.geometry.dxf_text = fs.readFileSync(path.join(path.dirname(name), spec.geometry.dxf), 'utf8');
if (process.argv[5]) Object.assign(spec.recipe = spec.recipe || {}, JSON.parse(process.argv[5]));
const res = EN.runCase(spec, { hours, output_every_h: every, dt_s: 120 }), S = res.summary, h = res.nucleation_map.facet_history;
console.log(JSON.stringify({ n_out: res.series.length, t: res.series.map(r => r.t_h), thick: S.final_thickness_center_mm, edge: S.final_thickness_edge_mm,
  facet: h.map(x => x.facet_diameter_mm), lag: h.map(x => x.facet_lag_mm), margin: S.nucleation_margin_max, S_edge: S.edge_S_max, startup: S.startup,
  nuclei: S.expected_2D_nuclei_total, stages: res.series.map(r => r.stage),
  bed: Object.fromEntries(Object.entries(S).filter(([k]) => k.startsWith('final_source') || k.startsWith('final_poly') || k.startsWith('final_plate'))) }));
