// Runs the browser engine on a furnace spec and prints a JSON summary (used by tests/test_reactor_studio.py).
const fs = require('fs'), path = require('path');
const root = path.resolve(__dirname, '..', '..');
const EN = require(path.join(root, 'studio/src/engine/engine.js'));
const GE = require(path.join(root, 'studio/src/engine/geometry.js'));
const name = process.argv[2], spec = JSON.parse(fs.readFileSync(name));
if (spec.geometry.dxf) spec.geometry.dxf_text = fs.readFileSync(path.join(path.dirname(name), spec.geometry.dxf), 'utf8');
const g = GE.regionGridFor(spec);
const { F } = EN.prepare(spec);
F.steady((spec.recipe || {}).Tset ?? 2050, (spec.recipe || {}).Pgrow ?? 267);
const tr = EN.solveTransport(F);
console.log(JSON.stringify({ NR: g.NR, NZ: g.NZ, regions: g.info.length, load_W: F.P, top_K: F.pyrometer('top'),
  front_T: tr.front.map(f => f.T_K), front_sigma: tr.front.map(f => f.sigma_v), front_rate: tr.front.map(f => f.rate_mm_h), front_aC: tr.front.map(f => f.a_C), si_wall: tr.balance.Si.wall }));
