// SiC Growth Studio — geometry: DXF reader, region detection, furnace spec resolution.
// Line-for-line port of sic_pvt/reactor/{dxf,regions,spec}.py (tests/js/parity.test.mjs checks they agree).
(function (root) {
'use strict';
const UNIT_MM = { 0: 1, 1: 25.4, 2: 304.8, 4: 1, 5: 10, 6: 1000, 8: 2.54e-5, 9: 0.0254, 10: 914.4, 14: 100 };

// ------------------------------------------------------------------ DXF
function pairs(text) {
  const L = text.split(/\r?\n/), out = [];
  for (let i = 0; i + 1 < L.length; i += 2) { const c = parseInt(L[i].trim(), 10); if (!Number.isNaN(c)) out.push([c, L[i + 1].trim()]); }
  return out;
}
function bulgePts(p0, p1, bulge, tol) {
  if (Math.abs(bulge) < 1e-12) return [p1];
  const [x0, y0] = p0, [x1, y1] = p1, chord = Math.hypot(x1 - x0, y1 - y0);
  if (chord === 0) return [p1];
  const th = 4 * Math.atan(bulge), R = chord / (2 * Math.sin(Math.abs(th) / 2));
  const mx = (x0 + x1) / 2, my = (y0 + y1) / 2, d = Math.sqrt(Math.max(R * R - (chord / 2) ** 2, 0));
  const nx = -(y1 - y0) / chord, ny = (x1 - x0) / chord, sg = (bulge > 0) === (Math.abs(th) < Math.PI) ? 1 : -1;
  const cx = mx + sg * d * nx, cy = my + sg * d * ny, a0 = Math.atan2(y0 - cy, x0 - cx);
  const n = Math.max(2, Math.ceil(Math.abs(th) / (2 * Math.acos(Math.max(-1, 1 - tol / Math.max(R, 1e-9))))));
  const out = []; for (let k = 1; k < n; k++) out.push([cx + R * Math.cos(a0 + th * k / n), cy + R * Math.sin(a0 + th * k / n)]);
  out.push(p1); return out;
}
function arcPts(cx, cy, r, a0d, a1d, tol) {
  const a0 = a0d * Math.PI / 180; let a1 = a1d * Math.PI / 180; while (a1 <= a0) a1 += 2 * Math.PI;
  const sw = a1 - a0, n = Math.max(2, Math.ceil(sw / (2 * Math.acos(Math.max(-1, 1 - tol / Math.max(r, 1e-9))))));
  const out = []; for (let k = 0; k <= n; k++) out.push([cx + r * Math.cos(a0 + sw * k / n), cy + r * Math.sin(a0 + sw * k / n)]); return out;
}
function expandBulges(v, b, closed, tol) {
  if (!v.length) return []; const out = [v[0]], m = v.length, last = closed ? m : m - 1;
  for (let k = 0; k < last; k++) out.push(...bulgePts(v[k], v[(k + 1) % m], b[k], tol));
  if (closed && out.length > 1 && out[out.length - 1][0] === out[0][0] && out[out.length - 1][1] === out[0][1]) out.pop();
  return out;
}
function parseEntities(P, tol) {
  const ents = []; let i = 0; const n = P.length;
  while (i < n) {
    const [c, v] = P[i]; if (c !== 0) { i++; continue; }
    let j = i + 1; const rec = []; while (j < n && P[j][0] !== 0) rec.push(P[j++]);
    const g = new Map(rec.map(([a, b]) => [a, b])), layer = g.has(8) ? g.get(8) : '0', num = (k, d = 0) => g.has(k) ? parseFloat(g.get(k)) : d;
    if (v === 'LINE') ents.push(['poly', layer, [[num(10), num(20)], [num(11), num(21)]], false]);
    else if (v === 'LWPOLYLINE') {
      const flags = num(70); const verts = [], bul = []; let cur = null;
      for (const [a, b] of rec) { if (a === 10) { cur = [parseFloat(b), 0]; verts.push(cur); bul.push(0); } else if (a === 20 && cur) cur[1] = parseFloat(b); else if (a === 42 && bul.length) bul[bul.length - 1] = parseFloat(b); }
      ents.push(['poly', layer, expandBulges(verts, bul, !!(flags & 1), tol), !!(flags & 1)]);
    } else if (v === 'POLYLINE') {
      const flags = num(70); const verts = [], bul = []; let k = j;
      while (k < n) {
        const [a, b] = P[k];
        if (a === 0 && b === 'VERTEX') { let m = k + 1; const vr = new Map(); while (m < n && P[m][0] !== 0) { vr.set(P[m][0], P[m][1]); m++; } verts.push([parseFloat(vr.get(10) || 0), parseFloat(vr.get(20) || 0)]); bul.push(parseFloat(vr.get(42) || 0)); k = m; }
        else if (a === 0 && b === 'SEQEND') { k++; while (k < n && P[k][0] !== 0) k++; break; } else k++;
      }
      ents.push(['poly', layer, expandBulges(verts, bul, !!(flags & 1), tol), !!(flags & 1)]); j = k;
    } else if (v === 'ARC') ents.push(['poly', layer, arcPts(num(10), num(20), num(40), num(50), num(51, 360), tol), false]);
    else if (v === 'CIRCLE') { const p = arcPts(num(10), num(20), num(40), 0, 360, tol); p.pop(); ents.push(['poly', layer, p, true]); }
    else if (v === 'INSERT') ents.push(['insert', layer, [g.get(2) || '', num(10), num(20), num(41, 1), num(42, 1), num(50)], false]);
    i = j;
  }
  return ents;
}
function readDxf(text, opts = {}) {
  const axis = opts.axis_x_mm || 0, arcTol = opts.arc_tol_mm || 0.05, P = pairs(text), warnings = [];
  let units = 4; for (let k = 0; k < P.length - 1; k++) if (P[k][0] === 9 && P[k][1] === '$INSUNITS') { units = parseInt(P[k + 1][1], 10); break; }
  const mm = opts.scale || UNIT_MM[units] || 1; if (!(units in UNIT_MM) && !opts.scale) warnings.push(`unknown $INSUNITS=${units}; assuming millimetres`);
  const sections = {}, blocks = {};
  for (let k = 0; k < P.length; k++) if (P[k][0] === 0 && P[k][1] === 'SECTION' && k + 1 < P.length) {
    const name = P[k + 1][1]; let m = k + 2; const body = []; while (m < P.length && !(P[m][0] === 0 && P[m][1] === 'ENDSEC')) body.push(P[m++]); sections[name] = body; k = m;
  }
  if (sections.BLOCKS) { const B = sections.BLOCKS; for (let m = 0; m < B.length; m++) if (B[m][0] === 0 && B[m][1] === 'BLOCK') {
    let name = ''; for (let q = m + 1; q < Math.min(B.length, m + 20); q++) if (B[q][0] === 2) { name = B[q][1]; break; }
    let q = m + 1; while (q < B.length && B[q][0] !== 0) q++; const st = q; while (q < B.length && !(B[q][0] === 0 && B[q][1] === 'ENDBLK')) q++; blocks[name] = B.slice(st, q); m = q; } }
  const flat = (pp, ox = 0, oy = 0, sx = 1, sy = 1, depth = 0) => {
    const out = [];
    for (const [kind, layer, data, closed] of parseEntities(pp, arcTol / Math.max(mm, 1e-12))) {
      if (kind === 'poly') out.push([layer, data.map(([x, y]) => [ox + sx * x, oy + sy * y]), closed]);
      else if (kind === 'insert' && depth < 4) { const [name, ix, iy, isx, isy, rot] = data; if (Math.abs(rot) > 1e-9) warnings.push(`INSERT '${name}' is rotated; rotation ignored`); if (blocks[name]) out.push(...flat(blocks[name], ox + sx * ix, oy + sy * iy, sx * isx, sy * isy, depth + 1)); }
    }
    return out;
  };
  const segs = [], layers = [], loops = [];
  for (const [layer, pts, closed] of flat(sections.ENTITIES || [])) {
    const Q = pts.map(([x, y]) => [x * mm - axis, y * mm]);
    if (closed && Q.length >= 3) loops.push({ pts: Q, layer });
    const seq = closed ? [...Q, Q[0]] : Q;
    for (let k = 0; k + 1 < seq.length; k++) { const a = seq[k], b = seq[k + 1]; if (Math.hypot(b[0] - a[0], b[1] - a[1]) < 1e-9) continue; const c = clipLeft(a, b); if (c) { segs.push(c); layers.push(layer); } }
  }
  if (!segs.length) throw new Error('no usable geometry in the DXF (need LINE/LWPOLYLINE/POLYLINE/ARC/CIRCLE right of the axis)');
  return { segments: segs, layers, loops, units_mm: mm, warnings };
}
function clipLeft(a, b, eps = 1e-9) {
  let [x0, y0] = a, [x1, y1] = b;
  if (x0 < -eps && x1 < -eps) return null;
  if (x0 < -eps || x1 < -eps) { const t = (0 - x0) / (x1 - x0), ym = y0 + t * (y1 - y0); if (x0 < -eps) { x0 = 0; y0 = ym; } else { x1 = 0; y1 = ym; } }
  return [Math.max(0, x0), y0, Math.max(0, x1), y1];
}

// ------------------------------------------------------------------ regions
function mergeSorted(vals, tol) { const v = Float64Array.from(vals).sort(); const out = []; for (const x of v) if (!out.length || x - out[out.length - 1] > tol) out.push(x); return out; }
function refine(lines, h) { const out = [lines[0]]; for (let k = 0; k + 1 < lines.length; k++) { const a = lines[k], b = lines[k + 1], n = Math.max(1, Math.ceil((b - a) / h - 1e-9)); for (let s = 1; s <= n; s++) out.push(a + (b - a) * s / n); } return out; }
function searchsorted(a, v, right = false) { let lo = 0, hi = a.length; while (lo < hi) { const m = (lo + hi) >> 1; if (right ? a[m] <= v : a[m] < v) lo = m + 1; else hi = m; } return lo; }
function snapSegments(segs, tol) {
  const S = segs.map(s => s.slice());
  for (const cols of [[0, 2], [1, 3]]) {
    const merged = mergeSorted(S.flatMap(s => [s[cols[0]], s[cols[1]]]), tol);
    for (const s of S) for (const c of cols) {
      let idx = Math.min(merged.length - 1, searchsorted(merged, s[c])); const lo = Math.max(0, idx - 1);
      const pick = Math.abs(merged[lo] - s[c]) < Math.abs(merged[idx] - s[c]) ? lo : idx;
      if (Math.abs(merged[pick] - s[c]) <= tol) s[c] = merged[pick];
    }
  }
  return S;
}
function intersects(px, py, qx, qy, ax, ay, bx, by, eps = 1e-12) {
  const o = (ux, uy, vx, vy, wx, wy) => (vx - ux) * (wy - uy) - (vy - uy) * (wx - ux);
  const d1 = o(ax, ay, bx, by, px, py), d2 = o(ax, ay, bx, by, qx, qy), d3 = o(px, py, qx, qy, ax, ay), d4 = o(px, py, qx, qy, bx, by);
  if (d1 * d2 < -eps && d3 * d4 < -eps) return true;
  const on = (ux, uy, vx, vy, wx, wy, d) => Math.abs(d) <= eps && Math.min(ux, vx) - 1e-9 <= wx && wx <= Math.max(ux, vx) + 1e-9 && Math.min(uy, vy) - 1e-9 <= wy && wy <= Math.max(uy, vy) + 1e-9;
  return on(ax, ay, bx, by, px, py, d1) || on(ax, ay, bx, by, qx, qy, d2) || on(px, py, qx, qy, ax, ay, d3) || on(px, py, qx, qy, bx, by, d4);
}
function dropFrame(segs, tol = 1e-6, ratio = 4) {
  let keep = segs.map(s => !(s[0] <= tol && s[2] <= tol));
  for (let it = 0; it < 3; it++) {
    const T = segs.filter((_, k) => keep[k]); const xs = T.flatMap(s => [s[0], s[2]]), ys = T.flatMap(s => [s[1], s[3]]);
    const r0 = Math.min(...xs), z0 = Math.min(...ys), r1 = Math.max(...xs), z1 = Math.max(...ys);
    const on = T.map(s => (Math.abs(s[0] - s[2]) <= tol && (Math.abs(s[0] - r1) <= tol || (Math.abs(s[0] - r0) <= tol && r0 > tol))) || (Math.abs(s[1] - s[3]) <= tol && (Math.abs(s[1] - z0) <= tol || Math.abs(s[1] - z1) <= tol)));
    const rest = T.filter((_, k) => !on[k]); if (rest.length < 3) break;
    const rx = rest.flatMap(s => [s[0], s[2]]), ry = rest.flatMap(s => [s[1], s[3]]);
    const aAll = (r1 - r0) * (z1 - z0), aRest = (Math.max(...rx) - Math.min(...rx)) * (Math.max(...ry) - Math.min(...ry));
    if (aRest <= 0 || aAll / aRest < ratio) break;
    const idx = keep.map((k, i) => k ? i : -1).filter(i => i >= 0); idx.forEach((gi, q) => { if (on[q]) keep[gi] = false; });
  }
  const out = segs.filter((_, k) => keep[k]); return { segments: out, dropped: segs.length - out.length };
}
function buildRegionGrid(segments, opts = {}) {
  const tol = opts.tol_mm ?? 0.05, mc = opts.max_cell_mm ?? [4, 4], margin = opts.margin_mm ?? 6;
  const [hr, hz] = Array.isArray(mc) ? mc : [mc, mc];
  const S = snapSegments(segments, tol);
  const rL = [], zL = [];
  for (const s of S) { const v = Math.abs(s[0] - s[2]) <= tol, h = Math.abs(s[1] - s[3]) <= tol; if (v) rL.push(s[0]); if (h) zL.push(s[1]); if (!v && !h) { rL.push(s[0], s[2]); zL.push(s[1], s[3]); } }
  const rmax = Math.max(...S.flatMap(s => [s[0], s[2]])), zmin = Math.min(...S.flatMap(s => [s[1], s[3]])), zmax = Math.max(...S.flatMap(s => [s[1], s[3]]));
  rL.push(0, rmax + margin); zL.push(zmin - margin, zmax + margin); if (opts.extra_z) zL.push(...opts.extra_z); if (opts.extra_r) rL.push(...opts.extra_r);
  const rf = refine(mergeSorted(rL.filter(v => v >= 0 && v <= rmax + margin), tol), hr), zf = refine(mergeSorted(zL, tol), hz);
  const NR = rf.length - 1, NZ = zf.length - 1;
  const rc = new Float64Array(NR), zc = new Float64Array(NZ); for (let i = 0; i < NR; i++) rc[i] = (rf[i] + rf[i + 1]) / 2; for (let j = 0; j < NZ; j++) zc[j] = (zf[j] + zf[j + 1]) / 2;
  const wallE = new Uint8Array(NZ * (NR - 1)), wallN = new Uint8Array((NZ - 1) * NR);
  for (const [r0, z0, r1, z1] of S) {
    const loR = Math.min(r0, r1), hiR = Math.max(r0, r1), loZ = Math.min(z0, z1), hiZ = Math.max(z0, z1);
    let i0 = Math.max(0, searchsorted(rc, loR) - 1), i1 = Math.min(NR - 1, searchsorted(rc, hiR) + 1), j0 = Math.max(0, searchsorted(zc, loZ) - 1), j1 = Math.min(NZ, searchsorted(zc, hiZ) + 1);
    for (let j = j0; j < j1; j++) for (let i = i0; i < i1; i++) if (i + 1 < NR && intersects(rc[i], zc[j], rc[i + 1], zc[j], r0, z0, r1, z1)) wallE[j * (NR - 1) + i] = 1;
    i0 = Math.max(0, searchsorted(rc, loR) - 1); i1 = Math.min(NR, searchsorted(rc, hiR) + 1); j0 = Math.max(0, searchsorted(zc, loZ) - 1); j1 = Math.min(NZ - 1, searchsorted(zc, hiZ) + 1);
    for (let j = j0; j < j1; j++) for (let i = i0; i < i1; i++) if (j + 1 < NZ && intersects(rc[i], zc[j], rc[i], zc[j + 1], r0, z0, r1, z1)) wallN[j * NR + i] = 1;
  }
  const region = new Int32Array(NZ * NR).fill(-1); let nid = 0; const stack = [];
  for (let j0 = 0; j0 < NZ; j0++) for (let i0 = 0; i0 < NR; i0++) {
    if (region[j0 * NR + i0] >= 0) continue; region[j0 * NR + i0] = nid; stack.push(j0 * NR + i0);
    while (stack.length) {
      const k = stack.pop(), j = (k / NR) | 0, i = k - j * NR;
      if (i + 1 < NR && !wallE[j * (NR - 1) + i] && region[k + 1] < 0) { region[k + 1] = nid; stack.push(k + 1); }
      if (i > 0 && !wallE[j * (NR - 1) + i - 1] && region[k - 1] < 0) { region[k - 1] = nid; stack.push(k - 1); }
      if (j + 1 < NZ && !wallN[j * NR + i] && region[k + NR] < 0) { region[k + NR] = nid; stack.push(k + NR); }
      if (j > 0 && !wallN[(j - 1) * NR + i] && region[k - NR] < 0) { region[k - NR] = nid; stack.push(k - NR); }
    }
    nid++;
  }
  const g = { rf, zf, rc: Array.from(rc), zc: Array.from(zc), NR, NZ, region, wallE, wallN, exterior: region[NZ * NR - 1], nRegions: nid };
  g.info = regionInfo(g);
  return g;
}
function cellOf(g, r, z) { return [Math.min(g.NZ - 1, Math.max(0, searchsorted(g.zf, z, true) - 1)), Math.min(g.NR - 1, Math.max(0, searchsorted(g.rf, r, true) - 1))]; }
function regionAt(g, r, z) { const [j, i] = cellOf(g, r, z); return g.region[j * g.NR + i]; }
function regionInfo(g) {
  const { NR, NZ, rf, zf, rc, zc, region } = g, out = [];
  const mask = new Uint8Array(NR * NZ);
  for (let id = 0; id < g.nRegions; id++) {
    let A = 0, cr = 0, cz = 0, n = 0, iMin = 1e9, iMax = -1, jMin = 1e9, jMax = -1, axis = false;
    for (let k = 0; k < NR * NZ; k++) { mask[k] = region[k] === id ? 1 : 0; if (!mask[k]) continue; const j = (k / NR) | 0, i = k - j * NR, a = (rf[i + 1] - rf[i]) * (zf[j + 1] - zf[j]); A += a; cr += a * rc[i]; cz += a * zc[j]; n++; iMin = Math.min(iMin, i); iMax = Math.max(iMax, i); jMin = Math.min(jMin, j); jMax = Math.max(jMax, j); if (i === 0) axis = true; }
    if (!n) continue; cr /= A; cz /= A;
    const d = depth(mask, NR, NZ); let best = -Infinity, bk = 0;
    for (let k = 0; k < NR * NZ; k++) if (mask[k]) { const j = (k / NR) | 0, i = k - j * NR, s = d[k] * 1e6 - ((rc[i] - cr) ** 2 + (zc[j] - cz) ** 2); if (s > best) { best = s; bk = k; } }
    const bj = (bk / NR) | 0, bi = bk - bj * NR;
    out.push({ id, cells: n, area_mm2: +A.toFixed(3), bbox: [rf[iMin], zf[jMin], rf[iMax + 1], zf[jMax + 1]], point: [+rc[bi].toFixed(4), +zc[bj].toFixed(4)], touches_axis: axis, exterior: id === g.exterior });
  }
  return out;
}
function depth(mask, NR, NZ, n = 3) {
  const d = Int32Array.from(mask); let cur = Uint8Array.from(mask);
  for (let it = 0; it < n; it++) {
    const er = Uint8Array.from(cur);
    for (let j = 0; j < NZ; j++) for (let i = 0; i < NR; i++) { const k = j * NR + i; if (!er[k]) continue;
      if (j > 0 && !cur[k - NR]) er[k] = 0; else if (j < NZ - 1 && !cur[k + NR]) er[k] = 0; else if (i > 0 && !cur[k - 1]) er[k] = 0; else if (i < NR - 1 && !cur[k + 1]) er[k] = 0;
      if (j === 0 || j === NZ - 1 || i === NR - 1) er[k] = 0; }
    for (let k = 0; k < d.length; k++) d[k] += er[k]; cur = er;
  }
  return d;
}
function neighbours(g) {
  const nb = new Map(), add = (p, q) => { if (!nb.has(p)) nb.set(p, new Set()); nb.get(p).add(q); };
  const { NR, NZ, region } = g;
  for (let j = 0; j < NZ; j++) for (let i = 0; i < NR; i++) { const k = j * NR + i, a = region[k];
    if (i + 1 < NR && region[k + 1] !== a) { add(a, region[k + 1]); add(region[k + 1], a); }
    if (j + 1 < NZ && region[k + NR] !== a) { add(a, region[k + NR]); add(region[k + NR], a); } }
  return nb;
}

// ------------------------------------------------------------------ spec
const LAYER_WORDS = [['coil', 'coil'], ['induct', 'coil'], ['felt', 'graphite_felt'], ['insul', 'graphite_felt'], ['powder', 'sic_powder'], ['source', 'sic_powder'], ['seed', 'sic_crystal'], ['crystal', 'sic_crystal'], ['quartz', 'quartz'], ['tac', 'tac'], ['porous', 'porous_graphite'], ['cavity', 'gas'], ['gas', 'gas'], ['graph', 'graphite'], ['crucible', 'graphite'], ['water', 'cold'], ['flange', 'cold']];
function guessRegions(g, loops = []) {
  const out = new Map(); for (const r of g.info) out.set(r.id, { id: r.id, point: r.point, material: 'graphite', role: '', label: '', guess: true });
  Object.assign(out.get(g.exterior), { material: 'ambient', guess: false, label: 'outside' });
  const nb = neighbours(g), body = g.info.filter(r => !r.exterior);
  const detached = body.filter(r => [...(nb.get(r.id) || [])].every(n => n === g.exterior));
  if (detached.length >= 2) { const a = detached.map(r => r.area_mm2).sort((x, y) => x - y), med = a.length % 2 ? a[(a.length - 1) / 2] : (a[a.length / 2 - 1] + a[a.length / 2]) / 2;
    for (const r of detached) if (Math.abs(r.area_mm2 - med) <= 0.25 * med) Object.assign(out.get(r.id), { material: 'coil', guess: false, label: 'coil turn' }); }
  for (const { pts, layer } of loops) { const w = LAYER_WORDS.find(([k]) => layer.toLowerCase().includes(k)); if (!w) continue;
    const cx = pts.reduce((s, p) => s + p[0], 0) / pts.length, cz = pts.reduce((s, p) => s + p[1], 0) / pts.length, rid = regionAt(g, cx, cz);
    if (rid !== g.exterior) Object.assign(out.get(rid), { material: w[1], guess: false, label: layer }); }
  const byId = new Map(g.info.map(r => [r.id, r]));
  for (const r of body) if (r.area_mm2 < 2 || r.cells <= 1) { const c = [...(nb.get(r.id) || [])].filter(n => n !== g.exterior && byId.get(n).area_mm2 >= 2); if (c.length) { const best = c.reduce((a, b) => byId.get(a).area_mm2 >= byId.get(b).area_mm2 ? a : b); out.get(r.id).inherit = best; out.get(r.id).label = 'sliver'; } }
  return [...out.values()].sort((a, b) => a.id - b.id);
}
function specSegments(spec) {
  const gm = spec.geometry || {};
  let segs;
  if (gm.segments) segs = gm.segments.map(s => s.slice());
  else if (gm.dxf_text) segs = readDxf(gm.dxf_text, { axis_x_mm: gm.axis_x_mm || 0 }).segments;
  else throw new Error('this furnace has no embedded geometry (segments or dxf_text)');
  if (gm.drop_frame !== false) segs = dropFrame(segs).segments;
  if (gm.extra_segments && gm.extra_segments.length) segs = segs.concat(gm.extra_segments.map(s => s.slice()));
  return segs;
}
function regionGridFor(spec) {
  const gm = spec.geometry || {}, segs = specSegments(spec), mc = (spec.grid && spec.grid.max_cell_mm) || [3.6, 4.2];
  let g = buildRegionGrid(segs, { tol_mm: gm.tol_mm ?? 0.05, max_cell_mm: mc });
  const h = +((spec.grid && spec.grid.cavity_max_dz_mm) ?? 1.5) || 0, zr = h > 0 ? cavityZRange(spec, g) : null;
  if (zr && zr[1] - zr[0] > h) { const n = Math.ceil((zr[1] - zr[0]) / h), extra = []; for (let k = 1; k < n; k++) extra.push(zr[0] + (zr[1] - zr[0]) * k / n); g = buildRegionGrid(segs, { tol_mm: gm.tol_mm ?? 0.05, max_cell_mm: mc, extra_z: extra }); }
  return g;
}
function cavityZRange(spec, g) {
  const mats = new Map(), roles = new Map();
  for (const e of spec.regions || []) { const rid = regionAt(g, e.point[0], e.point[1]); mats.set(rid, e.material); if (e.role) roles.set(rid, e.role); }
  let cav = [...roles].filter(([, ro]) => ro === 'growth_cavity').map(([r]) => r);
  if (!cav.length) { const nb = neighbours(g); for (const [r, ro] of roles) if (ro === 'seed') for (const n of nb.get(r) || []) if (mats.get(n) === 'gas') cav.push(n); }
  if (!cav.length) return null; const boxes = g.info.filter(r => cav.includes(r.id)).map(r => r.bbox);
  return [Math.min(...boxes.map(b => b[1])), Math.max(...boxes.map(b => b[3]))];
}
function resolve(spec, MATERIALS, grid) {
  const g = grid || regionGridFor(spec), rm = new Map([[g.exterior, 'ambient']]), rr = new Map(), problems = [];
  for (const e of spec.regions || []) {
    const rid = regionAt(g, e.point[0], e.point[1]); let mat = e.material || 'graphite';
    if (!MATERIALS[mat]) { problems.push(`unknown material '${mat}' at ${e.point}`); mat = 'graphite'; }
    if (rid === g.exterior && mat !== 'ambient') { problems.push(`region at ${e.point} is open to the outside (outline not closed?)`); continue; }
    rm.set(rid, mat); if (e.role) rr.set(rid, e.role);
  }
  const nb = neighbours(g), byId = new Map(g.info.map(r => [r.id, r]));
  for (const r of g.info) if (!rm.has(r.id)) {
    let c = [...(nb.get(r.id) || [])].filter(n => rm.has(n) && rm.get(n) !== 'coil' && rm.get(n) !== 'ambient');
    if (!c.length) c = [...(nb.get(r.id) || [])].filter(n => rm.has(n) && rm.get(n) !== 'coil');
    if ((r.area_mm2 < 2 || r.cells <= 2) && c.length) rm.set(r.id, rm.get(c.reduce((a, b) => byId.get(a).area_mm2 >= byId.get(b).area_mm2 ? a : b)));
    else { rm.set(r.id, 'graphite'); problems.push(`region ${r.id} at ${r.point} (${r.area_mm2.toFixed(0)} mm²) has no material; using graphite`); }
  }
  const N = g.NR * g.NZ, material = new Array(N), role = new Array(N);
  for (let k = 0; k < N; k++) { material[k] = rm.get(g.region[k]); role[k] = rr.get(g.region[k]) || ''; }
  if (!role.includes('seed')) problems.push("no region has role 'seed'");
  if (!role.includes('source')) problems.push("no region has role 'source'");
  if (!material.includes('coil')) problems.push("no coil regions (material 'coil')");
  if (![...rr.values()].includes('growth_cavity')) {
    let best = null; for (const [rid, ro] of rr) if (ro === 'seed') for (const n of nb.get(rid) || []) if (rm.get(n) === 'gas') { const a = byId.get(n).area_mm2; if (!best || a > best[1]) best = [n, a]; }
    if (best) { rr.set(best[0], 'growth_cavity'); for (let k = 0; k < N; k++) if (g.region[k] === best[0]) role[k] = 'growth_cavity'; }
    else problems.push('could not find the growth cavity (gas region touching the seed)');
  }
  return { grid: g, material, role, regionMaterial: rm, regionRole: rr, problems };
}
const API = { readDxf, dropFrame, buildRegionGrid, snapSegments, intersects, regionInfo, cellOf, regionAt, neighbours, guessRegions, specSegments, regionGridFor, resolve, searchsorted };
if (typeof module !== 'undefined' && module.exports) module.exports = API; else root.SiCGeom = API;
})(typeof self !== 'undefined' ? self : this);
