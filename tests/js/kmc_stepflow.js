// Step-flow check for the Atoms window's KMC. A terrace of a step train is a strip that wraps all the way round the
// periodic y direction; anything else of three or more columns at one height is a 2D island. At the studio flux the
// surface keeps (almost) no islands; at the old flux (ln F/nu = -10) the terraces fill with them. Prints JSON.
const { createKMC } = require('../../studio/src/micro/kmc.js');
const NB = [[1, 0], [-1, 0], [0, 1], [0, -1], [1, -1], [-1, 1]];
function islands(W, Lx, Ly, Ns) {
  const t = W.tops(), seen = new Uint8Array(Lx * Ly); let n = 0;
  for (let s = 0; s < Lx * Ly; s++) {
    if (seen[s]) continue; const K0 = t[s], stack = [s], js = new Set(); let size = 0; seen[s] = 1;
    while (stack.length) { const q = stack.pop(), i = q % Lx, j = (q / Lx) | 0; size++; js.add(j);
      for (const [di, dj] of NB) { let ii = i + di, jj = (j + dj + Ly) % Ly, K = K0; if (ii >= Lx) { ii -= Lx; K = K0 - Ns; } else if (ii < 0) { ii += Lx; K = K0 + Ns; }
        const r = jj * Lx + ii; if (!seen[r] && t[r] === K && (K === K0)) { seen[r] = 1; stack.push(r); } } }
    if (js.size < Ly && size >= 3) n++;
  }
  return n;
}
function run(lnFD, ev, reps = 3) {
  const Lx = 48, Ly = 32, Ns = 4; let isl = 0, layers = 0;
  for (let k = 0; k < reps; k++) {
    const p = { T: 2500, lnFD, BI: 0.5, Enn: 0.75, Eup: 0.65, Elo: 0.35, dUp: 0.3, dLo: 0, EdesUp: 4.0, EdesLo: 2.2, ratio: 1, face: 'C' };
    const W = createKMC({ Lx, Ly, Lz: 32, Ns, params: p }); W.run(ev); isl += islands(W, Lx, Ly, Ns); layers += W.stats().layers;
  }
  return { islands: isl / reps, layers: layers / reps };
}
console.log(JSON.stringify({ studio: run(-12.5, 2e6, 2), old: run(-10, 1.2e6, 2) }));
