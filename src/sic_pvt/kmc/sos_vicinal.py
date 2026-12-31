"""Solid-on-solid KMC of a vicinal 4H-SiC(0001̄) surface with explicit stacking.

Replaces the placeholder in ``vicinal.py`` (which had no bonding, no desorption,
steps that did not absorb atoms, and a single square layer).

Model
-----
* Triangular lattice of columns (axial coordinates), Lx × Ly; steps run along y
  (close-packed rows). Helical boundary in x: crossing the cell boundary changes
  the height by ``n_steps`` bilayers, so the cell holds ``n_steps`` straight steps
  of terrace width ``Lx / n_steps`` rows. ``n_steps`` is a multiple of 4 so that the
  4H stacking sequence matches across the wrap.
* Growth unit: one SiC bilayer unit. Growth is carbon-limited with Si in excess,
  so the unit flux is the net carbon arrival flux (stated assumption; a two-species
  model is the next step).
* Every unit carries a stacking letter (A/B/C). A unit landing on a column must take
  one of the two letters ≠ the letter below. "Correct" follows the 4H (hk) rule
  from the three layers below; the other choice is a stacking fault. A landing unit
  copies the letter of its same-height neighbours when it has any (so step attachment
  preserves the polytype); an isolated adatom picks the faulted letter with Boltzmann
  weight exp(−e_fault/kT). Lateral bonds form only between equal letters.
* Events (rates ν·exp(−E/kT)):
    hop to one of 6 neighbours:  E = E_hop + n·E_bond (+ E_ES if the level changes by one)
    desorption:                  E = E_des + n·E_bond
    adsorption:                  flux F per site
  n = number of lateral neighbours at the unit's level (top or buried) with the same letter.
  Initial-state barriers with symmetric ES satisfy detailed balance for the bond energies.
* Equilibrium flux is the kink-site evaporation rate F_eq = ν exp(−(E_des + 3 E_bond)/kT),
  so σ = F/F_eq − 1. Mapping to the continuum model: x_s = a·√1.5·exp((E_des − E_hop)/2kT)
  and the edge free energy per site equals E_bond (β·a = E_bond for a close-packed step).

The core loop is rejection-free (Fenwick tree over per-column total rates) and is
compiled with numba when available; a pure-Python fallback keeps the tests runnable.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

try:  # pragma: no cover - exercised implicitly
    from numba import njit

    HAVE_NUMBA = True
except Exception:  # pragma: no cover
    HAVE_NUMBA = False

    def njit(*args, **kwargs):
        if args and callable(args[0]):
            return args[0]
        return lambda f: f

K_B_EV = 8.617333262145e-5
DEPTH = 16                      # stacking ring-buffer depth per column
SEQ4H = np.array([0, 1, 2, 1], dtype=np.int64)   # A B C B
ROW_SPACING_FACTOR = np.sqrt(3.0) / 2.0


@dataclass(frozen=True)
class SOSParameters:
    temperature_k: float = 2319.15
    attempt_frequency_hz: float = 1.0e13
    hop_barrier_eV: float = 0.96
    desorption_barrier_eV: float = 2.0
    bond_energy_eV: float = 0.30
    es_barrier_eV: float = 0.0
    fault_energy_eV: float = 0.005      # per unit; Ω₂·Δσ for a faulted 2D island
    lattice_a_m: float = 3.073e-10

    @property
    def kT(self) -> float:
        return K_B_EV * self.temperature_k

    def equilibrium_flux_per_site(self) -> float:
        return self.attempt_frequency_hz * np.exp(-(self.desorption_barrier_eV + 3.0 * self.bond_energy_eV) / self.kT)

    def diffusion_length_m(self) -> float:
        return self.lattice_a_m * np.sqrt(1.5) * np.exp((self.desorption_barrier_eV - self.hop_barrier_eV) / (2.0 * self.kT))

    @classmethod
    def from_continuum(cls, temperature_k, diffusion_length_m, edge_energy_eV, hop_barrier_eV=0.96, es_barrier_eV=0.0,
                       fault_energy_eV=0.005, attempt_frequency_hz=1.0e13, lattice_a_m=3.073e-10) -> "SOSParameters":
        """Choose E_des so that the KMC diffusion length equals the continuum x_s at this temperature."""
        kT = K_B_EV * temperature_k
        e_des = hop_barrier_eV + 2.0 * kT * np.log(diffusion_length_m / (lattice_a_m * np.sqrt(1.5)))
        return cls(temperature_k, attempt_frequency_hz, hop_barrier_eV, float(e_des), edge_energy_eV, es_barrier_eV,
                   fault_energy_eV, lattice_a_m)


# ------------------------------------------------------------------ lattice helpers (numba-compatible)
@njit(cache=True)
def _neighbors(lx, ly):
    n = lx * ly
    nb = np.empty((n, 6), dtype=np.int64)
    sh = np.empty((n, 6), dtype=np.int64)       # height shift to apply to the neighbour's height (helical BC)
    dxs = np.array([1, -1, 0, 0, 1, -1])
    dys = np.array([0, 0, 1, -1, -1, 1])
    for x in range(lx):
        for y in range(ly):
            i = x + lx * y
            for k in range(6):
                xx = x + dxs[k]
                yy = (y + dys[k]) % ly
                s = 0
                if xx >= lx:
                    xx -= lx
                    s = -1
                elif xx < 0:
                    xx += lx
                    s = 1
                nb[i, k] = xx + lx * yy
                sh[i, k] = s
    return nb, sh


@njit(cache=True)
def _letter(let, i, h):
    return let[i, h % DEPTH]


@njit(cache=True)
def _correct_next(let, i, h):
    """4H (hk alternation): letter for height h+1 on column i given the stack below."""
    l1 = let[i, h % DEPTH]
    l0 = let[i, (h - 1) % DEPTH]
    lm = let[i, (h - 2) % DEPTH]
    # a layer is hexagonal ('h') when the layers below and above it share a letter.
    # Layer h-1 is therefore hexagonal iff l(h-2) == l(h).
    prev_hex = lm == l1
    # in 4H, h and k alternate, so layer h is hexagonal iff layer h-1 is cubic
    cur_hex = not prev_hex
    if cur_hex:
        return l0                 # hexagonal layer h ⇒ l(h+1) = l(h-1)
    # cubic layer h ⇒ l(h+1) is the third letter (≠ l(h), ≠ l(h-1))
    return 3 - l1 - l0


@njit(cache=True)
def _eff_h(h, nb, sh, i, k, nsteps):
    return h[nb[i, k]] + sh[i, k] * nsteps


@njit(cache=True)
def _bonds(h, let, nb, sh, nsteps, i, level, letter):
    """Lateral bonds of a unit at `level` on column i: every neighbour column that reaches this level
    (its top or a buried unit) and carries the same stacking letter at that level."""
    n = 0
    for k in range(6):
        j = nb[i, k]
        shift = sh[i, k] * nsteps
        if h[j] + shift >= level and let[j, (level - shift) % DEPTH] == letter:
            n += 1
    return n


@njit(cache=True)
def _site_rate(h, let, nb, sh, nsteps, i, nu, kT, e_hop, e_bond, e_des, e_es, floor):
    hi = h[i]
    if hi <= floor[i]:
        return 0.0
    li = let[i, hi % DEPTH]
    n = _bonds(h, let, nb, sh, nsteps, i, hi, li)
    base = nu * np.exp(-(e_hop + n * e_bond) / kT)
    base_es = base * np.exp(-e_es / kT)
    r = nu * np.exp(-(e_des + n * e_bond) / kT)
    for k in range(6):
        hj = h[nb[i, k]] + sh[i, k] * nsteps
        land = hj + 1
        d = land - hi
        if d == 0:
            r += base
        elif d == 1 or d == -1:
            r += base_es
    return r


@njit(cache=True)
def _fen_update(tree, n, i, delta):
    i += 1
    while i <= n:
        tree[i] += delta
        i += i & (-i)


@njit(cache=True)
def _fen_find(tree, n, target):
    pos = 0
    bit = 1
    while bit * 2 <= n:
        bit *= 2
    while bit > 0:
        nxt = pos + bit
        if nxt <= n and tree[nxt] < target:
            pos = nxt
            target -= tree[nxt]
        bit //= 2
    return pos  # 0-based index


@njit(cache=True)
def _place(h, let, nb, sh, nsteps, j, kT, e_fault, u):
    """Put a unit on top of column j, choosing its letter; returns 1 if the letter is a fault."""
    hj = h[j]
    level = hj + 1
    correct = _correct_next(let, j, hj)
    below = let[j, hj % DEPTH]
    other = 3 - below - correct
    # neighbours at the landing level vote for the letter (bonding preserves the step's stacking)
    vc = 0
    vo = 0
    for k in range(6):
        jj = nb[j, k]
        shift = sh[j, k] * nsteps
        if h[jj] + shift >= level:
            lt = let[jj, (level - shift) % DEPTH]
            if lt == correct:
                vc += 1
            elif lt == other:
                vo += 1
    if vc > vo:
        choice = correct
    elif vo > vc:
        choice = other
    else:
        pf = np.exp(-e_fault / kT)
        choice = other if u < pf / (1.0 + pf) else correct
    h[j] = level
    let[j, level % DEPTH] = choice
    return 1 if choice != correct else 0


@njit(cache=True)
def _run(h, let, floor, nb, sh, nsteps, lx, ly, nu, kT, e_hop, e_bond, e_des, e_es, e_fault, flux, t_end, max_events, seed):
    np.random.seed(seed)
    n = lx * ly
    rates = np.zeros(n)
    tree = np.zeros(n + 1)
    for i in range(n):
        rates[i] = _site_rate(h, let, nb, sh, nsteps, i, nu, kT, e_hop, e_bond, e_des, e_es, floor)
        _fen_update(tree, n, i, rates[i])
    r_ads = flux * n
    t = 0.0
    n_ads = 0
    n_des = 0
    n_hop = 0
    n_fault_place = 0
    events = 0
    touched = np.empty(14, dtype=np.int64)
    while t < t_end and events < max_events:
        total = 0.0
        # Fenwick root sum
        k = n
        while k > 0:
            total += tree[k]
            k -= k & (-k)
        total += r_ads
        if total <= 0.0:
            break
        t += -np.log(np.random.random()) / total
        if t > t_end:
            break
        target = np.random.random() * total
        a = -1
        b = -1
        if target < r_ads:
            b = np.random.randint(n)
            n_fault_place += _place(h, let, nb, sh, nsteps, b, kT, e_fault, np.random.random())
            n_ads += 1
        else:
            i = _fen_find(tree, n, target - r_ads)
            if i >= n:
                i = n - 1
            hi = h[i]
            li = let[i, hi % DEPTH]
            nbond = _bonds(h, let, nb, sh, nsteps, i, hi, li)
            base = nu * np.exp(-(e_hop + nbond * e_bond) / kT)
            base_es = base * np.exp(-e_es / kT)
            rdes = nu * np.exp(-(e_des + nbond * e_bond) / kT)
            u = np.random.random() * rates[i]
            if u < rdes:
                h[i] = hi - 1
                a = i
                n_des += 1
            else:
                u -= rdes
                chosen = -1
                for kk in range(6):
                    hj = h[nb[i, kk]] + sh[i, kk] * nsteps
                    d = hj + 1 - hi
                    rk = base if d == 0 else (base_es if (d == 1 or d == -1) else 0.0)
                    if u < rk:
                        chosen = kk
                        break
                    u -= rk
                if chosen < 0:
                    # numerical edge case: pick the last allowed move
                    for kk in range(5, -1, -1):
                        hj = h[nb[i, kk]] + sh[i, kk] * nsteps
                        d = hj + 1 - hi
                        if d >= -1 and d <= 1:
                            chosen = kk
                            break
                j = nb[i, chosen]
                h[i] = hi - 1
                a = i
                b = j
                n_fault_place += _place(h, let, nb, sh, nsteps, j, kT, e_fault, np.random.random())
                n_hop += 1
        # update rates around a and b
        m = 0
        for c in (a, b):
            if c >= 0:
                touched[m] = c
                m += 1
                for kk in range(6):
                    touched[m] = nb[c, kk]
                    m += 1
        for q in range(m):
            s = touched[q]
            dup = False
            for p in range(q):
                if touched[p] == s:
                    dup = True
                    break
            if dup:
                continue
            new = _site_rate(h, let, nb, sh, nsteps, s, nu, kT, e_hop, e_bond, e_des, e_es, floor)
            _fen_update(tree, n, s, new - rates[s])
            rates[s] = new
        events += 1
    return t, n_ads, n_des, n_hop, n_fault_place, events


# ------------------------------------------------------------------ public API
@dataclass
class SOSResult:
    time_s: float
    events: int
    adsorbed: int
    desorbed: int
    hops: int
    net_growth_BL: float              # mean height gain per column
    growth_rate_BL_s: float
    supersaturation: float            # F/F_eq − 1 (input)
    diffusion_length_m: float
    terrace_width_m: float
    islands: int                      # terrace islands (≥ min_island units, not attached to a step) at the end
    faulted_islands: int
    island_density_m2: float
    faulted_unit_fraction: float      # grown units whose letter breaks the 4H sequence
    largest_island: int
    heights: np.ndarray = field(repr=False, default=None)
    letters_top: np.ndarray = field(repr=False, default=None)


class VicinalSOSKMC:
    def __init__(self, params: SOSParameters, *, terrace_rows: int = 14, n_steps: int = 4, ly: int = 48, seed: int = 1):
        if n_steps % 4 != 0:
            raise ValueError("n_steps must be a multiple of 4 so the 4H sequence matches across the helical boundary")
        self.p = params
        self.terrace_rows = int(terrace_rows)
        self.n_steps = int(n_steps)
        self.lx = self.terrace_rows * self.n_steps
        self.ly = int(ly)
        self.seed = int(seed)
        self.nb, self.sh = _neighbors(self.lx, self.ly)
        n = self.lx * self.ly
        x = np.arange(n) % self.lx
        base = 64
        self.h = (base - x // self.terrace_rows).astype(np.int64)
        self.h0 = self.h.copy()
        self.floor = self.h0 - 6               # do not etch more than 6 bilayers into the seed
        self.let = np.zeros((n, DEPTH), dtype=np.int64)
        for i in range(n):
            for d in range(DEPTH):
                hh = self.h[i] - d
                self.let[i, hh % DEPTH] = SEQ4H[hh % 4]
        self.time_s = 0.0
        self.totals = np.zeros(5, dtype=np.int64)

    @property
    def terrace_width_m(self) -> float:
        return self.terrace_rows * self.p.lattice_a_m * ROW_SPACING_FACTOR

    @property
    def area_m2(self) -> float:
        return self.lx * self.ly * self.p.lattice_a_m**2 * ROW_SPACING_FACTOR

    def run(self, duration_s: float, *, supersaturation: float | None = None, flux_per_site: float | None = None,
            max_events: int = 50_000_000, min_island: int = 3) -> SOSResult:
        p = self.p
        f_eq = p.equilibrium_flux_per_site()
        if flux_per_site is None:
            flux_per_site = f_eq * (1.0 + float(supersaturation if supersaturation is not None else 0.0))
        sigma = flux_per_site / f_eq - 1.0
        t, n_ads, n_des, n_hop, n_fault, ev = _run(
            self.h, self.let, self.floor, self.nb, self.sh, self.n_steps, self.lx, self.ly,
            p.attempt_frequency_hz, p.kT, p.hop_barrier_eV, p.bond_energy_eV, p.desorption_barrier_eV,
            p.es_barrier_eV, p.fault_energy_eV, float(flux_per_site), float(duration_s), int(max_events),
            self.seed + int(self.totals[4]) * 7919,
        )
        self.time_s += t
        self.totals += np.array([n_ads, n_des, n_hop, n_fault, 1])
        growth = float(np.mean(self.h - self.h0))
        isl, fisl, largest = self.count_islands(min_island)
        return SOSResult(
            time_s=self.time_s, events=int(ev), adsorbed=int(self.totals[0]), desorbed=int(self.totals[1]),
            hops=int(self.totals[2]), net_growth_BL=growth, growth_rate_BL_s=growth / self.time_s if self.time_s > 0 else 0.0,
            supersaturation=sigma, diffusion_length_m=p.diffusion_length_m(), terrace_width_m=self.terrace_width_m,
            islands=isl, faulted_islands=fisl, island_density_m2=isl / self.area_m2,
            faulted_unit_fraction=self.faulted_fraction(), largest_island=largest,
            heights=self.h.copy(), letters_top=np.array([self.let[i, self.h[i] % DEPTH] for i in range(len(self.h))]),
        )

    # -------------------------------------------------------------- analysis
    def faulted_fraction(self) -> float:
        """Fraction of units above the starting surface (within the ring depth) that break the 4H rule."""
        bad = 0
        tot = 0
        for i in range(len(self.h)):
            top = int(self.h[i])
            lo = max(int(self.h0[i]) + 1, top - DEPTH + 4)
            for hh in range(lo, top + 1):
                l3, l2, l1, l0 = (self.let[i, (hh - d) % DEPTH] for d in (3, 2, 1, 0))
                prev_hex = l3 == l1
                cur_hex = not prev_hex
                expect = l2 if cur_hex else 3 - l1 - l2
                tot += 1
                bad += int(l0 != expect)
        return bad / tot if tot else 0.0

    def count_islands(self, min_size: int = 3):
        """Connected same-level, same-letter top units that do not span the cell in y (i.e. are not a terrace).

        An island is "faulted" if its letter is not the 4H continuation of the stack below it.
        """
        n = len(self.h)
        seen = np.zeros(n, dtype=bool)
        islands = 0
        faulted = 0
        largest = 0
        for s in range(n):
            if seen[s]:
                continue
            lvl = self.h[s]
            ls = self.let[s, lvl % DEPTH]
            stack = [s]
            seen[s] = True
            comp = []
            ys = set()
            while stack:
                i = stack.pop()
                comp.append(i)
                ys.add(i // self.lx)
                for k in range(6):
                    j = self.nb[i, k]
                    if seen[j]:
                        continue
                    if self.h[j] + self.sh[i, k] * self.n_steps == lvl and self.let[j, self.h[j] % DEPTH] == ls:
                        seen[j] = True
                        stack.append(j)
            if len(ys) >= self.ly or len(comp) < min_size:
                continue
            # keep raised clusters (islands); skip pits left behind by an advancing step
            lower = higher = 0
            members = set(comp)
            for i in comp:
                for k in range(6):
                    j = self.nb[i, k]
                    if j in members:
                        continue
                    hj = self.h[j] + self.sh[i, k] * self.n_steps
                    if hj < lvl:
                        lower += 1
                    elif hj > lvl:
                        higher += 1
            if lower <= higher:
                continue
            # an island sits one level above the terrace it nucleated on; require it not to touch its upper step level
            islands += 1
            largest = max(largest, len(comp))
            i0 = comp[0]
            expect = _correct_next(self.let, i0, int(self.h[i0]) - 1)
            if ls != expect:
                faulted += 1
        return islands, faulted, largest


def bcf_growth_rate_BL_s(params: SOSParameters, supersaturation: float, terrace_width_m: float) -> float:
    """Continuum (BCF, perfect sinks, desorption) prediction of the KMC growth rate, for validation.

    Net flux per site into steps = (F − F_eq)·η with η = (2x_s/L)·tanh(L/2x_s); one unit = one bilayer per site.
    """
    f_eq = params.equilibrium_flux_per_site()
    xs = params.diffusion_length_m()
    lam = terrace_width_m / (2.0 * xs)
    eta = np.tanh(lam) / lam
    return supersaturation * f_eq * eta
