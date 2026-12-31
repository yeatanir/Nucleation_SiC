# Physics corrections, December 2026

Branch `fix/sigma-physics-kmc`. This note records what was wrong, what replaced it, how the
replacement was validated, and what it implies. It is written to the standard a reactor-scale
simulator (Virtual Reactor class) needs: every closure has a stated physical basis, a limit it
must reproduce, and a test that checks that limit.

## 1. What was wrong

| Component | Problem | Consequence |
|---|---|---|
| Nucleation hazard (`wafer_model`, `cfd_coupling`) | `rate = base_rate × (F·L²/8D ÷ ref)²`, a power law in excess adatom density with no equilibrium density and no Δμ | Not nucleation theory: no exponential sensitivity to supersaturation, no temperature dependence through n_eq, polytype selection set entirely by the input `base_rate` values |
| Driving flux in the recipe model | Source partial pressures (Pa, at T_source) × pressure factor used as "flux"; seed temperature never entered | The source–seed temperature difference had no effect |
| BCF (`bcf.py`) | Perfect sinks, no desorption, n = 0 at steps | Cannot represent the near-equilibrium regime of PVT (σ of a few %) or the diffusion length |
| Driving species | `silicon_supersaturation` uses Si only | Growth is carbon-limited; Fissel/Shiramomo S_eff (carbon carriers) was coded but unused |
| Vicinal KMC (`kmc/vicinal.py`) | No bonding, no attachment, no desorption; step "capture" counted every entry without removal (1 Si atom → 1,675 captures); `island_captured` never incremented (capture probability ≡ 1); single square layer, no stacking; O(N) Python event rebuild | No usable observables; validation gates in the README unreachable |
| Thermodynamic table interpolation | ln p linear in T between table rows | d ln p/dT off by up to ~12 % between 2200 and 2473 K, where seed σ is set by few-kelvin differences |
| Geometry | 165 mm implicit in profile handling; CFD radial profiles silently clipped beyond their range | Other seed sizes or crucibles gave silent extrapolation |

## 2. What replaced it

### 2.1 Vapour supersaturation at the seed (`surface_kinetics.py`)

Three routes, in order of preference:

1. **Local partial pressures** (CFD export or the reactor model):
   `σ_v = S_eff − 1`, `S_eff = (p_Si2C + 2 p_SiC2)/(p⁰_Si2C + 2 p⁰_SiC2)` at the local seed temperature.
2. **CFD net carbon flux only** (the data in `data/` today): invert Hertz–Knudsen,
   `J_C,net = α Σ n_C,i (S − 1) p_i,eq/√(2π M_i R T)` ⇒ `σ_v = J_C,net / (α · J_C,HK,eq(T))`.
   σ_v scales as 1/α; α is the largest remaining uncertainty on this route.
3. **No CFD** (recipe screening): series resistance across the gap,
   `σ_v = (S_src − 1) · k_d/(k_d + k_s)`, `k_d = D_SiC2–Ar/(R T L_gap)` (Chapman–Enskog),
   `k_s = α/√(2π M R T)`. `L_gap` comes from `geometry.gap_length_mm`.

Equilibrium pressures are now interpolated piecewise van't Hoff (ln p linear in 1/T).

### 2.2 Terrace supersaturation: BCF with desorption and step kinetics

Steady BCF on a terrace 0 ≤ x ≤ L with diffusion length `x_s = √(D_s τ)` and kinetic lengths
`d± = D_s/k±` (d− = ∞ is a full Ehrlich–Schwoebel barrier):

`σ_s(x) = σ_v [1 + a cosh(x/x_s) + b sinh(x/x_s)]`, with a, b from the two step boundary conditions.

Limits checked by tests: `σ_s,max → σ_v L²/(8x_s²)` for perfect sinks and L ≪ x_s (the old
`F L²/8D` scaling, now multiplied by σ_v); `σ_s,max → σ_v` for L ≫ x_s; capture efficiency
`η = (2x_s/L) tanh(L/2x_s)`; a full ES barrier raises σ_s,max toward 4× and moves the peak to
the descending edge.

### 2.3 Classical 2D nucleation per polytype

Disk-shaped bilayer island, `Δμ = kT ln(1+σ_s) − Ω₂Δσ_α`:
`ΔG* = πβ²Ω₂/Δμ`, `N* = πβ²Ω₂/Δμ²`, Zeldovich `Z = Δμ^{3/2}/(2πβ√(Ω₂kT))`,
diffusion-limited attachment to the critical rim, `J = n₁ ω* Z exp(−ΔG*/kT)`, averaged over the
BCF profile across the terrace. `Δσ_α` is the stacking/interface excess of a foreign-polytype
island (6H: Shiramomo C-face value; 3C: stacking-fault-energy proxy).

The step free energy includes the terrace–step–kink entropy correction,
`β(T)·a = E_edge − kT ln coth(E_kink/2kT)`, `E_kink = E_edge/2`. Section 3.2 shows why.

### 2.4 Solid-on-solid vicinal KMC with stacking (`kmc/sos_vicinal.py`)

Triangular lattice of columns; helical boundary holding 4 steps, so the 4H sequence closes
across the cell. Each unit (one SiC bilayer unit; growth is carbon-limited) carries a stacking
letter. Landing units copy the letter of same-level neighbours, so step attachment preserves 4H.
Isolated adatoms choose the faulted letter with Boltzmann weight exp(−e_fault/kT). Lateral bonds
form only between equal letters, so a faulted terrace island cannot merge with the step.

Events are hops (`E_hop + n·E_bond (+E_ES)`), desorption (`E_des + n·E_bond`) and adsorption (F).
Bonds count every neighbour column that reaches the unit's level, including buried units.
`F_eq = ν exp(−(E_des + 3E_bond)/kT)` (half-crystal site), so `σ = F/F_eq − 1`.

The KMC uses the same parameters as the continuum model: `E_des` is chosen so that
`x_s(KMC) = a√1.5 exp((E_des − E_hop)/2kT)` equals the continuum x_s, and `E_bond = E_edge`.
It is rejection-free with a Fenwick tree, compiled with numba (about 0.5–0.7 M events/s on
2 cores).

`kmc/vicinal.py` keeps the old entry points (`run_local_vicinal_cell`, `VicinalResult`) as a
thin bridge. It converts CFD fluxes to σ_v and counts only islands of at least max(4, N*) units.

## 3. Validation

### 3.1 KMC growth rate against BCF with desorption

Settings: x_s = 4 nm, L = 3.7 nm, 4 steps × 48 rows, about 4 monolayers of arrival, 2319 K.

| E_bond (eV) | σ | KMC net growth (BL) | KMC rate / BCF rate |
|---|---|---|---|
| 0.5 | 0 | +0.008 | — |
| 0.5 | 0.5 | +1.25 | 1.01 |
| 0.5 | 2.0 | +2.44 | 0.98 |
| 0.7 | 0 | +0.058 | — |
| 0.7 | 0.5 | +1.17 | 0.94 |
| 0.7 | 2.0 | +2.34 | 0.94 |

The tests repeat this on smaller cells with a 15 % tolerance, check mass balance exactly, and
check zero net growth at σ = 0.

### 3.2 2D nucleation theory against KMC island counts

Settings: E_bond = 0.5 eV, x_s = 4 nm, L = 14.9 nm (56 rows), 1 monolayer of arrival, 3 seeds.
"KMC" is the peak number of islands seen in 6 snapshots. That undercounts cumulative nucleation
at high σ, where islands merge or reach steps between snapshots.

| σ_v | CNT, bare β | CNT, TSK β(T) | KMC islands |
|---|---|---|---|
| 4 | 0.006 | 1.4 | 1.7 |
| 8 | 0.6 | 29 | 9.7 |
| 12 | 4.1 | 109 | 16 |

With the bare edge energy, CNT underpredicts by about 300×. With the TSK correction it agrees
within the snapshot-counting bias, so TSK is the default.

The KMC also bounds the edge energy. With E_bond ≤ 0.3 eV at 2319 K the (0001) surface is
thermally rough, so steps and terraces lose meaning. That contradicts observed step flow, so the
default bare edge energy is 0.6 eV. It remains the main calibration target.

### 3.3 Analytic-limit tests

`tests/test_surface_kinetics.py` covers:
- the van't Hoff interpolation;
- S_eff = 1 at equal temperatures;
- the Hertz–Knudsen round trip;
- the transport closure bounds;
- BCF limits: no desorption, wide terrace, tanh capture, ES, kinetic length;
- monotonic nucleation rate;
- polytype ordering;
- N* ∝ Δμ⁻²;
- TSK behaviour.

`tests/test_geometry_config.py` checks seed size, off-cut, profile mapping and extrapolation
flags.

## 4. What the corrected model says

**Steady step flow on 1-bilayer, 4° terraces cannot nucleate 2D islands.** With x_s = 20 nm the
terrace centre sees only about L²/(8x_s²) ≈ 0.4 % of the vapour supersaturation.

Your CFD fluxes (profile M+29, α = 1) give σ_v ≈ 0.07 at the centre (peak ≈ 0.10–0.12), about 0.01
near the rim, and about 10⁻⁴ in the mid-radius band (30–60 mm). That band is where the seed is a few kelvin hotter. A 1 K change moves p_eq by
about 1.2 %, so the band sits close to equilibrium. σ_s,max stays below 5 × 10⁻⁴ everywhere, so
the expected count is zero.

**Nucleation needs wide terraces, a short diffusion length, or a large σ_v.** The onset table
below gives the σ_v at which one nucleus per cm² per hour is expected (2319 K, defaults
otherwise; `scripts/export_nucleation_table.py`):

| x_s (nm) | 1 BL | 2 BL | 4 BL | 8 BL | 16 BL | 32 BL |
|---|---|---|---|---|---|---|
| 2 | 1.37 | 0.60 | 0.42 | 0.40 | 0.39 | 0.39 |
| 5 | 6.7 | 1.9 | 0.73 | 0.46 | 0.40 | 0.39 |
| 10 | 26 | 6.7 | 1.9 | 0.73 | 0.46 | 0.40 |
| 20 | — | 26 | 6.7 | 1.9 | 0.73 | 0.46 |
| 50 | — | — | — | 10 | 2.8 | 0.95 |

"—" means no onset below σ_v = 30.

**Edge polytypes follow if the edge carries bunched steps and a higher σ_v.** With α = 1 the rim
sits at σ_v ≈ 0.01–0.1. If α ≈ 0.1 there, σ_v ≈ 0.1–1, and macrosteps of 16–32 BL with a short x_s would
nucleate.
That is the mechanism the manuscript proposes, but now with a quantitative criterion.

Three measurements decide it:
- AFM terrace or macrostep widths at the edge;
- seed-surface partial pressures from the CFD, which remove α;
- the edge temperature.

Foreign-polytype islands are suppressed relative to 4H by the stacking excess. On the C-face the
suppression is modest (6H/4H ≈ 0.07 at σ_s = 0.5). Where terrace nucleation occurs, a large
fraction of islands can be faulted. The KMC shows faulted islands directly.

## 5. How to use

```bash
# steady CFD fields, 165 mm
python scripts/run_cfd_coupled_wafer.py --config configs/wafer_165mm_cfd_sigma.yaml --output outputs/cfd_sigma
# another seed/crucible: set geometry in the config (seed_diameter_mm, offcut_deg, gap_length_mm,
# profile_radius_mapping); see configs/wafer_144mm_dxf_sigma.yaml
# recipe screening without CFD (transport closure)
python scripts/run_wafer_maps.py --config configs/wafer_165mm_reduced_sigma.yaml --output outputs/wafer_sigma
# local KMC for one CFD cell
python scripts/run_vicinal_cell.py --temperature-K 2319 --terrace-width-nm 14.4
# lookup table for the reactor model
python scripts/export_nucleation_table.py --output outputs/coupling/nucleation_table.json
```

Summaries now report `hazard_model: sigma_bcf_cnt`. The old power-law numbers are kept under
`legacy_*` keys. Configs without a `kinetics:` section behave exactly as before.

## 6. Coupling to the reactor model

`nucleation_table.json` (schema `sic_pvt.nucleation_table.v1`) gives log10 rates per polytype on
the axes T × σ_v × terrace multiplier, plus σ_s,max/σ_v and the capture efficiency.

The reactor model supplies T, σ_v (from its Hertz–Knudsen interface solution) and local terrace
width at each growth-front node. Terrace width comes from the off-cut plus the local front slope,
or from a step-bunching model. The reactor model then integrates rate × area × dt.

## 7. Open items, in order of value

1. **Calibrate the edge energy and x_s.**
   - Match AFM island densities or macrostep statistics.
   - Or run the SOS KMC with bond and hop energies from DFT or the MLIP; the barrier work in
     progress feeds straight in.
2. **Export seed-surface partial pressures from the CFD,** so σ_v no longer depends on α.
3. **Count cumulative nucleation in the KMC,** using event tracking instead of snapshots, then
   refit the TSK correction.
4. **Add a two-species KMC** (Si and C separately) for the Si/C-ratio and polytype map of Fissel,
   then a Ce surface species (adsorption, step pinning) and nitrogen.
5. **Make σ_v time-dependent** from transient reactor solutions for the startup ramp. The
   quasi-steady closure has no overshoot by construction.
6. **Model step bunching dynamically** (BCF with ES and step–step repulsion) to predict the
   terrace field instead of prescribing it.

## 8. Roadmap toward a Virtual-Reactor-class tool

| Layer | Status | Next |
|---|---|---|
| Global heat transfer and induction | in the browser studio, calibrated to a furnace log | port to a Python FV solver with view-factor radiation and coupled EM |
| Species transport | CFD (external) and a reduced closure here | in-house axisymmetric gas solver with Stefan flow and Hertz–Knudsen boundaries |
| Source evolution | not modelled | porous-medium sublimation and recrystallisation, graphitisation front |
| Crystal shape and facet | studio front tracker | couple to the gas solver; facet from step kinetics |
| Surface kinetics and nucleation | this branch: σ-driven BCF + CNT, validated KMC | calibration (section 7) |
| Defects (polytype, dislocations, stress) | polytype hazard only | thermoelastic stress with Alexander–Haasen dislocation density |
| Validation | KMC↔BCF, CNT↔KMC, furnace log | boule shape, growth rate, polytype maps from runs |
