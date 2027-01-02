# Furnace model (`sic_pvt.reactor`) and SiC Growth Studio 6

This adds the furnace scale to the repository: a drawing of the hot zone becomes the growth-front
conditions that the surface-kinetics model needs. The goal is a Virtual-Reactor-class tool in which every
layer can be checked and replaced.

```
DXF half-section ─► regions ─► furnace.json (materials, roles, coil, pyrometers, recipe)
                                   │
          ┌────────────────────────┼──────────────────────────────┐
          ▼                        ▼                              ▼
  sic_pvt.reactor (Python)   studio/ (browser engine,       integrations/vesseltwin
  CLI: sic-pvt …             same algorithms)               (drop-in vessel)
          │
  induction (ψ = rA_φ) ─► heat transfer + PID + felt ageing ─► Si/Si₂C/SiC₂ transport (Hertz–Knudsen)
          ─► growth front σ_v(r), T(r), rate(r) ─► boule growth ─► BCF + 2D nucleation per polytype
```

## Plug and play: your own drawing

1. Draw the axisymmetric half-section: r along +x, z along +y, axis at x = 0, millimetres (or set `$INSUNITS`).
   Closed outlines become regions. LINE, LWPOLYLINE (with arcs), POLYLINE, ARC and CIRCLE are read;
   drawing frames and axis lines are dropped automatically.
2. `sic-pvt import my.dxf -o furnaces/mine/furnace.json`, or drop the file on the studio's Furnace tab.
   The importer finds the regions, marks the outside, detects the coil (repeated detached outlines), and
   uses layer names (`felt`, `powder`, `seed`, `quartz`, `coil`, …) when outlines are closed polylines.
3. Set each region's material and the roles `seed` and `source`. The growth cavity is found
   automatically (the gas region touching the seed) or can be set.
4. Set the pyrometer points (`pyrometers.top.point`, `look: down`), coil frequency, generator limit and recipe.
5. Run `sic-pvt check furnaces/mine/furnace.json --png preview.png`, then `sic-pvt run … -o outputs/mine`.

Regions are stored by an interior point, so assignments survive a finer grid or small edits to the
drawing. A gap wider than 0.05 mm in an outline merges two regions; `check` reports it.
Missing lines can be added under `geometry.extra_segments`.

**Private furnaces.** `furnaces/private/` is git-ignored. The calibrated furnace from log 1794906604
lives there in this working copy. Its DXF and log are not committed, because this repository is public.

## Physics and numerics

| Layer | Model | Checked by |
|---|---|---|
| Geometry | Structured r–z grid from all drawing coordinates; walls where a drawing segment crosses the line between two cell centres; connected components = regions. Rows through the growth cavity are refined to 1.5 mm. | `test_regions_closed_open_and_frame`, examples |
| Induction | ψ = rA_φ, −∂_r((1/r)∂_rψ) − ∂_z((1/r)∂_zψ) + jωμ₀σψ/r = μ₀J. Finite volumes with an exact radial coefficient next to the axis; domain extended to 3× the coil radius; coil turns deposited by area overlap, so coil shifts need no regridding. | `test_induction_matches_bessel_profile`: long coil around a graphite rod against \|I₁(kr)\|² (within 6%) |
| Heat | Implicit finite volumes with k(T) per material. Cavity radiation as 4σT³ε_eff·L, with L = gas chord (diameter for runs touching the axis). Exterior faces radiate with a view factor to the narrowest aperture found by marching through the outside (coaxial-disk formula), using a Newton-linearised boundary for stability. Water-cooled parts are fixed-temperature cells. PID on a pyrometer with a Wien window correction; felt ageing. | `test_steady_energy_balance_and_setpoint`: losses = power within 2% |
| Steady state | Pseudo-transient continuation plus a secant search on power to hit the pyrometer setpoint (plain Picard does not converge on the T³ terms). | same |
| Vapour | Si, Si₂C, SiC₂ in Ar. Chapman–Enskog diffusivities with a Stefan factor 1/(1 − x_v); SiC + C equilibrium pressures (Vallejos-Burgos 2026, van't Hoff). Rayleigh number reported (convection check). | `test_transport_conserves_carbon_and_vanishes_isothermally` |
| Surface chemistry | Hertz–Knudsen coupled to the Si and C activities: p_i* = p_i,eq a_C^(c_i − s_i). **Crystal:** a_C is solved per face so that Si and C deposit 1:1, bounded by graphite (a_C = 1, carbon-inclusion regime) and liquid Si (a_Si = 1, Si-droplet regime). **Graphite walls:** react toward SiC + C at the wall temperature (Si uptake, carbon release) and leak vapour through the porous crucible. TaC and quartz are inert. | `test_stoichiometric_growth_and_wall_chemistry`: Si and C atom budgets close; 1:1 deposition |
| Growth front | σ for SiC from the Si/SiC₂ pair, √(p_Si p_SiC₂ / p_Si,eq p_SiC₂,eq) − 1 (independent of a_C along the SiC line); SiC rate = min(Si, C) deposition; a_C, a_Si, vapour C/Si and regime per face; cavity cells convert to crystal as the thickness grows. | `test_short_run_grows_a_boule` |
| Nucleation | `sic_pvt.surface_kinetics`: BCF with desorption + CNT with a terrace–step–kink step energy (validated against the SOS KMC, see `physics_corrections_2026_12.md`). | existing tests |

**Grid convergence** (σ_v and rate at the seed centre, steady growth point):

| cavity rows | generic 150 mm: σ_v / rate (mm/h) | private 144 mm: σ_v / rate |
|---|---|---|
| no refinement | 0.042 / 0.295 | 0.0921 / 0.450 |
| 1.5 mm (default) | 0.029 / 0.214 | 0.0919 / 0.449 |
| 0.75 mm | 0.029 / 0.214 | 0.0918 / 0.449 |
| 0.4 mm | 0.027 / 0.200 | 0.0918 / 0.449 |

**Browser engine parity.** `studio/src/engine/*.js` is a line-for-line port. On both example furnaces,
`tests/test_reactor_studio.py` checks that it matches Python in grid, power, pyrometer reading, and front
T, σ_v and rate, to a relative 1e-5 or better.

## Si:C balance and wall chemistry (December 2026)

This follows the growth model of the Leoben/EEMCO paper (*Numerical modeling of the thermal field and
chemistry assessment of SiC crystal growth in PVT furnaces*, J. Cryst. Growth 693, 128724, 2026): Hertz–Knudsen
fluxes coupled to the silicon and carbon activities, with stoichiometric growth. It adds the graphite walls,
which take up silicon.

On the 144 mm furnace at the logged recipe:

| quantity | carbon-limited, inert walls | Si:C balanced, inert walls | Si:C balanced, reactive + leaking walls |
|---|---|---|---|
| a_C at the front, centre / edge | 1 / 1 (imposed) | 0.89 / 0.92 | 0.90 / 0.94 |
| a_Si at the front | 0.29 | 0.32 | 0.32 |
| σ (SiC), centre | 0.081 | 0.088 | 0.085 |
| rate, centre (mm/h) | 0.45 | 0.60 | 0.58 |
| Si taken up by walls (share of source Si) | — | — | 27 % |

Over the whole recipe the front stays stoichiometric: a_C ranges from 0.83 to 0.99 and a_Si stays below 0.36,
so no Si-droplet and no carbon-inclusion flags. The walls take up about 245 g of Si; about 1.6 g leaks
through them. The boule comes out at 20.6 mm (centre) and 14.7 mm (edge). The Rayleigh number in the cavity
peaks at about 130 during the near-atmospheric heat-up and is about 10⁻³ at growth pressure, so leaving
out convection is justified.

The wall sticking coefficient (0.02) and the permeance (1e-3 m/s) are priors. They set how much Si the
walls consume, and through that the front Si/C ratio.

## Surface-to-surface radiation in the growth cavity

The Leoben paper stresses high-fidelity radiation in the growth cavity (they compare COMSOL's hemicube and
ray-shooting methods). `sic_pvt.reactor.radiation` replaces the effective radiative conductivity in the cavity with
a gray, diffuse enclosure:

* **View factors** between the ring faces bounding the cavity, by 3D ray tracing through the axisymmetric cell map:
  - 192 cosine-weighted rays per face from Halton-stratified points, so results are deterministic and identical in the browser
  - adaptive steps of 0.3 × the local cell size, with bisection at the crossing
  - reciprocity imposed, and row sums restored by symmetric scaling
* **Exchange**: K = (I − F)(I − (I − E)F)⁻¹E, with material emissivities. It enters the heat solver as symmetric
  links between the solid cells behind each face, linearised with σ(T_a² + T_b²)(T_a + T_b). Cavity gas then
  carries only gas conduction.
* The enclosure is rebuilt whenever the boule changes the cavity: about 0.6 s per build in Python, faster in the browser.
* `thermal.cavity_radiation = "s2s"` (default) or `"effective"`.

Checks:
* coaxial disks closing a cylinder agree with the analytic view factor within 0.5%, with no rays lost
* black-enclosure exchange equals A_i F_ij
* the furnace heat balance closes within 2%
* the browser and Python engines agree to 1e-9 on power

**Effect on the 144 mm furnace, full logged recipe** (both runs: Si:C-balanced surface, reactive walls):

| | effective cavity radiation | S2S radiosity |
|---|---|---|
| boule centre / edge | 20.4 / 14.5 mm | 21.7 / 12.1 mm (more convex, edge/centre 0.56) |
| peak σ at the seed | 0.13 | 0.17 |
| front a_C range | 0.83–1.00 | 0.82–1.00, carbon-rich at the rim for 1.25 h |
| Si taken up by walls | 309 g | 186 g |
| growth-phase generator power / log | 1.02 | 1.03 |

The heat balance barely moves, but the radial temperature profile along the seed does: the centre runs a few
kelvin cooler and the rim a few kelvin hotter. Because growth sits close to equilibrium, those few kelvin move
growth toward the centre and push the rim toward carbon-rich conditions. This is the same qualitative conclusion as the Leoben paper.

**Graphite walls, refined:** a wall behaves as SiC + C only where silicon would deposit (siliconisation, Si uptake).
Elsewhere it is bare graphite (a_C = 1, zero net Si exchange) that still corrodes and releases carbon species. This
removes an unphysical Si release from hot bare graphite.

## Cross-check against Ramadan et al. 2026 (Leoben / EBNER)

Ramadan, Taucher, Hammer, Romaner, *J. Cryst. Growth* 693 (2026) 128724, doi:10.1016/j.jcrysgro.2026.128724.
They use COMSOL S2S radiation and Hertz–Knudsen boundaries coupled to Si/C activities (Ariyawong). Only Si and SiC₂
are carried, at 700 Pa Ar. No experimental growth data is compared in the paper. Run the checks with
`python scripts/leoben_benchmark.py [furnace.json] [--rays] [--paper]`, and the tests in `tests/test_leoben_benchmark.py`.

| check | paper | ours | comment |
|---|---|---|---|
| Seed a_Si vs ΔT, Ts 2500 K, 1-D diffusion (Fig. 7a) | 0.27 → 0.46 for ΔT 20 → 100 K | 0.31 → 0.51 | Same slope (≈ 0.0024 /K); our Si pressure is a little higher |
| Same with Stefan flow, 700 Pa (Fig. 7b) | 0.27 → 0.57 | 0.32 → 0.69 | Higher vapour pressures give more Stefan flow |
| a_Si along the seed (Fig. 8) | highest at the centre, falls toward the rim | a_C 0.86 centre → 0.95 rim, so a_Si falls toward the rim | qualitative agreement |
| Operating point (Fig. 6b) | Ts 2500 K, source–seed ΔT 18 K, 12.27 kW | **our private 144 mm furnace at its growth setpoint: Ts ≈ 2500 K, ΔT 17 K, power within 3% of theirs** | close match; ours comes from an independent calibration on a furnace log |
| Radiation convergence (Fig. 5) | hemicube vs ray shooting within ±2 K at high azimuthal resolution | 24 → 768 rays: seed T ±0.2 K, power ±2 W | each enclosure takes 5–7 s per steady solve |
| Seed rim − centre T (Fig. 12) | 7 K (cases 1, 3), 18 K (case 2) | +14 K | Their case 2 etches at the rim; ours does not, because our rim cells are 1.5 mm wide |
| D at 2500 K, 700 Pa (Eq. 15) | 0.0385 m²/s, same for all species | Chapman–Enskog 0.068 (SiC₂), 0.093 (Si) | `process.diffusivity: "kaldis"` reproduces theirs |
| EPP law (Eq. 31) at 2500 K | 51 Pa | Si 126, SiC₂ 33, Si₂C 20 Pa | EPP lies between our Si and SiC₂ pressures |

**Growth rate: why ours is much higher at 2 Torr.** At 2520 K the equilibrium vapour (Si 155,
Si₂C 26, SiC₂ 37 Pa) is 82% of the gas. Transport is therefore Stefan-flow dominated, and the factor 1/(1 − x_v)
is about 5.5. The paper's Eq. 38 requires P > 2p*, so it is not valid in this regime. Our axis rate of 0.96 mm/h
against the paper-style 1-D estimate of 0.07 mm/h breaks down as:

| factor | effect |
|---|---|
| Stefan flow | × 5.5 |
| Chapman–Enskog vs Kaldis D | × 1.8 |
| Si₂C as a carbon carrier | × 1.3 |
| 2-D convergence (source wider than the seed, its rim ~15 K hotter) | × 2.5 near the seed |

With the paper's assumptions (Kaldis D, inert walls, 700 Pa) our model gives 0.13 mm/h at the seed centre. The
paper reports 0.04–0.06 mm/h for ΔT ≈ 20 K in its own furnace, whose source–seed distance is not given.

**What this means:** the thermodynamics (activities) and the thermal field agree with the paper, so the absolute
growth rate is where the uncertainty lies. At 2 Torr it is uncertain by about 2–3×, through D and the Stefan
regime. A single measured boule thickness would pin it down.

## Wafer-resolved 2D nucleation: local tilt, facet, polytype hazard (`nucleation_map.py`)

The earlier hazard used one terrace width for the whole seed: the nominal 3.6 nm of a flat 4° surface. It now uses an
(r, φ) map, with 36 φ sectors per front ring, recomputed at every output:

* **Local tilt** from the grown-thickness profile: tan θ_loc = |tan θ₀ x̂ − h′(r) r̂|. φ is measured from the off-cut direction.
* **Facet (Brice/Voronkov, written for vapour growth).** The singular (000-1) face needs σ_f = √(σ_v σ₁) to keep pace with
  the flank, with σ₁ = 19βΩ₂/(2x_s kT) (BCF spiral). It therefore lags behind the dome by
  δ = (σ_f − σ_v)/(dσ/dT · G_T), where G_T is the axial temperature gradient in the crystal behind the front centre.
  The facet is the set h_c ≥ max h_c − δ, with h_c = h − tan θ₀ x.
* **Terraces.** Flank: h_BL/tan θ_loc. Facet: λ_sp = 19r* at σ_f, provided the facet holds at least one TSD
  (ρ_TSD = 10³ cm⁻²); otherwise the facet radius.
* **Hazard.** H_α(r, φ) = ∫J_α dt from the BCF-averaged CNT rate at the local σ (σ_f on the facet) and L. The expected
  nuclei are ΣH_α dA, split by polytype and by recipe stage, plus the facet share.
* **Margin** = σ_facet / σ_onset, where σ_onset gives one nucleus per facet per hour. It is reported per output and as the
  run maximum. Because the absolute nucleus count scales as exp(−β²…), the margin is the robust number to watch.

Generic 150 mm furnace, full recipe:
- During growth the facet is 18–88 mm across, 38–72 mm off-centre on the up-step side (the polycrystal ring slows the
  seed rim, so the facet sits far out). δ ≈ 0.3–3 mm, G_T ≈ 1.9–2.5 K/mm in the crystal, maximum front slope 10°.
- The margin peaks at 0.37 (4H), 0.33 (6H) and 0.32 (3C) about 2 h into growth. Expected nuclei ≈ 1e-48: clean step flow.
  (Numbers for the current generic furnace: coil −60 mm, 5 Torr, reacting source bed.)

### Seed-edge guardrail (Yang et al. 2022)

Wall faces within 10 mm of the seed edge report S = 1 + σ_wall, with the supersaturation taken relative to SiC + C at the
wall temperature. The heterogeneous rate is J = J₀ exp(−ΔG*/kT), ΔG* = f·16πγ³Ω²/[3(kT ln S)²], with
J₀ = 10³⁰ m⁻² s⁻¹. f γ³ is calibrated so that J(1.43, 2700 K) = 1 m⁻² h⁻¹ (γ_eff ≈ 0.42 J/m²), which reproduces Yang's
onset under that prefactor. The outputs are the peak S, its location, the hours at or above 1.43, and the expected edge
nuclei. Generic furnace: S_max = 1.06.

### Start-up: conditioning hold and pump-down shape

New recipe keys: `tHold` (hours at Phigh and setpoint before pumping) and `pumpShape` (`"log"` or `"linear"`). Output and
coupling steps refine to max(tPump/12, 1 min) through pump-down and the first growth hour, in both engines. Results for
the generic furnace are in the README table. The ramp shape moves peak σ by under 10 % and no variant reaches the onset.

## Open-data checks (no experiments of our own)

| quantity | open source | model |
|---|---|---|
| p_Si over SiC at 2500 K | Lilov: 1.4 Torr = 187 Pa, ×2.6 per 100 K (quoted in arXiv:1103.3552) | 126 Pa, ×2.6 per 100 K |
| growth rate | 0.34–0.38 mm/h at 20 mbar, 75 mm (Arzig et al., arXiv:1912.06506); 0.1–0.3 mm/h at 5–20 mbar; 0.2–2.5 mm/h at 2–50 Torr (US 6,780,243) | 0.2 mm/h at 5 Torr (generic, porous source bed) |
| facet slope at rim | ~10°, rising to ~20° on the flanks (Arzig et al.) | max front slope 10° |
| facet steps | 0.5 nm half-unit-cell trains on the C-facet (Materials 14, 6816) | spiral arms 0.5 nm |
| where inclusions form | at early stages and on facets (US 8,410,488); at the facet–flank transition behind step pile-ups (MSF 1062, 89) | margin highest at start-up, hazard concentrated on the facet |
| TSD density | ~1 × 10³ cm⁻² (Arzig et al., Table 1) | used as the spiral supply |
| facet N enrichment | 20–50 % higher, darker core (patent literature, Dudley group) | Boule appearance colour |

The Taucher et al. 2024 material-property calibration (CrystEngComm 26, 6322) is not open access. Sending the PDF would
let us compare its calibrated conductivities and emissivities with ours.

## Studio windows

* **Boule.** Half-boule cut along the off-cut plane: growth striations every 2 h, facet core track, wafer map
  (appearance, rate, σ, terrace width, 2D hazard, facet and off-cut). Click the wafer map to move the probe.
* **Morphology.** At the probe: BCF step train (Studio 4/5 `steps.js`) on the flank, or the facet double spiral.
  Shows x_s, σ_s,max, N*, ΔG*/kT and J per polytype.
* **Atoms.**
  - 4H-lattice KMC (Studio 4/5 `kmc.js`) at the probe T and vapour C/Si.
  - Registry island KMC: correct vs faulted stacking, what-if Δμ.
  - Polytype viewer.
  - The KMC helical boundary needs Ns ≡ 0 mod 4 (the 4H period). The older studios used Ns = 4 and never hit this.

## What the COMSOL demo sets up, and what we do

| COMSOL "SiC Epitaxial Growth" (6.2) | here |
|---|---|
| Magnetic Fields, frequency domain, homogenised multi-turn coil, magnetic insulation far away | same formulation (ψ = rA_φ), far boundary ψ = 0, coil turns from the drawing |
| Heat Transfer in Solids and Fluids + Electromagnetic Heating | same, with k(T), PID on a pyrometer and felt ageing |
| Surface-to-Surface Radiation (diffuse) | **growth cavity: view-factor radiosity** (ray-traced, see below); other gas gaps: effective conductivity; outside: aperture view factors |
| Laminar Flow with gravity (buoyancy) | not solved; the Rayleigh number shows it is negligible at growth pressure |
| Transport of Diluted Species, one lumped species, tabulated deposition rate | three species with thermochemistry, Stefan flow, Si/C activities, reactive walls |
| Boundary ODE for layer thickness | boule thickness per column, cavity cells convert to crystal |
| Solver: stationary MF, then transient MF + HT + flow + radiation, then + species | stationary induction re-solved when σ(T) drifts; implicit heat steps; quasi-steady transport at each output |

## Calibration status

* **Furnace heat balance (private 144 mm furnace).** Material laws and knobs come from Studio 5's fit to
  log 1794906604: felt k × 0.8, pore-gas share 1.8, ageing 0.07 /h. With the induction solver the
  coil-to-load efficiency refits from 0.58 to 0.69. Generator power then follows the log through the 2 Torr
  growth phase, including the rise from felt ageing (studio Run tab, log overlay).
* **Condensation coefficient α = 0.1:** a prior. The growth rate is diffusion-limited and only weakly
  sensitive (0.98 → 0.51 mm/h for α = 1 → 0.1 at the seed centre). σ_v at the seed is strongly sensitive
  (0.02 → 0.10), and σ_v drives nucleation. Calibrate α against a measured boule thickness, or replace it
  with seed partial pressures from CFD. With α = 0.1 the logged recipe gives about 20 mm at the centre and
  13 mm at the edge.
* **Edge energy and x_s:** priors (see the physics-corrections note).

## Source bed, polycrystal and calibration (31 December 2026)

Full physics and numbers: README §8–10. In short:

* **Source bed** (`source_bed.py`, `bed.js`): the powder is a porous Hertz–Knudsen bed inside the vapour domain. Per cell
  it keeps SiC, residual carbon and liquid Si (exact Si and C bookkeeping); carbon-buffered grains (a_C = 1) graphitize,
  carbon-free grains stay stoichiometric; pores close at ε = 0.35; D ε^1.5 and a composition-dependent conductivity
  feed back on transport and heat. Stats per output: `source_SiC_left_frac`, `source_graphitized_frac`,
  `source_utilization`, `source_recryst_g`, `source_porosity_min`; snapshots carry the per-cell map (`fields[].bed`).
* **Porous plate**: `process.porous_plate = {gap_mm, thickness_mm, porosity}` inserts Chen's PG plate as a bed with a
  graphite skeleton. Generic furnace: +30 % crystal, +28 % source use (Chen: +33 %, +29 %).
* **Polycrystal** (`poly_deposit.py`): wall siliconization dose → passivation α_w/(1 + δ/δ0); nucleation by the Yang
  rate or on a siliconized face with σ_wall > 0; stoichiometric growth; cells fill when Σ h·A ≥ V and join the heat
  and transport meshes. Snapshots carry `fields[].poly` (films and filled cells).
* **Calibration** (`surrogate.py`, `scripts/calibrate_taucher.py`): SE-ARD GP, one-at-a-time sensitivity, Metropolis
  posterior; reproduces Taucher et al. 2024 Tables 2–3. `sample_model` builds the surrogate for this model's own
  parameters.
* **Generic example furnace**: the coil now sits 60 mm lower (`coil.shift_mm = -60`) so the bottom corner of the source is
  its hottest point, as in industrial hot zones and in Chen's furnace; growth pressure 5 Torr (667 Pa). With the coil
  centred, the bottom of the source was colder than the seed and the porous bed fed the seed's own vapour back into it.

## SiC Growth Studio (formerly Studio 7)

**Fixes, 1 January 2027.**
* The Furnace tab no longer jumps to Analyze → Geometry after visiting Analyze (the two pages shared the id `furnace`).
* Boule, Morphology and Atoms follow a run while it computes (live front profiles), and only ever show the current
  furnace's run.
* Boule: the front is drawn smoothed over 4 mm in r. The finite-volume front is a staircase on the mesh, so column
  rates scatter cell by cell; integrated, that drew one-cell "ripples" that no real boule has. The furnace model is
  unchanged; only the windows smooth.
* Morphology shows an example 4° step train before any run.
* Atoms, step flow: flux lowered from ln(F/ν) = −10 to −12.5 (and ∝ 1/L² on wider terraces). At −10 adatoms met each
  other before reaching a step, so terraces filled with islands (15 step crossings per row instead of Ns = 4); at −12.5
  the train stays at Ns crossings. The surface is drawn as the top bilayer plus step risers, 2 × 2 periodic images
  with the helical drop across x, the cell outlined, and isolated adatoms in gold. 2D islands are folded across the
  periodic seams (circular mean), so an island on an edge is drawn whole.
* Porous graphite drawn inside a source region is treated as a graphite plate, not as SiC powder.
* Square corners everywhere, Inter / JetBrains Mono type; the studio is called SiC Growth Studio.

The front screen is a live 3D cutaway of the furnace (three.js r147, bundled in the HTML so it works offline).
It is built from the region grid of whatever drawing is loaded:

* revolved surfaces where solids meet gas or the outside, with section planes coloured from the temperature field
* black-body glow and bloom
* glass quartz and a pulsing coil whose brightness follows the generator power
* vapour particles (Si violet, Si₂C cyan, SiC₂ amber) that follow the computed −∇p of each species
* the boule growing under the seed

During a run, the engine streams frames every 0.5 h of simulated time. The **risk HUD** shows:

* seed temperature, growth rate, boule thickness
* SiC supersaturation
* polytype risk (expected 2D nuclei so far)
* Si-droplet risk (a_Si) and graphite-inclusion risk (a_C)
* front shape (edge/centre rate)
* Si uptake by the walls
* source graphitized (% of volume), source SiC left (% of charge), polycrystal deposit (g)

The source in the cut plane and on the 3D surfaces darkens to charcoal as it graphitizes and turns pale where it
recrystallizes; polycrystal is drawn in olive, films at their true thickness and filled cells as solid crust. The console
has a porous-plate toggle; the plate turns from graphite grey to green as SiC fills its pores.

Event toasts mark stage changes, regime flips and milestones. Afterwards the timeline scrubs or replays the run.
The Studio 6 instruments live under **Analyze**, which adds charts for a_C, a_Si and the silicon budget.

## Studio 6 (Analyze tab)

`studio/dist/SiC_Growth_Studio.html` is one self-contained file. Open it directly (browser engine, runs in a
Web Worker) or run `sic-pvt studio` (Python engine, local server; the header chip turns green).

* **Furnace tab:** drop a DXF or furnace.json, click regions to set material and role, live checks, settings
  (coil frequency, generator limit, efficiency, coil shift, felt, off-cut, α, grid), steady state with
  temperature and induction-heat maps.
* **Run tab:** recipe, run, log overlay (CSV with time, pyrometer, power), and the key numbers.
* **Fields tab:** T, induction heat, p_SiC₂, p_Si and local carrier supersaturation at any saved time.
* **Seed & nucleation tab:** front profiles; the surface kinetics (edge energy, x_s, terrace multiple, ES barrier)
  re-evaluated instantly from the stored profiles; a regime map.

Rebuild after editing `studio/src`: `python scripts/build_studio.py`.

## VesselTwin

`integrations/vesseltwin/sic_pvt.py` is a drop-in vessel. Copy it into `VesselTwin/vessels/` and install this
package in that environment. Tier 0 is the Damköhler number of the seed surface. Tier 1 is a cached steady
furnace plus transport and nucleation per Monte Carlo sample, giving bands on growth rate, σ_v, nuclei per
hour and power. `SIC_PVT_FURNACE` selects the spec.

## Not yet modelled (roadmap)

1. Si:C stoichiometry at the crystal surface (coupled species boundary condition) and Si loss through
   porous graphite and reaction with walls. These set the Si/C ratio at the front, which matters for polytype.
2. Surface-to-surface radiation in the other gas gaps (felt channels, sight holes), and a wall-inventory model of the siliconised layer.
3. Source evolution (graphitisation front, recrystallisation, porosity) over long runs.
4. Gas convection (small at a few Torr; needed at high pressure) and thermal diffusion.
5. Thermoelastic stress and dislocation density (Alexander–Haasen) in the boule.
6. Benchmark against your COMSOL model: export T along the axis and the seed from COMSOL, then compare
   with `sic-pvt steady` on the same drawing.
