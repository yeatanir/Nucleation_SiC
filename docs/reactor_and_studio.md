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
| Vapour | Si, Si₂C, SiC₂ in Ar. Chapman–Enskog diffusivities with a Stefan factor 1/(1 − x_v); Hertz–Knudsen at source and crystal; SiC + C equilibrium pressures (Vallejos-Burgos 2026, van't Hoff). | `test_transport_conserves_carbon_and_vanishes_isothermally` |
| Growth front | σ_v = (p_Si₂C + 2p_SiC₂)/(equilibrium at T_front) − 1; rate from the net carbon flux; cavity cells convert to crystal as the thickness grows. | `test_short_run_grows_a_boule` |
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

## Studio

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
2. Full surface-to-surface radiation in the cavity (view-factor matrix) instead of effective conductivity.
3. Source evolution (graphitisation front, recrystallisation, porosity) over long runs.
4. Gas convection (small at a few Torr; needed at high pressure) and thermal diffusion.
5. Thermoelastic stress and dislocation density (Alexander–Haasen) in the boule.
6. Benchmark against your COMSOL model: export T along the axis and the seed from COMSOL, then compare
   with `sic-pvt steady` on the same drawing.
