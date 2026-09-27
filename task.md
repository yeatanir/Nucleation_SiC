# TASK: Build and Run the 4° C-face 4H-SiC PVT Startup / Nucleation-Control Model

## Role

You are Codex working as a computational materials scientist and scientific software engineer. Build a reproducible research codebase that tests the hypothesis that a high-Ar-pressure thermal conditioning stage followed by a slow, approximately exponential pressure reduction controls the onset of PVT growth, suppresses secondary 2D nucleation, preserves 4H step-flow, and manages the surface Si/C ratio on a nominal 4° off-cut C-face 4H-SiC seed.

Read `README.md` and `data/parameter_registry.yaml` before writing code.

Do not silently replace literature quantities with guessed values. Every physical parameter used in a production calculation must come from the registry or be explicitly marked as a sensitivity variable / assumption.

---

# A. Non-negotiable scientific requirements

1. Keep **near-interface composition diffusion** and **surface adatom diffusion** as separate models and separate variable names.
   - Tairov `D_C ~ 4e-12 cm2/s` and `D_Si ~ 1.5e-12 cm2/s` belong to composition relaxation near the growth front.
   - They must never be passed to a terrace random-walk / BCF surface-diffusion term.

2. Keep at least three composition levels distinct:
   - vapor elemental Si/C;
   - adsorbed/surface Si/C;
   - incorporated crystal Si/C.

3. Treat the surface as vicinal, not flat.
   - nominal offcut = 4°;
   - initial ideal 1-bilayer terrace width ~3.595 nm;
   - allow multi-bilayer steps / a terrace-width distribution;
   - record offcut azimuth as an input even if initially unknown.

4. The real furnace history is a time-dependent boundary condition.
   - Do not run the production model at one constant pressure/flux and claim it represents the recipe.

5. The model must explicitly distinguish:
   - attachment to pre-existing 4H steps;
   - new 2D terrace island nucleation;
   - later, stacking-compatible versus stacking-incompatible island growth.

6. Never calibrate directly against the desired conclusion (“current recipe is good”). Calibrate only against independent literature / experiment observables.

7. Use Vallejos-Burgos, Yost & Abrahamson 2026 as the reactor-side thermodynamic backbone before production transport calculations.
   - Source vapor equilibrium should use the SiC(s)+C(graphite) reference state unless a run explicitly tests another reference.
   - Do not force a congruent 1:1 Si/C source vapor.
   - Do not let Ar pressure directly change equilibrium source Si/C at fixed temperature.
   - Treat `1/P_Ar` as a low-pressure diffusive-window scaling below roughly 20 Torr, not a valid production extrapolation from 600 Torr to 2 Torr.

---

# B. Repository to create

Create a clean repository with approximately this structure:

```text
sic-pvt-nucleation/
├── README.md
├── task.md
├── pyproject.toml
├── environment.yml                 # optional convenience
├── src/
│   └── sic_pvt/
│       ├── __init__.py
│       ├── constants.py
│       ├── units.py
│       ├── provenance.py
│       ├── recipe.py
│       ├── thermo.py
│       ├── gas_transport.py
│       ├── composition_relaxation.py
│       ├── vicinal_geometry.py
│       ├── bcf.py
│       ├── nucleation_2d.py
│       ├── edge_nucleation.py
│       ├── kmc/
│       │   ├── __init__.py
│       │   ├── lattice.py
│       │   ├── events.py
│       │   ├── rates.py
│       │   ├── engine.py
│       │   ├── observables.py
│       │   └── stacking.py
│       ├── calibration.py
│       ├── sensitivity.py
│       ├── optimization.py
│       └── plotting.py
├── data/
│   ├── parameter_registry.yaml
│   ├── recipe_current.yaml
│   ├── literature/
│   │   └── README.md
│   └── dft/
│       ├── README.md
│       └── barriers_template.csv
├── configs/
│   ├── reduced_current_recipe.yaml
│   ├── reduced_fast_drop.yaml
│   ├── reduced_slow_ramp.yaml
│   ├── kmc_smoke.yaml
│   └── kmc_current_recipe.yaml
├── scripts/
│   ├── fit_recipe.py
│   ├── run_reduced.py
│   ├── run_kmc.py
│   ├── run_sweep.py
│   ├── compare_recipes.py
│   └── make_report.py
├── notebooks/
│   ├── 01_recipe_and_tairov.ipynb
│   ├── 02_vicinal_bcf.ipynb
│   ├── 03_nucleation_hazard.ipynb
│   └── 04_kmc_validation.ipynb
├── tests/
│   ├── test_units.py
│   ├── test_recipe.py
│   ├── test_geometry.py
│   ├── test_composition_relaxation.py
│   ├── test_bcf.py
│   ├── test_nucleation.py
│   ├── test_kmc_diffusion.py
│   ├── test_kmc_detailed_balance.py
│   └── test_regression.py
└── outputs/
    └── .gitkeep
```

Use SI units internally. Conversion at I/O boundaries only.

---

# C. Environment and software decision

## C1. Default implementation

Build a transparent Python reference implementation first using:

- Python >= 3.11
- numpy
- scipy
- pandas
- pyyaml
- matplotlib
- pytest
- numba (optional, KMC hot loop)
- ase (for structure / DFT interoperability)

Do not require proprietary software for the core model.

## C2. External KMC-engine spike tests

Before committing the production KMC to a framework, perform two short feasibility spikes:

### kmos

Repository: `https://github.com/mhoffman/kmos`

Test whether it can cleanly represent:

- separate Si/C species;
- A/B/C stacking registry;
- stepped 4H vicinal geometry;
- time-dependent rates / pressure-driven flux;
- layer growth rather than only chemistry on an unchanged surface.

Document pass/fail in `docs/kmos_spike.md` if `docs/` is created.

### SPPARKS

Repository: `https://github.com/spparks/spparks`

Evaluate as the scaling backend. It is attractive because it provides KMC solvers, deposition/diffusion infrastructure, MPI, and Schwoebel-related diffusion functionality. Determine how much custom C++ application code would be required.

### Decision rule

- If kmos can express the model without distorting the physics, it may be used as backend after the reference Python model passes tests.
- If the required KMC exceeds ~1e7-1e8 events per case and Python/Numba is limiting, consider a custom SPPARKS application.
- Otherwise keep the custom Python/Numba engine. Scientific transparency is more important than using an external package.

Do not choose KMCLib as the default only because it is easy to find; its public development is comparatively old.

---

# D. Phase 0 — ingest and verify data

## D1. Load parameter registry

Implement a provenance-aware loader. Each parameter must include:

- name
- value
- units
- category
- source
- status: measured / paper-derived / web-literature / DFT-literature / new-DFT / fit / assumption
- applicability
- uncertainty or range
- notes

The loader must be able to reject a calculation if a required production parameter is still marked `placeholder` unless the run config explicitly says `allow_placeholders: true`.

## D2. Recipe data

Use `data/recipe_current.yaml` as the current transcription. It is not yet authoritative.

The known pressure-ramp points are:

```text
t_min = [0, 36, 72, 108, 144]
P_Torr = [600, 125, 35, 8, 2]
T_C ~ 2046 during the main ramp
```

Fit

`P = A exp(-t/tau)`

and verify approximately:

- A = 567.89 Torr
- tau = 25.4301 min
- R2_log = 0.999249

The test tolerance can be modest because the schedule is based on discrete controller setpoints.

Do not infer missing furnace timings or temperatures silently. Print warnings for unverified segments.

## D3. Recipe alternatives

Programmatically construct:

- `current`: actual staged points / interpolation;
- `instant_drop`: 600 -> 2 Torr over 1-5 min;
- `tau_half`: same endpoints, half fitted tau;
- `tau_double`: same endpoints, double fitted tau;
- `no_2torr_hold`;
- `slow_5h` optional stress test.

All alternatives must end at identical comparison conditions when the purpose is to isolate ramp history.

---

# E. Phase 1 — reduced reactor / transport model

## E1. Species

Track at minimum:

- Si(g)
- Si2C(g)
- SiC2(g)

Create a typed species record containing molecular mass, elemental stoichiometry, equilibrium-pressure model, and transport model.

## E2. First transport law

Version 1 may use the experimentally motivated diffusion-regime scaling only in the low-pressure diffusive window

`J_i proportional to 1/P_Ar`

with a calibrated species-specific prefactor. Vallejos-Burgos et al. 2026 states that below roughly 20 Torr transport is predominantly diffusive with binary diffusivity scaling approximately as `1/P_total`, while convective transport becomes relevant above roughly 20 Torr. Therefore, do not extrapolate `1/P_Ar` across the entire 600 -> 2 Torr recipe as a production flux law.

Implement as

`J_i(t) = J_i_ref * g_T,i(Ts,Tseed) * g_source,i(source_state) * (P_ref/P_Ar(t))`.

Keep `g_T` and `g_source` modular. If the data are not available, use dimensionless sensitivity parameters rather than fabricated absolute values. For the production reactor-side source term, first compute `p_i^eq(T_source)` from graphite-buffered SiC(s)+C(graphite) thermodynamics.

Calculate elemental fluxes:

`J_Si_elem = J_Si + J_SiC2 + 2*J_Si2C`

`J_C_elem  = 2*J_SiC2 + J_Si2C`

`SiC_ratio_gas = J_Si_elem / J_C_elem`.

## E3. Later transport upgrade

Create interfaces so a later model can plug in:

- equilibrium partial pressures from thermochemistry;
- Chapman-Enskog binary diffusivities in Ar;
- multicomponent Stefan-Maxwell transport;
- graphite-wall reactions;
- source porosity / grain-size evolution;
- source-seed gap.

Do not block Version 1 on this upgrade.

## E4. Source morphology parameter

Include source grain size because Tairov reports a strong influence on vapor Si/C (~4 to ~1.3 when average SiC grain size changed from ~0.06 mm to ~2-3 mm at ~2000 °C in the historical experiment).

For Version 1 this may be a calibrated empirical modifier, not a first-principles powder model.

---

# F. Phase 2 — near-interface composition relaxation

Implement a distinct module for the Tairov composition-relaxation physics.

Registry defaults:

- `D_comp_C = 4e-12 cm2/s`
- `D_comp_Si = 1.5e-12 cm2/s`
- `delta_comp = 10 Å`

Convert to SI internally.

Calculate:

`V_D_i = D_i/delta`

and verify:

- V_D,C ~1.44 mm/h
- V_D,Si ~0.54 mm/h

Calculate:

`chi_i = V_growth * delta / D_i`.

The module should expose both the dimensionless diagnostic and a simple relaxation ODE:

`dX_i/dt = (X_i_eq - X_i)/tau_i + arrival_i - incorporation_i`

where

`tau_i = delta^2 / D_i`.

The exact Tairov analytical expression may be added only after manually checking the scanned equation. Do not trust OCR for the exponent structure.

Use `N_Si/N_C ~1.2` only as a calibration datum from the historical conditions, not as a hard constraint for all runs.

---

# G. Phase 3 — vicinal geometry and BCF model

## G1. Geometry

Registry values:

- 4H `a = 3.073 Å`
- 4H `c = 10.053 Å`
- bilayer height = `2.51325 Å`
- nominal offcut = `4 deg`

Verify:

`L_1BL = h/tan(4deg) ~3.595 nm`.

Allow a step-height multiplier `m_BL` so:

`L = m_BL*h/tan(theta)`.

Accept either:

- deterministic m_BL;
- discrete probability distribution;
- empirical AFM terrace-width histogram.

## G2. BCF PDE / quasi-steady solver

For each mobile surface species:

`dn_i/dt = D_s,i d2n_i/dx2 + F_i - n_i/tau_des,i`

with step boundary conditions containing finite attachment coefficients if available.

Implement in two levels:

1. analytical perfect-sink / no-desorption result for unit tests;
2. finite-difference or boundary-value solver for finite kinetics.

Analytical test:

`n_max - n_step = F*L^2/(8*D_s)`.

## G3. Diffusion length

Calculate

`lambda_i = sqrt(D_s,i * tau_res,i)`.

Track `lambda_i/L`. Large values should favor capture by existing steps; small values should favor local buildup / nucleation.

## G4. Step relaxation

Create at least one phenomenological step-relaxation state variable so the model can represent Tairov’s “step train needs time to rearrange” argument.

Initial option:

`dL_eff/dt = (L_eq(S,T,SiC_ratio) - L_eff)/tau_step`

or use a step-density variable.

`t_step` should remain a sensitivity parameter until KMC / AFM calibrates it.

Do not choose `tau_step = 25.43 min` merely because it matches the recipe.

---

# H. Phase 4 — 2D nucleation model

## H1. Classical 2D model

Implement for alpha in {3C, 4H, 6H}:

`DeltaG_alpha(r) = 2*pi*r*beta_alpha - pi*r^2*Delta_mu_alpha/Omega2D`

`rstar_alpha = beta_alpha*Omega2D/Delta_mu_alpha`

`DeltaGstar_alpha = pi*beta_alpha^2*Omega2D/Delta_mu_alpha`

`J_alpha = J0_alpha * exp(-DeltaGstar_alpha/(kBT))`.

Allow anisotropic islands later by replacing the circular line tension with orientation-dependent edge energies.

## H2. Polytype constraint

Use Tairov’s approximate historical result

`DeltaGstar_6H / DeltaGstar_3C ~ 2`

as a calibration / plausibility constraint in the relevant benchmark, not as an identity that must hold in every modern run.

## H3. Integrated hazard

For each terrace / area:

`H_alpha = integral J_alpha(t) * A_active(t) dt`

`P_alpha = 1 - exp(-H_alpha)`.

Report both instantaneous rates and integrated hazard. The recipe question is path-dependent, so the integrated hazard is more meaningful than the final instantaneous supersaturation alone.

## H4. Couple to BCF

The local nucleation driving force should be linked to the local adatom supersaturation / chemical potential from the BCF surface field, not only to reactor-average pressure.

At minimum implement two selectable modes:

- `reactor_supersaturation` for early tests;
- `surface_concentration` for the preferred model.

---

# I. Phase 5 — seed-edge / crucible heterogeneous nucleation guardrail

Implement the Yang 2022 classical-nucleation model as a **separate diagnostic** from terrace 2D nucleation.

At minimum expose:

- supersaturation alpha;
- geometry / contact-angle factors;
- critical radius;
- critical formation work;
- nucleation frequency.

Reproduce the paper’s reported behavior under its own assumptions, including a preferred seed-edge/crucible corner and a low critical supersaturation near ~1.43.

Do not apply the paper’s ~1.43-1.50 window as a universal modern furnace limit unless the same interfacial-energy assumptions are used.

---

# J. Phase 6 — literature / DFT barrier acquisition

Create `data/dft/barriers_template.csv` with columns:

```text
species,face,polytype,reconstruction,event,initial_site,final_site,step_orientation,Ea_eV,prefactor_s-1,method,source,status,uncertainty_eV,notes
```

## J1. Seed literature priors

Enter as priors, with clear transferability warnings:

- Si terrace migration on bare C-terminated 4H-SiC: ~0.96 eV (graphitization-oriented DFT literature).
- Si terrace migration on Si-terminated surface: ~0.40 eV.
- C terrace migration on Si-terminated surface: ~1.13 eV.
- C on bare C-terminated SiC: do **not** enter 4.6 eV as a normal hop barrier. Literature indicates strongly localized / reconstruction behavior; represent it as `reactive/uncertain` until a growth-relevant pathway is established.

Add Seino & Oshiyama 2021 as a target source for step / ES barriers on the Si-face and as a methodology benchmark.

## J2. Literature search protocol

Search systematically for:

- `Si adatom diffusion 4H-SiC (000-1) C-face DFT`
- `C adatom diffusion 4H-SiC C-face NEB`
- `step diffusion C-face SiC Ehrlich Schwoebel`
- `4H-SiC C-face step attachment DFT`
- `SiC polytype nucleation line energy 3C 4H 6H DFT`

For every candidate value, record:

- surface face and reconstruction;
- coverage;
- chemical potential / termination;
- calculation functional;
- slab thickness;
- whether it is terrace, step, or desorption;
- whether it is actually a migration saddle rather than merely an energy difference.

Never copy a number into the production registry just because it has units of eV.

## J3. New DFT calculations if missing

If a required C-face barrier cannot be found, create a DFT work plan, not fake data.

Minimum DFT tasks:

1. construct 4H-SiC (000-1) C-face slab for the plausible high-T surface state;
2. converge slab thickness, vacuum, k-point density, and lateral cell;
3. optimize Si and C adsorption sites;
4. map a coarse PES;
5. CI-NEB the minimum terrace hop;
6. create representative step geometries consistent with the offcut direction;
7. calculate descending / ascending crossing barrier;
8. calculate step-edge diffusion;
9. calculate attachment at kink if sensitivity analysis shows it matters.

Save every result with structure files, energies, convergence metadata, and provenance.

---

# K. Phase 7 — KMC reference engine

Build a rejection-free BKL / n-fold-way engine unless the kmos spike passes all requirements.

## K1. Lattice / stacking

Use an A/B/C close-packed representation.

Required sequences:

- 4H compatible sequence: ABAC repeating;
- 6H compatible sequence: ABCACB repeating;
- 3C compatible sequence: ABC repeating (expressed in the same registry framework).

Do not merge Si and C into a single particle in the final model.

## K2. Initial surface

Support:

- nominal 4° offcut;
- configurable step-height multiplier;
- user-supplied terrace-width histogram;
- C-face termination;
- periodic boundary along step direction;
- correct registry shift across steps.

Include a smoke-test lattice small enough for visualization and a production lattice large enough to contain many terraces.

## K3. Events

Implement in this order:

Milestone KMC-1:
- deposition Si/C
- terrace diffusion
- perfect absorbing steps
- simple irreversible incorporation

Milestone KMC-2:
- finite step attachment
- detachment
- desorption
- step-edge diffusion
- ES barriers

Milestone KMC-3:
- explicit 4H / 6H / 3C stacking choices
- island nucleation and coalescence
- stacking faults

Milestone KMC-4:
- dynamic step bunching / step-step interaction
- optional dislocations / spiral sources

## K4. Rate consistency

All reverse events must obey detailed balance when the model is set to equilibrium and deposition driving force is zero.

Create a test system where the ratio of forward/reverse rates matches `exp(-DeltaG/kBT)`.

## K5. Observables

Record with physical time:

- arrivals by species
- accepted incorporation by species
- desorption
- diffusion hop counts
- step-captured fraction
- island-captured fraction
- island density
- island size distribution
- nucleation time distribution
- terrace-width distribution
- step-height distribution
- step velocity
- local and global bunching index
- RMS roughness
- Si/C surface ratio
- Si/C incorporated ratio
- 4H / 6H / 3C fraction
- stacking-fault density
- number of polytype-switch nucleation events

Output HDF5 or NetCDF plus compact CSV summaries.

---

# L. Phase 8 — calibration / validation cases

## L1. Recipe fit

Expected:

- tau ~25.43 min
- R2_log ~0.99925

## L2. 4° geometry

Expected:

- one-bilayer ideal terrace ~3.595 nm
- two-bilayer ~7.19 nm
- four-bilayer ~14.38 nm

## L3. Composition relaxation

Expected from Tairov parameters:

- V_D,C ~1.44 mm/h
- V_D,Si ~0.54 mm/h

Generate chi_i vs growth rate from 0.01 to 3 mm/h.

## L4. BCF scaling

Verify numerically:

- doubling L gives ~4x center buildup at fixed F,D in the perfect-sink regime;
- reducing pressure from 600 to 2 Torr with `F~1/P` gives ~300x raw transport multiplier before other feedbacks.

## L5. KMC diffusion

With deposition off and a single random walker, recover analytical 2D diffusion MSD.

## L6. Nucleation statistics

For a toy system with constant nucleation intensity J, the first-event-time distribution must match the exponential / Poisson result.

## L7. Qualitative literature tests

The model should reproduce directionally:

- higher flux -> more islands;
- larger terraces -> more 2D nucleation;
- faster surface diffusion -> fewer islands at fixed flux;
- slower ramp -> lower transient nucleation hazard, up to the point where other effects dominate;
- step flow -> better preservation of starting stacking;
- step bunching -> larger local terraces and increased island hazard.

Do not proceed to recipe optimization until these pass.

---

# M. Phase 9 — run the recipe study

Run an ensemble (not one stochastic trajectory) for each recipe.

Minimum cases:

1. current fitted ramp;
2. instant 600 -> 2 Torr;
3. tau/2;
4. 2*tau;
5. current ramp without the 2 Torr hold;
6. current ramp followed by 0.4 Torr;
7. at least three surface diffusion-barrier sets spanning uncertainty;
8. at least three initial terrace distributions (1BL-dominant, 2BL-dominant, bunched tail);
9. at least three surface Si/C regimes.

Use enough stochastic replicates to obtain confidence intervals on nucleation probability.

Primary outputs:

- integrated unwanted 3C hazard;
- integrated unwanted 6H hazard;
- probability of no secondary island during startup;
- fraction of material incorporated through pre-existing 4H steps;
- step-bunching index;
- mean / 95th percentile terrace width;
- growth-rate history;
- surface Si/C history;
- edge-nucleation guardrail from Yang-type model.

Create a comparison report `outputs/recipe_comparison.md` with plots.

---

# N. Sensitivity analysis

Before claiming mechanistic certainty, run global sensitivity analysis over uncertain quantities:

- Si terrace diffusion barrier C-face;
- C effective mobility / reactive pathway;
- step attachment barriers;
- ES barriers;
- desorption barriers;
- step-relaxation time;
- source species fractions;
- source/seed temperature difference;
- source grain-size modifier;
- terrace-width distribution;
- polytype edge energies / nucleation prefactors.

Use Sobol or Morris screening for the reduced model. For full KMC, use a smaller design informed by the reduced-model sensitivity ranking.

The report must distinguish:

- robust conclusions;
- conclusions that depend on one uncertain barrier;
- parameters whose uncertainty dominates the prediction.

---

# O. Optimization

Only after calibration, solve a constrained recipe optimization problem.

Decision variables can include:

- pressure-ramp tau;
- intermediate pressure setpoints;
- duration of 2 Torr hold;
- final growth pressure;
- seed temperature trajectory;
- source temperature trajectory / DeltaT;

Objective:

maximize integrated growth / average growth rate while penalizing:

- unwanted polytype nucleation;
- roughness / step bunching;
- edge polycrystalline nucleation;
- extreme surface Si/C.

Do not optimize against a single nominal parameter set. Optimize expected performance under uncertainty or require robustness over a parameter ensemble.

---

# P. Figures required in the final report

Generate at least:

1. actual pressure points and exponential fit;
2. P(t), 1/P(t), and predicted flux history;
3. growth-rate history;
4. gas Si/C, surface Si/C, incorporated Si/C vs time;
5. chi_Si and chi_C vs time / growth rate;
6. terrace-width distribution before/after simulated startup;
7. BCF adatom concentration profiles across representative terraces;
8. instantaneous 3C/4H/6H nucleation rates;
9. integrated nucleation hazard vs time;
10. current vs fast vs slow recipe comparison;
11. sensitivity tornado/Sobol plot;
12. KMC morphology snapshots at 600, 125, 35, 8, 2 Torr equivalent times;
13. stacking map showing 4H / 6H / 3C regions if polytype KMC is enabled.

Plots must have units and uncertainty bands where relevant.

---

# Q. Guardrails / things Codex must not do

- Do not call the Tairov 1.5e-12 and 4e-12 cm2/s values terrace surface-diffusion coefficients.
- Do not use the C-face ~4.6 eV energy contrast as a standard C hop barrier without reading the source mechanism.
- Do not assume the furnace “growth temperature” equals the actual seed surface temperature if calibration data later show otherwise.
- Do not infer an absolute supersaturation solely from total Ar pressure.
- Do not assume `Si/C_gas = Si/C_surface = Si/C_solid`.
- Do not assume `L=3.595 nm` after step bunching; this is only the ideal 1-BL geometric value.
- Do not hard-code 3C to be suppressed by the current recipe.
- Do not overfit unknown edge energies to one recipe.
- Do not use a stochastic single run as evidence of a probability.
- Do not hide placeholder values inside code.
- Do not use a CVD Si-face result as a C-face PVT parameter without an applicability warning.

---

# R. First concrete execution plan

The first working scientific result should be produced before full KMC.

## Sprint 1 — reduced model

Deliver:

- recipe parser and fit;
- 1/P transport scaling;
- 4° geometry;
- Tairov composition-relaxation diagnostics;
- BCF perfect-sink model;
- generic 2D nucleation hazard;
- current vs instant vs slow-ramp plots;
- all tests green.

No arbitrary claim of polytype probability is allowed yet if beta/J0 are not calibrated. Instead output relative hazard and the required parameter combinations.

## Sprint 2 — 165-mm virtual wafer map

Deliver first, before a giant KMC:

- circular 165-mm C-face seed mesh with area-weighted cells;
- per-cell `T_seed`, `J_Si`, `J_SiC2`, `J_Si2C`, arriving elemental Si/C, terrace width, step density, BCF terrace buildup, and 3C/4H/6H hazard columns;
- wafer plots for temperature, carbon-carrier flux, terrace width, step-flow probability, total nucleation hazard, 3C/4H/6H hazards, and predicted dominant polytype;
- integrated wafer metrics: step-flow area fraction, 2D-nucleated area fraction, expected total nuclei, expected 3C/6H foreign nuclei, and `P(any foreign nucleus)`;
- recipe comparison for current, instant drop, fast exponential, slow exponential, current without hold, current with 2-Torr hold, and two explicitly named linear comparators.

Linear comparator guardrail:

- `linear_pressure_delayed` means linear in pressure over the full comparison duration. It can look artificially low-risk because it reaches the resolved low-pressure diffusive window very late, so it is a delayed-growth comparator rather than evidence that a linear pressure ramp is superior.
- `log_linear_pressure` is the fairer log-pressure comparator for an approximately exponential pressure program.
- Recipe tables must report both integrated hazard and useful/resolved growth exposure, plus time to 20 Torr.

Paper calibration now available:

- Kakimoto et al. 2011: `Thermodynamic analysis of SiC polytype growth by physical vapor transport method`, Journal of Crystal Growth 324 (2011) 78-81.
- Shiramomo et al. 2012: `Thermodynamical analysis of polytype stability during PVT growth of SiC using 2D nucleation theory`, Journal of Crystal Growth 352 (2012) 177-180.

## Sprint 3 — parameter acquisition

Deliver:

- literature barrier table;
- identify which C-face barriers are truly available;
- DFT plan for missing barriers;
- sensitivity analysis showing which barriers matter most.

## Sprint 4 — KMC morphology

Deliver:

- separate Si/C lattice KMC;
- stepped 4° surface;
- deposition + diffusion + step capture + island nucleation;
- reproduce analytical diffusion / nucleation tests.

## Sprint 5 — polytype KMC

Deliver:

- A/B/C stacking registry;
- 4H, 6H, 3C selection;
- calibrated / uncertainty-aware stacking energies;
- recipe ensemble comparison.

## Sprint 6 — validation / optimization

Deliver:

- compare with AFM/interrupted-growth data if available;
- robust recipe map in {tau, pressure, T, Si/C, terrace width};
- suggested experimental conditions that maximally discriminate between competing mechanisms.

---

# S. Definition of done

The task is complete when the repository can, from one command, run a documented recipe comparison and produce a versioned report containing:

- provenance of every parameter;
- uncertainty ranges;
- current recipe and counterfactuals;
- reactor flux histories;
- composition-relaxation histories;
- BCF / surface concentration results;
- 2D nucleation hazards;
- edge nucleation guardrail;
- KMC ensemble outputs;
- polytype statistics when calibrated;
- sensitivity analysis;
- clear statement of what is demonstrated, what is inferred, and what remains unconstrained.

Example command target:

```bash
python scripts/compare_recipes.py \
  --config configs/kmc_current_recipe.yaml \
  --ensemble 100 \
  --output outputs/current_vs_counterfactuals
```

Then:

```bash
python scripts/make_report.py outputs/current_vs_counterfactuals
```

The final report must never use the word “proved” unless the statement is a mathematical identity or test. For the recipe, use language such as “the model supports”, “is consistent with”, “predicts”, or “is robust over the tested uncertainty range”.
