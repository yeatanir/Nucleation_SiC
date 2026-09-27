# Sprint 2 Plan: 165-mm Wafer-Scale Step-Flow and 2D-Nucleation Map

## Objective

Build a cheap virtual-wafer model that answers:

`Where on the 165-mm C-face 4H-SiC seed does step-flow occur, where does 2D nucleation occur, and when?`

This is a reduced multiscale model, not atomistic KMC over the wafer. KMC will later provide local rate laws and surrogate calibration.

## Scale Facts

For a 165 mm seed:

- radius: 82.5 mm
- wafer area: `pi * (82.5 mm)^2 = 21382 mm2 = 213.8 cm2`
- ideal 1BL terrace width at 4 degrees: `3.595 nm`
- ideal terrace spacings across the diameter: about `4.59e7`
- ideal total step-edge length: `A / L = 5.9e6 m`, about 5900 km

This huge pre-existing step length is why the 4 degree offcut can strongly favor step-flow, provided the surface does not bunch into wide terraces.

## Deliverables

1. Circular 165-mm mesh with radial and azimuthal bins.
2. Per-cell fields:
   - `r`, `phi`, `area`
   - `T_seed`
   - `J_Si`, `J_SiC2`, `J_Si2C`
   - arriving Si/C
   - terrace width, step height, step density
   - BCF center buildup
   - `H_4H`, `H_6H`, `H_3C`
   - `P_step_flow`, `P_2D_nuc`
3. Wafer maps:
   - temperature
   - carbon flux
   - SiC2 flux
   - terrace width
   - step-flow probability
   - total nucleation hazard
   - 4H/6H/3C hazard
   - predicted dominant polytype
4. Recipe comparison:
   - instant drop
   - linear drop
   - tau = 5 min
   - current ramp
   - tau = 60 min
   - current without 2 Torr hold
   - current with 2 Torr hold
5. Summary metrics:
   - area-weighted step-flow probability
   - area-weighted 2D-nucleation probability
   - expected 4H/6H/3C nuclei over the wafer
   - expected foreign nuclei `N_3C + N_6H`
   - probability of at least one foreign nucleus

## First-Run Assumptions

This first wafer model uses a reduced hazard law. It is intentionally not a calibrated polytype predictor.

- Source vapor: graphite-buffered SiC(s)+C(graphite), loaded from `data/parameter_registry.yaml`.
- Transport: resolved `1/P_total` scaling only below the 20 Torr diffusive-transition guardrail.
- High-pressure segment: unresolved by default; no silent 600-to-2 Torr inverse-pressure extrapolation.
- Terrace population: initially deterministic 1BL/2BL/4BL or a simple radial bunched-tail scenario.
- Nucleation law: BCF-buildup-driven phenomenological intensity with configurable optimistic/nominal/pessimistic kinetic parameters.

## Next Calibration Inputs

- Shiramomo et al. 2012 for C-face 4H/6H 2D nucleation thermodynamics.
- Kakimoto et al. 2011 for PVT polytype thermodynamic mapping.
- Interrupted-growth AFM at center, mid-radius, outer radius, and near-edge after 600 Torr conditioning, 35 Torr, 8 Torr, 2 Torr, and 2 Torr hold.
- Surface diffusion, ES, and attachment barriers prioritized by sensitivity ranking.
