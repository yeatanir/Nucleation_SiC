# Vicinal KMC Digital-Twin Layer

The 2026 SiC vicinal-surface paper changes the model target from a single
nucleation hazard to a competition between terrace nucleation and capture by
pre-existing steps.

## Current implementation

`src/sic_pvt/kmc/vicinal.py` is a transparent rejection-free reference model.
It contains:

- separate Si and C occupation;
- Si, Si2C, and SiC2 deposition bookkeeping;
- periodic boundaries parallel to the step;
- explicit step columns bounding a terrace;
- Arrhenius terrace diffusion;
- step-capture counting;
- cluster recognition;
- a provisional critical size of `i=2`, meaning clusters of three or more
  atoms are counted as stable.

`src/sic_pvt/kmc/coupling.py` exposes the CFD-cell interface. It accepts local
temperature, terrace width, and molecular fluxes and returns ensemble means and
standard deviations for step capture and stable-cluster density.

## What is provisional

The current barriers are literature priors, not calibrated values:

- Si terrace diffusion: 0.96 eV;
- C terrace diffusion: 1.10 eV;
- Si step-crossing penalty: 0.20 eV;
- critical nucleus size: `i=2`.

These values must be replaced or uncertainty-bounded using ReaxFF and DFT
calculations on the actual 4H-SiC C-face surfaces. Tairov composition-relaxation
diffusivities must not be used as terrace hopping diffusivities.

## Validation sequence

1. Recover flat-surface behavior.
2. Add a periodic step and verify increased step capture.
3. Sweep flux, temperature, and terrace width.
4. Fit the stable-cluster scaling exponent and compare with the paper's
   `0.365 +/- 0.016` vicinal benchmark and the approximately `0.5` flat-surface
   benchmark.
5. Replace priors with ReaxFF/DFT event rates.
6. Run the same local KMC model on CFD seed cells and pass coarse-grained
   step-flow and nucleation observables to the wafer model.

This reference backend remains intentionally simple until its behavior is
validated. A faster backend such as kmos is an implementation optimization,
not a substitute for this validation oracle.
