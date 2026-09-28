# SiC PVT Nucleation Digital Twin

Multiscale modeling tools for early-stage 4H-SiC PVT growth on vicinal C-face seeds. The project connects reactor-scale CFD fields to surface diffusion, step-flow capture, terrace nucleation, and polytype-risk metrics.

## Model layers

```text
CFD: T(r, phi, t), J_Si, J_Si2C, J_SiC2
        |
        v
BCF / vicinal KMC: surface diffusion, step capture, cluster stability
        |
        v
Wafer model: step-flow probability, nucleation hazard, polytype risk
        |
        v
Experiment: AFM, Raman/XRD, growth rate, composition, edge defects
```

The current implementation has two complementary levels:

- `sic_pvt.wafer_model`: the existing fast radial/wafer-scale reduced model.
- `sic_pvt.kmc.vicinal`: a transparent rejection-free reference KMC model for a periodic stepped surface.

The KMC model is intentionally an auditable reference backend. ReaxFF and DFT provide chemistry-specific barriers; a faster backend such as kmos can be introduced only after this reference model is validated.

## Scientific basis

The model incorporates the graphite-buffered SiC vapor species `Si`, `Si2C`, and `SiC2`, C-face 4H polytype competition, BCF terrace buildup, and the vicinal step-sink mechanism reported in:

> P. Su, X. Chen, W. Ai, “Sub-monolayer nucleation dynamics and modified scaling behavior on 3C-SiC(0001) vicinal surfaces: A lattice kinetic Monte Carlo study,” *Vacuum* 255 (2027) 115842.

That paper reports a stepped-surface scaling exponent of `0.365 +/- 0.016`, compared with approximately `0.5` for an ideal flat surface. We use these as validation benchmarks, not hard-coded model constants.

The provisional critical nucleus hypothesis is `i = 2`: dimers are metastable and clusters of three or more atoms are treated as stable until ReaxFF/DFT tests establish the actual value for our 4H-SiC C-face chemistry.

## Quick start

Create an environment and install the package:

```bash
python -m venv .venv
source .venv/bin/activate
pip install -e '.[dev]'
```

Run the full tests:

```bash
pytest
```

Run one local CFD-cell KMC ensemble:

```bash
python scripts/run_vicinal_cell.py \
  --temperature-K 2500 \
  --terrace-width-nm 3.595 \
  --duration-s 1e-8 \
  --ensemble 4
```

The output includes mean and standard deviation for stable-cluster density, step-capture probability, diffusion hops, and deposited species counts.

## Repository map

```text
src/sic_pvt/                 Python model library
  kmc/vicinal.py             stepped-surface reference KMC
  kmc/coupling.py            CFD-cell ensemble interface
  wafer_model.py             reduced wafer-scale model
configs/                     reproducible model configurations
data/                        CFD data, barriers, and provenance tables
dft/                         atomistic geometry and job staging inputs
reaxff/                     periodic C/Si AMS ReaxFF starting structures
scripts/                     model and analysis entry points
tests/                       unit and regression tests
docs/                        coupling and workflow notes
```

Generated trajectories, AMS result directories, large figures, and local paper archives are intentionally excluded from the repository. ReaxFF force-field files and structures are included only where needed to reproduce the staged pilot inputs; check licensing and institutional data policy before redistributing them.

## ReaxFF calibration workflow

The ReaxFF pilot uses periodic cells and the C/Si force field staged under `reaxff/csi_growth_pilot_20260923`.

The intended sequence is:

1. Minimize the periodic clean terrace and one-bilayer step structures.
2. Validate substrate-only 2500 K dynamics.
3. Deposit Si, Si2C, and SiC2 above the lower bilayer, offset from the step edge.
4. Extract adsorption, dissociation, diffusion, step-attachment, cluster-lifetime, and stacking events.
5. Replace the provisional KMC barriers with event-specific ReaxFF/DFT values and uncertainty ranges.

The ReaxFF runs are local chemistry calibration, not wafer-scale growth simulations. The current gun inputs use a global 2500 K thermostat and explicit periodic cells. Charge stability must be checked before treating any trajectory as physical data.

### Stability matrix

Stage the next diagnostic milestone with:

```bash
PYTHONPATH="$PWD/scripts:$PWD/src" \
python scripts/stage_reaxff_stability_matrix.py
```

This creates `reaxff/csi_growth_pilot_20260923/07_stability_matrix` with
substrate-only controls plus Si deposition at `0.004`, `0.006`, and
`0.012 Å/fs`, initial heights of `4`, `5`, and `6 Å`, and both `slab_neutral`
and `unconstrained` charge modes. If the EEM charge solve is unstable for the
selected force field, stage the diagnostic set with `--charge-modes no_charges`;
this uses `Engine ReaxFF / Charges / Solver None` and omits charge properties.
These are short 5,000-step diagnostics.

Launch each case from its own directory so the relative force-field path
resolves correctly. Summarize logs with:

```bash
python scripts/analyze_reaxff_stability.py
```

Only trajectories that survive insertion without EEM charge failure should be
used to extract sticking, bond formation, energy, charge, and KMC-rate data.

For completed no-charge runs, extract the RKF histories with the AMS Python
environment:

```bash
/Applications/AMS2025.106.app/Contents/Resources/amshome/bin/amspython \
  scripts/extract_reaxff_no_charge_data.py \
  reaxff/csi_growth_pilot_20260923/07_stability_matrix
```

This writes `reaxff_no_charge_metrics.csv` and
`reaxff_no_charge_summary.md`. The extraction reports closest approach,
projectile bond order, energies, temperature extrema, and final molecule
count. The no-charge campaign is a dynamics/sticking diagnostic only: it does
not provide charge transfer and should not be converted directly into a
growth rate when the substrate fragments or no projectile bond forms.

### Validation campaign

The reproducible no-charge validation campaign is staged with:

```bash
PYTHONPATH="$PWD/scripts:$PWD/src" \
python scripts/stage_reaxff_validation_campaign.py --mode minimization

# Run the two precautionary minimizations first, then stage the campaign.
PYTHONPATH="$PWD/scripts:$PWD/src" \
python scripts/stage_reaxff_validation_campaign.py --mode controls
```

The campaign first runs six substrate-only controls (two surfaces and three
replicas), followed by 36 deposition cases covering `Si`, `Si2C`, and `SiC2`,
two impact speeds (`0.004` and `0.012 Angstrom/fs`), and three replicas. Every
run uses a periodic cell, a 0.1 fs timestep, a global 2500 K Berendsen
thermostat, and `Charges / Solver None`. Molecules are inserted after a 2 ps
equilibration at 4 Angstrom above the lower bilayer, offset from the step edge.
The bottom atoms are constrained only during the precautionary geometry
minimization; they are mobile during all MD runs.

Launchers and manifests are written under
`reaxff/csi_growth_pilot_20260923/08_validation_campaign`. After completion,
extract the histories with:

```bash
/Applications/AMS2025.106.app/Contents/Resources/amshome/bin/amspython \
  scripts/extract_reaxff_no_charge_data.py \
  reaxff/csi_growth_pilot_20260923/08_validation_campaign
```

These runs are a chemistry/sticking gate for later KMC parameterization. They
are not themselves a wafer-scale growth-rate calculation, especially if the
substrate heats, fragments, or fails to retain the incoming species.

## KMC validation gates

Before coupling KMC predictions to the wafer model, verify:

1. Flat-terrain diffusion and deposition behave sensibly.
2. Adding periodic steps increases capture and decreases terrace buildup.
3. Wider terraces increase stable terrace-cluster density.
4. Flux and temperature sweeps reproduce the expected competition between deposition and diffusion.
5. The flat-surface exponent approaches the classical benchmark and the stepped-surface exponent is compared with `0.365 +/- 0.016`.
6. Critical size is measured from cluster lifetimes rather than assumed permanently.

## Status and limitations

The wafer model is a reduced screening model. The vicinal KMC is a reference implementation, not yet a production-scale simulator. Diffusion barriers in the reference configuration are literature priors, and the current 4H C-face step chemistry, polytype-specific nucleation barriers, and Ce effects still require atomistic calibration.

Ce is deliberately deferred until the clean C/Si workflow is validated. Later Ce extensions will modify adsorption, step binding, diffusion, cluster stability, and site blocking using the same CFD-to-KMC interface.

## Reproducibility

All internal units are SI unless a field explicitly declares otherwise. Every production parameter should carry a source, applicability note, uncertainty, and calibration status in `data/parameter_registry.yaml` or the relevant barrier table.
