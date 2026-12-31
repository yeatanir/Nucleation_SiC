# ReaxFF calibration workflow and KMC validation gates

(Moved from the README; unchanged.)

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
