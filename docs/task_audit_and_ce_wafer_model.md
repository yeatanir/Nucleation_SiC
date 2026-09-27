# Task Audit and CeO2-on-Wafer Model

Date: 2026-08-25

## Bottom Line

No, the full `task.md` is not complete.

The repository has a useful Sprint-1/Sprint-2 reduced model:

- recipe parsing and exponential-pressure fit;
- graphite-buffered SiC(s)+C(graphite) source thermodynamics from Vallejos-Burgos et al. 2026;
- species-resolved Si, SiC2, and Si2C transport bookkeeping;
- separate near-interface Tairov composition-relaxation module;
- 4 degree vicinal geometry and BCF perfect-sink buildup scaling;
- reduced 165-mm wafer mesh with terrace-width, flux, edge-zone, and hazard maps;
- recipe comparison with the linear-pressure guardrail;
- first-pass sensitivity outputs.

The repository does not yet satisfy the full definition of done:

- no calibrated absolute 3C/4H/6H nucleation rates;
- no real multicomponent Stefan-Maxwell or CFD transport;
- no calibrated surface Si/C evolution;
- no AFM-calibrated terrace-width evolution;
- no KMC morphology ensemble;
- no A/B/C polytype KMC statistics;
- no validated Ce thermochemistry;
- no uncertainty-banded final recipe optimization.

Therefore current wafer plots must be treated as reduced-model sensitivity maps, not furnace predictions.

## What CeO2 on the Wafer Changes

Putting CeO2 directly on the wafer is a different experiment from putting CeO2 in the source.

Source-added CeO2 mainly asks:

```text
CeO2 in source -> Ce/O vapor activity -> seed surface chemistry during growth
```

Wafer-preloaded CeO2 asks:

```text
CeO2 on seed -> initial surface coverage -> early step/terrace chemistry -> depletion or redistribution
```

This is experimentally attractive because it directly targets the initial nucleation stage. It is also riskier because it can locally poison steps, roughen the first grown layer, or seed oxide-mediated defects if the dose is too high or nonuniform.

## Reduced Model Added

The code now contains a phenomenological `SurfaceChemistryParameters` layer in `src/sic_pvt/wafer_model.py`.

It introduces dimensionless sensitivity variables:

- CeO2 preload coverage;
- Ce depletion time during startup;
- N2 activity and N2 start time;
- Ce-induced local surface-flux gain;
- Ce-induced step-capture gain;
- polytype-specific Ce barrier shifts;
- polytype-specific N2 barrier shifts;
- Ce x N barrier shifts;
- Ce x N macrostep hazard penalty.

The rate model is intentionally simple:

```text
J_alpha,2D = J_alpha,base
             * BCF_buildup^n
             * temperature_factor
             * edge_factor
             * chemistry_factor_alpha
```

with

```text
chemistry_factor_alpha ~ exp[-DeltaG_chem,alpha / kBT]
```

Positive barrier shifts suppress that nucleation channel. A separate Ce x N macrostep term can increase hazard in bunched regions.

This is not a DFT result. It is a pre-experiment model scaffold for asking which experiment would discriminate between mechanisms.

## New Run Modes

Single-condition CeO2 preload screen:

```bash
python scripts/run_wafer_maps.py \
  --config configs/wafer_165mm_ceo2_preload_screen.yaml \
  --output outputs/recipe_comparison_165mm_ceo2_preload \
  --wafer-maps-output outputs/wafer_maps_ceo2_preload
```

CeO2/N2 experiment matrix under the current pressure recipe:

```bash
python scripts/run_ce_preload_matrix.py \
  --base-config configs/wafer_165mm_reduced.yaml \
  --output outputs/ceo2_preload_matrix
```

The matrix conditions are:

- no Ce, minimal N2;
- CeO2 preload, minimal N2;
- no Ce, N2 from start;
- CeO2 preload, N2 from start;
- CeO2 preload, delayed N2;
- high CeO2 plus high N2 macrostep-stress case.

## What This Can Say Before Experiments

The model can say:

- which mechanism would have to be strong for CeO2 preload to matter;
- whether the same Ce effect is predicted to help everywhere or only in bunched/edge regions;
- whether delayed N2 should reduce Ce x N macrostep risk under the assumed kinetics;
- which radial/azimuthal inspection positions are most diagnostic.

The model cannot yet honestly say:

- the absolute Ce coverage on the seed at 2050 C;
- the real Ce-containing vapor species;
- the real 3C/6H nucleation rate;
- the actual N incorporation profile;
- that Ce will improve the crystal.

Those need interrupted-growth AFM/Raman/SIMS/XPS calibration.

## Best First Experiment Implied by the Model

Use the same pressure and temperature program, then compare:

1. no CeO2, minimal N2;
2. light CeO2 wafer preload, minimal N2;
3. no CeO2, normal N2;
4. light CeO2 wafer preload, normal N2;
5. light CeO2 wafer preload, delayed N2.

The most important readouts are not just final polytype. They are:

- initial terrace width and step height;
- 2D island density;
- macrostep density;
- radial polytype map;
- Ce surface/depth profile;
- N depth profile.

If CeO2 only helps when it is on the wafer, that points to a short-lived initial surface-coverage mechanism. If source CeO2 and wafer CeO2 give similar behavior, vapor-mediated surface chemistry is more likely.
