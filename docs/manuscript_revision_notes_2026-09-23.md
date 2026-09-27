# Manuscript Revision Notes

Date: 2026-09-23

These notes track changes made after the internal critique of `docs/manuscript_jcg_cfd_edge_polytypes.md`.

## Major Fixes Made

### 1. False precision removed

The abstract no longer reports three-significant-figure absolute expected nucleus counts. It now emphasizes relative spatial concentration:

- nominal 1BL-to-4BL terrace model: about 88% of reduced risk in the outer 80-82.5 mm band;
- flat 1BL terrace control: about 73-74% of reduced risk in the same band;
- outer 10% wafer area: about 98% reduced risk in the nominal terrace model.

Absolute reduced-risk counts remain in output CSVs but are no longer presented as calibrated probabilities.

### 2. BCF screening separated from CNT

The manuscript now explicitly states that the BCF power-law hazard is a screening metric, not a calibrated CNT rate law. CNT is retained only for critical-nucleus sensitivity estimates because local supersaturation `S_eff(r)` is not available from the flux-only CFD file.

### 3. Flat-terrace control added

New config:

```text
configs/wafer_165mm_cfd_coupled_flat_1bl.yaml
```

New output:

```text
outputs/cfd_coupled_steady_flux_flat_1bl/cfd_coupled_summary.csv
```

Result: edge localization survives with flat terraces, so it is not only imposed by the assumed edge-bunching terrace profile. However, the radial 1BL-to-4BL terrace model increases the absolute reduced risk by about two orders of magnitude.

### 4. Circular correlation removed

The correlation table no longer reports BCF buildup as an independent predictor of hazard. It now distinguishes raw/semi-independent input fields from derived fields.

### 5. Sensitivity and mesh diagnostics added

New diagnostics directory:

```text
outputs/cfd_coupled_diagnostics/
```

Files:

```text
terrace_profile_edge_concentration.csv
mesh_convergence_bplus29.csv
sensitivity_p_Ed_bplus29.csv
temperature_profile_spread_sensitivity.csv
```

Key diagnostic results:

- Edge localization remains robust for buildup exponent `p = 1-3`.
- Nominal p = 2 gives about 87.5% of reduced risk in the 80-82.5 mm band.
- Flat 1BL terraces still give about 73-74% in the same band.
- Mesh refinement keeps the outer-10%-area reduced-risk fraction near 0.98 in the nominal model.
- The exact 80-82.5 mm fraction is less mesh-stable because it is a narrow annulus and the radial flux changes steeply near the edge.

### 6. Experimental agreement made more cautious

The manuscript now says the experiment-model agreement is qualitative until run counts, characterization method, edge-area fraction, and profile-by-profile outcome data are added.

## Still Needed Before External Submission

1. Replace digitized temperature profiles with original CFD/exported temperature tables.
2. Add CFD local partial pressures or enough boundary-layer data to estimate `S_eff(r)`.
3. Add AFM-measured terrace width and macrostep distributions across radius.
4. Add experimental details:
   - number of runs;
   - wafer/run identifiers corresponding to B+29, M+29, F+29, P+29, Q+29;
   - method used to identify polytypes;
   - radial/azimuthal extent of edge polytype regions;
   - whether edge defects are continuous rings or localized sectors.
5. Decide whether to keep the reduced BCF-screening manuscript framing or convert the main hazard map to a calibrated CNT map once `S_eff(r)` and `beta_alpha` are available.

