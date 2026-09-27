# SiC ReaxFF Edge-Nucleation Starting Geometries

This folder contains unrelaxed BGF starting geometries for the atomistic part of the SiC PVT digital-twin workflow.
The cases are designed to provide ReaxFF estimates of terrace diffusion, step capture, cluster survival, and defect-assisted nucleation tendencies that are currently parameterized in the wafer-scale model.

Use these as starting points for minimization and thermal equilibration before extracting barriers or rates.

## Files

- `manifest.csv`: case table with face, morphology, adsorbate, atom counts, and intended use.
- `*/geo.bgf`: periodic BGF geometry for standalone ReaxFF-style workflows.
- `*/structure.xyz`: visualization copy.
- `*/metadata.yaml`: provenance and modeling notes.

## Initial campaign logic

The clean terrace cases isolate face-dependent surface stability.
The single-adatom cases target effective Si and C surface mobility.
The dimer and trimer cases probe whether small clusters survive or dissolve on terraces and steps.
The one- and two-bilayer step cases test whether bunched edge/step sites lower the nucleation threshold.
The C-vacancy cases represent damaged or chemically depleted edge-like heterogeneous sites.

## Current cases

| case | face | morphology | adsorbate | atoms |
|---|---|---|---:|---:|
| terrace_cface_clean | cface | terrace | none | 3456 |
| terrace_cface_Si_adatom | cface | terrace | Si | 3457 |
| terrace_cface_C_adatom | cface | terrace | C | 3457 |
| terrace_cface_SiC_dimer | cface | terrace | SiC | 3458 |
| terrace_cface_Si2C_cluster | cface | terrace | Si2C | 3459 |
| terrace_cface_SiC2_cluster | cface | terrace | SiC2 | 3459 |
| terrace_siface_clean | siface | terrace | none | 3456 |
| terrace_siface_Si_adatom | siface | terrace | Si | 3457 |
| terrace_siface_C_adatom | siface | terrace | C | 3457 |
| step1bl_cface_clean | cface | step_1bl | none | 3312 |
| step1bl_cface_Si_edge | cface | step_1bl | Si | 3313 |
| step1bl_cface_C_edge | cface | step_1bl | C | 3313 |
| step1bl_cface_SiC_edge_dimer | cface | step_1bl | SiC | 3314 |
| step2bl_cface_clean | cface | step_2bl | none | 3168 |
| step2bl_cface_SiC2_edge_cluster | cface | step_2bl | SiC2 | 3171 |
| vacancy_cface_C_vacancy | cface | surface_C_vacancy | none | 3455 |
| vacancy_cface_SiC_near_vacancy | cface | surface_C_vacancy | SiC | 3457 |

Important caveat: these geometries do not encode a fully relaxed high-temperature reconstruction.
Their value is controlled comparison: the same slab construction is used across terrace, step, cluster, and defect motifs.
