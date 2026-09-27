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
| large_thin_cface_clean | cface | terrace | none | 21504 |
| large_thin_cface_Si_adatom | cface | terrace | Si | 21505 |
| large_thin_cface_C_adatom | cface | terrace | C | 21505 |
| large_thin_cface_SiC_dimer | cface | terrace | SiC | 21506 |

Important caveat: these geometries do not encode a fully relaxed high-temperature reconstruction.
Their value is controlled comparison: the same slab construction is used across terrace, step, cluster, and defect motifs.
