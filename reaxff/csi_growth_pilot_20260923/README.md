# C/Si AMS ReaxFF Growth Pilot

This campaign contains only the two requested periodic substrates:

- `terrace_cface_clean`
- `step1bl_cface_C_edge`

Each minimization uses an explicit orthogonal cell of `36.90833 x 31.96355 x 69.58133 A` in the AMS `System` block and is capped at 1000 FIRE iterations.

Run `bash run_min_all.sh` before launching any molecule-gun calculation. The six gun inputs in `06_molecule_gun` use a global 2500 K Berendsen thermostat, explicit periodic cells, and the documented projectile speeds and energies in `06_molecule_gun/gun_manifest.csv`.
