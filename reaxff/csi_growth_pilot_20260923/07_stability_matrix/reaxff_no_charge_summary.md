# ReaxFF No-Charge Campaign Summary

Completed cases: 18

## step1bl_cface_C_edge
- Cases: 9
- Projectile bonded in at least one frame: 0/9
- Closest projectile-surface distance: 1.080 A
- Maximum observed system temperature: 4530.4 K
- Mean final molecule count: 8.89

## terrace_cface_clean
- Cases: 9
- Projectile bonded in at least one frame: 0/9
- Closest projectile-surface distance: 1.871 A
- Maximum observed system temperature: 4587.9 K
- Mean final molecule count: 10.22

## Case-level diagnostics

| Surface | Speed (A/fs) | Height (A) | Closest distance (A) | Peak T (K) | Final molecules | Projectile bonded |
|---|---:|---:|---:|---:|---:|---|
| step1bl_cface_C_edge | 0.004 | 4.0 | 3.046 | 4495.9 | 12 | no |
| step1bl_cface_C_edge | 0.004 | 5.0 | 2.338 | 4519.3 | 9 | no |
| step1bl_cface_C_edge | 0.004 | 6.0 | 4.383 | 4454.2 | 14 | no |
| step1bl_cface_C_edge | 0.006 | 4.0 | 2.471 | 4530.4 | 7 | no |
| step1bl_cface_C_edge | 0.006 | 5.0 | 2.430 | 4482.1 | 7 | no |
| step1bl_cface_C_edge | 0.006 | 6.0 | 3.577 | 4517.4 | 9 | no |
| step1bl_cface_C_edge | 0.012 | 4.0 | 1.080 | 4470.9 | 7 | no |
| step1bl_cface_C_edge | 0.012 | 5.0 | 2.515 | 4512.0 | 10 | no |
| step1bl_cface_C_edge | 0.012 | 6.0 | 3.532 | 4479.6 | 5 | no |
| terrace_cface_clean | 0.004 | 4.0 | 2.757 | 4517.0 | 7 | no |
| terrace_cface_clean | 0.004 | 5.0 | 4.290 | 4558.8 | 10 | no |
| terrace_cface_clean | 0.004 | 6.0 | 5.243 | 4531.2 | 13 | no |
| terrace_cface_clean | 0.006 | 4.0 | 2.026 | 4494.0 | 5 | no |
| terrace_cface_clean | 0.006 | 5.0 | 3.032 | 4548.8 | 16 | no |
| terrace_cface_clean | 0.006 | 6.0 | 2.877 | 4570.9 | 6 | no |
| terrace_cface_clean | 0.012 | 4.0 | 1.871 | 4554.6 | 13 | no |
| terrace_cface_clean | 0.012 | 5.0 | 2.669 | 4513.4 | 9 | no |
| terrace_cface_clean | 0.012 | 6.0 | 3.287 | 4587.9 | 13 | no |
## Interpretation guardrails

- A no-charge ReaxFF run can provide dynamics, energies, bond orders, and sticking diagnostics, but not charge transfer.
- Projectile bonding is counted using a final/trajectory bond-order threshold of 0.30.
- The 500 fs window and the global thermostat should be treated as a deposition-impact diagnostic, not as a direct growth-rate measurement.
