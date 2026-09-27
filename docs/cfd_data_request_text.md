# CFD Data Request For SiC PVT Nucleation Model

Date: 2026-09-03

## Short Request Text

We are building a wafer-scale 4H-SiC PVT startup/nucleation model that converts reactor transport fields into local step-flow and 2D-nucleation risk on a 165-mm, 4 degree offcut C-face seed. To couple the CFD model to the nucleation model, we need time-resolved seed-surface fields from the CFD simulation.

Please export a CSV table sampled on the seed surface, with one row per time/location cell. The minimum required fields are:

```text
time_s
r_m
phi_rad
T_seed_K
P_total_Pa
J_Si_mol_m2_s
J_SiC2_mol_m2_s
J_Si2C_mol_m2_s
```

The most useful optional fields are:

```text
p_Si_Pa
p_SiC2_Pa
p_Si2C_Pa
u_normal_m_s
u_tangential_m_s
boundary_layer_thickness_m
cell_area_m2
```

The species fluxes should be **normal fluxes arriving at the seed surface**, positive toward the seed/growth surface. If the CFD convention is opposite, please specify the sign convention clearly.

We are especially interested in the startup pressure schedule:

```text
600 -> 125 -> 35 -> 8 -> 2 Torr
```

with the same timing used in the furnace recipe. If possible, please output enough time resolution to resolve the pressure ramp and the transition below about 20 Torr. A spacing of 1-5 minutes is useful for the reduced model; finer output is welcome near 35 -> 8 -> 2 Torr.

The CFD does not need to compute nucleation. We will use the CFD output to compute:

```text
J_Si,atom = J_Si + J_SiC2 + 2 J_Si2C
J_C,atom  = 2 J_SiC2 + J_Si2C
Si/C_arriving = J_Si,atom / J_C,atom
```

Then we will combine those fields with AFM terrace widths and the BCF/2D-nucleation model to estimate where the wafer is likely to remain in step-flow versus where it may develop 2D nuclei, macrosteps, or foreign polytypes.

## Coordinate Convention

Use seed-centered cylindrical coordinates:

```text
r_m = 0 at seed center
r_m = 0.0825 m at the 165-mm seed edge
phi_rad = azimuth in radians
```

If the CFD mesh is not cylindrical, export each seed-surface face centroid with `x_m`, `y_m`, and optionally `r_m`, `phi_rad`. If only `x_m` and `y_m` are provided, we can compute:

```text
r_m = sqrt(x_m^2 + y_m^2)
phi_rad = atan2(y_m, x_m)
```

## Source Boundary Information Requested

Please also document the source boundary condition used in CFD:

- source temperature field or source-surface temperature;
- whether source vapor is imposed by equilibrium partial pressures or by a mass-flux law;
- source species included: Si, SiC2, Si2C, others if any;
- whether graphite-wall reactions are included;
- pressure-dependent transport model;
- source-seed gap and major furnace geometry assumptions.

For our current thermodynamic reference, we prefer graphite-buffered SiC source vapor:

```text
SiC(s) + C(graphite)
```

with source partial pressures:

```text
T_source -> p_Si, p_SiC2, p_Si2C
```

from Vallejos-Burgos, Yost & Abrahamson 2026.

## Output Frequency

Recommended output times:

- every 1-5 min during the ramp;
- denser output near the low-pressure transition, especially from 35 Torr to 8 Torr to 2 Torr;
- include the 2 Torr hold if simulated;
- include any pre-growth high-pressure conditioning segment if available.

## Important Notes

- Do not collapse Si, SiC2, and Si2C into one generic SiC vapor field if species-resolved data are available.
- Do not report only total mass flux; the carbon-bearing species split is important.
- Please include units in the column names exactly as listed in the template.
- Please state whether fluxes are molar fluxes, molecular number fluxes, or mass fluxes. The preferred unit is `mol/m2/s`.
- If output is axisymmetric, use `phi_rad = 0` and provide annular `cell_area_m2` if available.
- If output is full 3D, include multiple `phi_rad` values.

## File Template

Use:

```text
data/cfd_seed_surface_template.csv
```

Schema:

```text
data/cfd_seed_surface_schema.csv
```
