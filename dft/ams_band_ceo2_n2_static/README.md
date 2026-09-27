# DEPRECATED: Periodic AMS BAND CeO2/N Static Adsorption Screen

Do not use this campaign for local rough data. Even after rebuilding from `dft/SiC.cif`, the periodic slabs are too large for the intended laptop screening tier.

Use instead:

```bash
cd ../ams_adf_ceo2_n2_cluster
bash run_priority_local.sh
```

The periodic files are kept only as an audit trail.

# Original Notes

Purpose: rough local screening for 4H-SiC C-face CeO2/N surface activity.

Structure source:

- `../SiC.cif`, supplied from Materials Project/exported CIF.
- Orthogonalization transform: `A=a1`, `B=a1+2*a2`, `C=c`.
- The supplied CIF has the +c side Si-terminated; generated slabs invert z so the exposed top surface is C-face.

Generated surfaces:

- `terrace_*`: approximate flat C-face reference slab.
- `step_*`: approximate stepped C-face slab made by removing the two top bilayers from half of the orthogonal CIF-derived slab.

Generated fragments:

- `clean`: slab reference.
- `O`: oxygen activity proxy from CeO2.
- `N`: activated nitrogen proxy. This is not molecular N2.
- `CeO`: reduced ceria / oxygen-scavenging proxy.
- `CeO2`: CeO2-like surface fragment.
- `CeO2_N`: CeO2-like surface fragment with nearby activated N.

Run locally, one job at a time:

```bash
cd dft/ams_band_ceo2_n2_static
bash run_serial_local.sh
```

Recommended first local batch:

```bash
cd dft/ams_band_ceo2_n2_static
bash run_priority_local.sh
```

This runs only `clean`, `O`, and `CeO2` for terrace and step. That is the minimum useful readout for whether CeO2-related chemistry prefers steps.

After jobs finish, analyze the first-pass step preference:

```bash
python ../../scripts/analyze_ams_band_ceo2_n2_static.py --campaign .
```

The run scripts default to AMS 2026.105:

```bash
AMSHOME=/Applications/AMS2026.105.app/Contents/Resources/amshome
```

Interpretation:

- Step preference is the main first readout: compare each fragment on `step_*` versus `terrace_*`.
- Do not treat these geometries as final C-face step energies.
- Do not start NEB until these static screens identify the relevant Ce/O/N binding motif.
- PBE/DZP/ZORA/BAND is a rough screening level chosen for local feasibility on the M5 Max.
