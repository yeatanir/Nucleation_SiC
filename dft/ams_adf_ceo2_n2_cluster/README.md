# AMS/ADF CeO2/N Cluster Static Screen

This replaces the periodic BAND campaign for local rough data.

Structure source:

- `../SiC.cif`, supplied from Materials Project/exported CIF.
- Orthogonal bulk transform used before cutting clusters: `A=a1`, `B=a1+2*a2`, `C=c`.
- The generated clusters expose C-face local motifs and are H-passivated at cut bonds.

Model:

- finite, non-periodic ADF clusters;
- frozen outer/bottom embedding shell plus H caps;
- PBE/DZP/ZORA scalar;
- constrained geometry optimization;
- intended for motif ranking only.

Recommended first local batch:

```bash
cd dft/ams_adf_ceo2_n2_cluster
bash run_priority_local.sh
python ../../scripts/analyze_ams_band_ceo2_n2_static.py --campaign .
```

Primary metric:

```text
step_preference_eV =
(E_step+frag - E_step_clean) - (E_terrace+frag - E_terrace_clean)
```

Negative means the fragment is more stable on the step cluster than on the terrace cluster.

Caveats:

- This is not a converged step free energy.
- The `N` fragment is an activated-N proxy, not N2 dissociation.
- Use these jobs only to decide whether CeO2-related species prefer steps strongly enough to justify better calculations.
