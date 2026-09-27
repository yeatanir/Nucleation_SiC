# AMS BAND CeO2/N Static Screen Analysis

Completed jobs: 0 / 12

Primary first-pass metric:

`step_preference_eV = (E_step+frag - E_step_clean) - (E_terrace+frag - E_terrace_clean)`

Negative values mean the fragment is more stable at the step than on the terrace. The fragment reservoir cancels in this comparison.

No complete preference table yet. Run the jobs first:

```bash
cd dft/ams_band_ceo2_n2_static
bash run_serial_local.sh
python ../../scripts/analyze_ams_band_ceo2_n2_static.py --campaign .
```

Caveats:

- These are rough PBE/DZP/ZORA/BAND screening jobs.
- The `N` fragment is activated nitrogen near the surface, not molecular N2 dissociation.
- Absolute step formation energies require a SiC chemical-potential correction for the removed bilayers and a converged step geometry.
- Use this table to choose the few motifs worth higher-level relaxation and NEB.