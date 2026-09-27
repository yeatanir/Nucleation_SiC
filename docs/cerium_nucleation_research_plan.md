# Cerium, Nitrogen, and 2D Nucleation in 165-mm SiC PVT

## What We Learned Overall

The model is useful because it separates three things that are often mixed together:

1. source thermodynamics and gas delivery;
2. step-flow versus terrace/edge nucleation;
3. polytype selection once a new nucleus forms.

For the current 165-mm C-face 4H-SiC problem, that separation matters. Argon pressure controls delivery, not equilibrium source Si/C. The 4° offcut supplies a dense step train, but step bunching, hot-edge/cool-center gradients, local C-bearing flux, N, and Ce can all move parts of the wafer from step-flow into 2D or step-wall nucleation.

The current reduced model is not a calibrated Ce model yet. It is a framework for asking where and when nucleation risk concentrates, then comparing those predicted risk maps against interrupted-growth microscopy, Raman/XRD, SIMS, and XPS.

## Checked Literature Facts

### Tairov and Tsvetkov

Tairov's main claim is kinetic: polytype diversity is established during nucleation or early growth, and metastable nuclei/stacking faults can later transform or seed other polytypes. Impurities and vapor stoichiometry affect those early processes.

Tairov also explicitly argues that the transition from low to high supersaturation should be gradual enough for the growth-step system to rearrange. A sharp supersaturation increase can raise adsorbed atom concentration above the threshold for secondary 3C nucleation, leading to multiple polytypes.

Tairov mentions scandium, aluminum, and nitrogen as examples of impurities that increase the fraction of specific polytypes, but warns that impurity-based control had poor reproducibility and contaminates the crystal. That is why their preferred strategy was control of initial vapor-flow intensity via Ar pressure.

### Shiramomo/Kakimoto 2D Nucleation Papers

Shiramomo 2012 and Kakimoto 2011 are the right bridge from Tairov to a modern wafer model. They make polytype selection depend on supersaturation, formation energy, surface/interface energy, pressure, temperature, and face polarity.

Shiramomo 2014 shows that dopants can shift the 4H/6H nucleation balance through surface-energy terms. For C-face 4H/6H, nitrogen is calculated to favor 4H over 6H in their PVT 2D-nucleation setup, while aluminum can favor 6H on C-face 4H seeds. This means impurity effects cannot be reduced to a single rule like "N bad" or "metal good"; they are face-, polytype-, and chemistry-dependent.

### Ce-Specific PVT Literature

The Ce literature is not just speculative:

- Racka et al. 2013: CeO2 in the SiC source gives Ce-containing vapor/surface species; bulk Ce incorporation can be weak or delayed.
- Racka et al. 2014: CeO2 and CeSi2 both introduce Ce vapor, but they do not behave identically; Ce vapor is reported to stabilize 4H-SiC.
- A 2022 Journal of Crystal Growth paper explicitly treats Ce as an impurity promoting 4H-SiC nucleation and reports near-100% 4H uniformity under optimized CeO2 conditions. It also warns that high Ce together with high N can change step morphology and produce macrosteps.

## Working Hypothesis For Cerium

Treat Ce first as a surface-active polytype-selectivity agent, not primarily as a bulk dopant.

Most plausible mechanisms:

- Ce adsorbs at steps/terraces and changes polytype-specific surface or step-edge energies.
- Ce modifies step attachment, terrace diffusion, or step bunching.
- Ce interacts with N incorporation and N-modified step kinetics.
- Ce changes local effective C/Si chemical potential through Ce-O-Si-C source chemistry or surface chemistry.
- Bulk Ce incorporation may matter, but the literature suggests surface presence can be strong even when bulk incorporation is limited.

In model terms:

```text
Ce source loading + Ce source chemistry
  -> Ce vapor activity / surface coverage
  -> beta_4H, beta_6H, beta_3C, D_s, k_attach, ES barrier
  -> DeltaG*_2D and step-wall nucleation barrier
  -> 4H/6H/3C nucleation map
```

The industrially useful role of Ce may be not simply "make 4H nucleate", but "widen the safe 4H step-flow window" so that local excursions in flux, temperature, C/Si, N, or terrace width do not produce foreign polytypes.

## Main Experimental Strategy

Do not rely only on 4-5 h full-growth runs for nucleation physics. They are useful confirmation runs, but the original nucleation events can be buried or overgrown.

Run interrupted experiments where time zero is the onset of meaningful mass transfer into the seed:

1. no Ce, low/minimal N;
2. moderate CeO2, low/minimal N;
3. no Ce, normal N;
4. moderate CeO2, normal N;
5. moderate CeO2 with N delayed until after the initial step/nucleation window;
6. later, Ce dose sweep including an intentionally aggressive high-Ce/high-N condition.

Keep total pressure history fixed when changing N2 by replacing removed N2 with Ar. Otherwise N chemistry and transport/supersaturation change at the same time.

## Measurements Needed

Use radial positions such as `r/R = 0, 0.4, 0.7, 0.9, 0.98`, with extra attention to the seed edge.

For each condition and radius:

- AFM/confocal: terrace width, step height, macrostep density, 2D island density, island coverage.
- Optical/DIC/SEM: morphology and macroscopic domains.
- Raman mapping and XRD/micro-XRD: 4H/6H/3C/15R polytype content.
- SIMS/ToF-SIMS: Ce, N, B depth profiles, especially at the seed/new-growth interface.
- XPS on as-grown unpolished surfaces: Ce 3d and oxidation state; do this before cleaning away surface evidence.

## Model Additions Needed

- Add a Ce process variable: source type, source wt%, expected Ce activity proxy, and surface-coverage proxy.
- Add N2 as an active chemistry variable, not just a carrier-gas label.
- Replace scalar polytype weights with Shiramomo/Kakimoto `DeltaG*_alpha(T, S_eff, face, dopant)` maps.
- Add Ce sensitivity parameters:
  - `Delta beta_4H_Ce`
  - `Delta beta_6H_Ce`
  - `Delta beta_3C_Ce`
  - `Delta E_attach_Ce`
  - `Delta E_diff_Ce`
  - `step_bunching_factor_Ce`
  - `Ce_N_interaction_factor`
- Split hazards into terrace 2D nucleation and macrostep/seed-edge nucleation channels.

## Testable Predictions

Useful positive Ce result:

```text
Ce lowers N_2D, reduces 6H/15R/3C area, keeps step widths narrower,
and preserves 4H over a wider pressure/N/temperature window.
```

Bad high-Ce/high-N result:

```text
Ce + high N pins or roughens steps, increases macrostep density,
then macrostep walls become low-barrier nucleation sites.
```

The most publishable result would be showing that Ce shifts the step-flow to 2D-nucleation boundary on a 165-mm C-face seed, and that the shift depends on nitrogen and local C/Si chemical potential.
