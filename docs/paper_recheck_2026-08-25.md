# Paper Recheck Notes

## Kakimoto et al. 2011

File: `Papers/kakimoto-2011-pvt-polytype-growth-thermodynamic-analysis.pdf`

Full title: `Thermodynamic analysis of SiC polytype growth by physical vapor transport method`, Journal of Crystal Growth 324 (2011) 78-81.

Usable immediately:

- PVT 2D-nucleation framework for 3C, 4H, 15R, and 6H.
- Their global model includes heat/species transfer, argon/species flow coupling, convection, buoyancy, compressibility, and Stefan effect.
- Example global condition: 50 mm seed, source center about 2329 K, seed center about 2270 K, and 1 Torr furnace pressure in the shown transport field.
- Supersaturation is carbon-carrier based: `(p_Si2C + 2 p_SiC2)/(p0_Si2C + 2 p0_SiC2)`.
- Under their modeled conditions, 4H is more stable than 15R, 6H, and 3C.
- The free-energy difference between 4H and 6H decreases as total pressure decreases, so low pressure increases the chance of 4H/6H mixing.

Implication for this repo:

- Recipe metrics must not treat longer low-pressure exposure as automatically good.
- Comparisons need both hazard and useful-growth exposure / time-to-low-pressure columns.
- The 165-mm model should eventually compute 4H/6H gap maps, not only total island hazard.

## Shiramomo et al. 2012

File: `Papers/shiramomo-2012-pvt-polytype-stability-2d-nucleation.pdf`

Full title: `Thermodynamical analysis of polytype stability during PVT growth of SiC using 2D nucleation theory`, Journal of Crystal Growth 352 (2012) 177-180.

Usable immediately:

- C-face 4H/6H PVT 2D nucleation theory for 2250-2370 K and 1-10 Torr.
- `Delta mu = kT ln(S_eff)`.
- `S_eff = (p_Si2C + 2 p_SiC2) / (p0_Si2C + 2 p0_SiC2)`.
- C-face: 4H lower nucleation energy than 6H at their calculated conditions.
- C-face high supersaturation / higher seed temperature / lower pressure: 4H/6H gap shrinks and the preferred polytype can change from 4H to 6H, enabling mixing.
- Si-face: 6H is favored.
- Reported surface-energy contribution: C-face `4H - 6H = -0.0092 J/m2`, Si-face `4H - 6H = +0.061 J/m2`.

Limitations:

- Their furnace is 2 inch, not 165 mm.
- Their equilibrium partial pressures use older vapor-pressure data; this repo should port the theory onto the Vallejos-Burgos 2026 graphite-buffered thermodynamic backbone.

## Shiramomo et al. 2014

File: `Papers/shiramomo-kakimoto-2014-doped-impurities-polytype-2d-nucleation.pdf`

This is `Study of the effect of doped impurities on polytype stability during PVT growth of SiC using 2D nucleation theory`, Journal of Crystal Growth 385 (2014) 95-99.

Usable immediately:

- Markov-Kaischew 2D nucleation free-energy form, Eq. 1.
- Fissel chemical-potential definition, `Delta mu = kT ln(S_eff)`, Eq. 2.
- Carbon-carrier effective supersaturation, `S_eff = (p_Si2C + 2 p_SiC2) / (p0_Si2C + 2 p0_SiC2)`, Eq. 3.
- Growth conditions in their global model: 2250-2370 K and 1-10 Torr.
- C-face 4H seed, non-doped case: 4H is favored in their 1-10 Torr range.
- Nitrogen on C-face stabilizes 4H relative to 6H; Si-face favors 6H in their nitrogen cases.

Limitations:

- This is a dopant-focused paper, not the 2012 no-dopant thermodynamic calibration paper.
- The relative dopant surface-energy table should not be used as a complete production table for undoped C-face PVT.
- Use Shiramomo 2012 and Kakimoto 2011 for the no-dopant PVT baseline; keep this 2014 paper for dopant effects.

## Guo et al. 2015

File: `Papers/1-s2.0-S0927025614008362-main.pdf`

Confirmed corrections:

- The model uses Si-C dimers as elementary particles. It cannot represent arriving gas Si/C or separate Si/C adatom populations.
- A/B/C stacking is directly useful: 4H = ABAC, 6H = ABCACB.
- Their step/no-step result is a good qualitative benchmark: at fixed diffusion/deposition ratio 10, 6H fraction is 17.2% with steps and 29.7% without steps.
- Their conclusion supports our wafer model: retaining step-flow is essential for preserving 4H.
- Their local KMC scale is tiny relative to a wafer: 20,000 surface lattice sites, not a wafer calculation.

Implication for this repo:

- Use Guo for stacking registry, step-flow qualitative validation, and KMC local-patch design.
- Do not use Guo as the final surface chemistry model because it collapses Si and C into one dimer.

## Ai et al. 2025

File: `Papers/1-s2.0-S0022024825000235-main.pdf`

Confirmed corrections:

- Ai treats Si and C as separate deposited species, which matches the direction of this repo better than Guo's dimer KMC.
- Deposition rate is `R_dep = F * N_vacancies`.
- Diffusion uses `R_d = nu0 exp[-(DeltaE_x + E_d)/(kB T)]` with `nu0 = 1e13 Hz`.
- Their local update optimization tracks a finite neighborhood; the described free-diffusion check includes 73 lattice sites.
- Their model is sub-monolayer epitaxial SiC(0001), not C-face PVT startup.
- C/Si strongly affects island morphology: examples at 0.8, 0.9, 1.1, 1.2 show triangular orientation/morphology changes.

Implication for this repo:

- Use Ai for the separate-Si/C KMC event architecture and update-locality strategy.
- Do not transplant their C/Si optimum or temperature window directly to the PVT C-face seed.

## Kakimoto & Nakano 2025

File: `Papers/kakimoto-nakano-2025-tssg-polytype-stability-2d-nucleation.pdf`

This is `Thermodynamical analysis of polytype stability during top-seeded solution growth of SiC using 2D nucleation theory`, Journal of Crystal Growth 670 (2025) 128332.

It is a TSSG paper, not the Kakimoto 2011 PVT paper. It is useful as a related 2D-nucleation framework for 3C/4H and nitrogen effects, but it should not be used as PVT C-face reactor calibration.
