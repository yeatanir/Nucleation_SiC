# CeO2, N2, and Initial 2D Nucleation in 4H-SiC PVT

Date: 2026-08-27

## Executive Summary

The proposed experiment should not be framed as a simple test of whether cerium can grow 4H-SiC. That point is already supported by the PVT literature. The stronger and more scientifically useful question is:

```text
Does CeO2 alter the initial step-flow / 2D-nucleation boundary during 4H-SiC PVT startup?
```

The central hypothesis is that Ce-containing species act during the first growth stage as surface-active or vapor-active modifiers. They may alter step-edge energetics, step attachment kinetics, nitrogen incorporation, effective C/Si delivery, or source sublimation. Any of those can change whether a 4 degree offcut C-face seed grows by polytype-preserving step-flow or by new 2D islands that can introduce 6H, 3C, 15R, or mixed regions.

This is not already settled by existing Ce literature. The literature shows that Ce can stabilize 4H under some PVT conditions, and that high Ce with nitrogen can alter morphology/macrosteps. It does not isolate the first-layer mechanism.

## Scientific Motivation

For a 165-mm 4H-SiC seed, the initial nucleation stage is a wafer-scale hazard problem. A local nucleation rate that appears negligible in a microscopic field of view can still matter over 213.8 cm2.

The 4 degree offcut is supposed to protect the seed by supplying a high density of pre-existing steps. For 4H-SiC, with bilayer height approximately 0.2513 nm:

```text
L = m_BL h_BL / tan(4 deg)
```

giving:

```text
1BL terrace: 3.595 nm
2BL terrace: 7.19 nm
4BL terrace: 14.38 nm
```

In the perfect-sink BCF limit:

```text
n_center - n_step = F L^2 / (8 D_s)
```

So bunching from 1BL to 4BL gives 16 times larger adatom buildup at fixed flux and surface diffusivity. If the nucleation law depends nonlinearly on adatom buildup, the hazard increase can be much larger.

The experiment should therefore measure not only final polytype, but the early evolution of:

- terrace width;
- step height;
- macrostep formation;
- 2D island density;
- polytype of early islands;
- Ce, O, and N location near the surface/interface.

## Literature Basis

### Tairov/Tsvetkov

Tairov's useful point is kinetic: an abrupt increase in supersaturation can make adsorbed concentration exceed the secondary 2D-nucleation threshold before the step system reorganizes. A gradual/exponential transition from low to high growth rate can preserve step-flow. This supports interrupted startup experiments rather than only final boule inspection.

### Vallejos-Burgos, Yost & Abrahamson 2026

The source vapor should be treated as graphite-buffered SiC(s)+C(graphite), not forced 1:1 Si/C sublimation. At 2473 K, their source vapor contains approximately:

```text
p_Si   = 96.24 Pa
p_SiC2 = 23.08 Pa
p_Si2C = 14.25 Pa
P_vap  = 136.2 Pa
Si/C   = 2.42
```

The model therefore tracks Si, SiC2, and Si2C separately:

```text
J_Si,atom = J_Si + J_SiC2 + 2 J_Si2C
J_C,atom  = 2 J_SiC2 + J_Si2C
```

Argon pressure affects delivery and transport regime, not equilibrium source Si/C at fixed source temperature. Below roughly 20 Torr, inverse-pressure diffusive scaling is a reasonable reduced approximation; above that, continuum/convection plus diffusion is unresolved in the reduced model.

### Shiramomo/Kakimoto 2D Nucleation Theory

For 2D nucleation:

```text
DeltaG_alpha(r) = 2 pi r beta_alpha - pi r^2 Delta_mu_alpha / Omega_2D
DeltaG*_alpha   = pi beta_alpha^2 Omega_2D / Delta_mu_alpha
I_alpha         = I0_alpha exp[-DeltaG*_alpha / kBT]
```

The key implication is that small changes in step/edge free energy or surface supersaturation can cause large changes in island density. Ce does not need to be a high-concentration bulk dopant to matter if it modifies beta, attachment, or local surface stoichiometry.

### Racka-Szmidt et al. 2022, CeO2 in PVT

Paper: `Effect of cerium impurity on the stable growth of the 4H-SiC polytype by the physical vapour transport method`, Journal of Crystal Growth 586 (2022) 126616.

Useful facts extracted from the paper:

- CeO2 powder was placed in a graphite container within the SiC source. A vent controlled slow vaporization into the growth atmosphere.
- Growth was performed for 50 h with crystal backside temperature around 2150 C, source temperature around 2200 C, and pressure around 40 mbar.
- Representative CeO2 source loadings were 0.5 wt% and 1 wt% relative to the SiC source.
- 0.5 wt% CeO2 gave high, near-100% 4H uniformity and good crystalline quality.
- SIMS did not detect Ce in the bulk for the 0.5 wt% and 1 wt% CeO2 crystals, but earlier XPS showed Ce2O3/CeO2-like species on post-growth surfaces, supporting Ce-containing vapor/surface species.
- 1 wt% CeO2 with nitrogen around 10^18 cm-3 was associated with high crystallization steps/macrosteps and overgrown crystallites with mixed 4H/6H Raman signatures.
- The authors explicitly conclude that high CeO2 together with high nitrogen influenced step structure, while Ce in the growth atmosphere stabilized 4H and reduced 6H/15R inclusions.
- The authors suggest Ce may alter equilibrium C/Si ratio, but state that further investigation is needed.

This paper strongly motivates testing Ce as a process-window modifier, but it does not isolate initial nucleation.

### Avdonin et al. 2013, Ce Vapor in PVT

Paper: `Structural and Electrical Properties of SiC Grown by PVT Method in the Presence of the Cerium Vapor`, Acta Physica Polonica A 124 (2013) 761-764.

Useful facts:

- CeSi2 was used as Ce source, with 0.1, 1.0, and 5.0 wt% Ce added to the source material.
- Crystals grown with 1 wt% or 5 wt% Ce on C-face seeds were 4H-SiC, while the undoped C-face reference was 6H.
- CeO2 and unidentified Ce species were found by XPS only on crystallization fronts.
- The paper states that Ce does not appear to incorporate like an ordinary impurity.
- The authors conclude that Ce in the growth atmosphere stabilizes 4H on C-face seeds and changes defect composition; shallow nitrogen-related donor defects may form in the presence of Ce.

This supports the idea that Ce may be more surface/vapor active than a conventional bulk dopant.

### Racka et al. 2015, Sc-Doped PVT

Paper: `Magnetic, optical and electrical characterization of SiC doped with scandium during the PVT growth`, Journal of Crystal Growth 413 (2015) 86-93.

This is not a CeO2 paper, but it is relevant because Tairov and related literature treat Sc/rare-earth-like impurities as polytype-affecting additives. The paper shows that:

- Sc can be introduced during PVT from the gas phase.
- XPS detects Sc-containing species in near-surface regions.
- Residual N, O, and Al must be considered in interpreting the impurity effect.
- The authors hypothesize N-Sc donor-acceptor complex formation.

This strengthens the need to measure N and O together with Ce, instead of attributing everything to elemental Ce alone.

### General Surface-Active / Surfactant Growth Literature

Surface-active species in epitaxial growth can change:

- 2D nucleation rate;
- step roughness;
- kink attachment;
- transition from island growth to step-flow;
- defect formation.

The analogy is not proof that CeO2 behaves as a surfactant in PVT SiC. It provides a legitimate mechanistic framework: a low-concentration surface species can strongly modify nucleation kinetics without needing high bulk incorporation.

### CeO2 / SiC High-Temperature Surface Chemistry

Racka-Szmidt et al. 2022 cite Quah et al. on metal-organic-decomposed CeO2 deposited on 4H-SiC and annealed at high temperatures. That work reported CeO2, Ce2O3, and Ce-silicate-related phases after annealing. The temperature is much lower than PVT growth, so it is not a direct furnace analogue, but it supports an important chemical caution:

```text
CeO2 near SiC should not be assumed to remain inert CeO2.
```

For the PVT experiment, this means the active process variable may be Ce-O-Si-C surface chemistry rather than elemental Ce alone. Therefore O should be measured with Ce and N.

## What We Want To Learn That Is Not Already Known

### Question 1: Does CeO2 act during the initial nucleation layer?

Known: Ce in PVT can stabilize 4H under some conditions.

Unknown: whether Ce changes the first 15-60 min of step-flow/2D nucleation or only changes later competitive growth.

Test:

- interrupted runs;
- compare no-Ce vs CeO2 source vs CeO2 near/at seed;
- measure early island density and step morphology.

### Question 2: Does CeO2 reduce 2D island nucleation or just change island polytype?

Two different outcomes can both give better final 4H:

```text
Ce reduces total 2D nucleation
```

or

```text
Ce leaves island density similar but makes islands more likely to be 4H-compatible
```

These are different mechanisms and require different model parameters.

Test:

- AFM island counts for total 2D nuclei;
- Raman/micro-XRD for polytype of islands/regions.

### Question 3: Is the Ce effect vapor-mediated or surface-preload-mediated?

Compare:

```text
CeO2 in source
```

against:

```text
CeO2 near/on seed as a controlled microdose
```

If wafer/near-seed CeO2 changes the early surface while source CeO2 does not, the first-layer surface coverage mechanism is likely. If source CeO2 changes growth rate/sublimation strongly, vapor/source chemistry is likely.

### Question 4: Does CeO2 increase SiC sublimation / carbon-carrier delivery?

The user's observation of higher SiC sublimation in the presence of CeO2 is important. It suggests CeO2 may change the source side, not only the seed side.

Possible mechanisms:

- Ce-O-Si-C chemistry changes effective sublimation pathways.
- Oxygen-containing species remove or redistribute carbon/Si near source particles.
- Ce-containing species modify graphite/SiC surfaces.
- Changed source morphology changes the available sublimation area.

Test:

- source mass loss;
- grown thickness / growth rate;
- source surface morphology and graphite shell/carbon residue;
- carbonization of seed backside;
- compare CeO2 source vs wafer/near-seed CeO2.

### Question 5: Does Ce interact with nitrogen to create macrosteps?

Known: Racka-Szmidt 2022 observed macrosteps at high CeO2 and N around 10^18 cm-3, and connected high Ce/N conditions with altered step structure.

Unknown: whether N2 timing can avoid this during the initial nucleation stage.

Test:

- N2 from start vs delayed N2;
- same total pressure by replacing removed N2 with Ar;
- AFM/confocal macrostep density and height.

## Proposed Experimental Design

### Principle

Hold the pressure and temperature recipe fixed while changing only CeO2 and N2 variables. Otherwise transport/supersaturation is confounded with chemistry.

When N2 is reduced or delayed, replace it with Ar to maintain total pressure.

### Initial Interrupted-Growth Timepoints

Use interrupted runs before full-length 4-5 h growths.

Recommended stops:

```text
T0: after high-pressure conditioning / before resolved growth window
T1: after reaching 35 Torr
T2: after reaching 8 Torr
T3: 15-30 min after reaching 2 Torr
T4: final 4-5 h confirmation
```

The most important early surfaces are T2 and T3, because 2D islands may still be visible before coalescence/overgrowth.

### Core Matrix

| Run | CeO2 condition | N2 condition | Purpose |
|---|---|---|---|
| A | none | minimal N2 | baseline step-flow/2D nucleation |
| B | CeO2 in source, low dose | minimal N2 | vapor-mediated Ce effect without intentional N complication |
| C | CeO2 near/on seed, microdose | minimal N2 | initial surface-coverage effect |
| D | none | N2 from start | N-only morphology/polytype baseline |
| E | CeO2 in source, low dose | N2 from start | Ce x N interaction |
| F | CeO2 in source, low dose | delayed N2 | whether nucleation-first/N-later reduces macrosteps |
| G | high CeO2 + N2 | N2 from start | deliberately marginal stress case, only after safe baseline |

For the CeO2 source condition, 0.5 wt% is the literature-supported starting point from Racka-Szmidt 2022. Higher CeO2, around 1 wt%, should be treated as a stress condition because of macrostep risk with N.

### CeO2 on the Wafer / Near the Seed

Direct CeO2 on the active growth face is scientifically interesting but risky. Large particles or nonuniform oxide residues could create artificial defects. A safer staged approach:

1. Start with a witness coupon or annular/edge-limited microdose.
2. Use the run only as an interrupted-growth experiment first.
3. Avoid central full-wafer contamination until the morphology risk is known.
4. Compare it with a nearby CeO2 dispenser/source condition.

Possible implementations:

- CeO2-coated graphite insert near the seed but not touching the growth face;
- CeO2 microdose on seed backside/open-backside side if the geometry allows vapor communication;
- shadow-masked small-region CeO2 exposure on a witness wafer/coupon;
- annular edge dose on the seed where post-run sacrifice is acceptable.

Interpretation:

```text
strong early effect from wafer/near-seed CeO2 + weak bulk Ce
=> surface-active first-layer mechanism
```

```text
strong effect only from source CeO2 + changed growth rate/source mass loss
=> vapor/source chemistry or sublimation mechanism
```

## Measurements

### Spatial Sampling

Use fixed wafer coordinates:

```text
r/R = 0, 0.4, 0.7, 0.9, 0.98
```

and include the seed edge/corner region separately.

Because the user reports hotter edges and cooler center, the experiment should not assume center-edge symmetry in supersaturation. The model should use the measured thermal field when available.

### Surface Morphology

Use AFM, confocal, DIC, and optical/SEM as available.

Primary observables:

```text
terrace width L(r)
step height h(r)
2D island density N_2D(r)
2D island area fraction theta_2D(r)
macrostep density
macrostep height distribution
step meandering / bunching index
```

### Polytype

Use Raman mapping and XRD/micro-XRD.

Primary observables:

```text
theta_4H(r)
theta_6H(r)
theta_3C(r)
theta_15R(r)
theta_foreign = theta_6H + theta_3C + theta_15R
```

### Chemistry

Use SIMS/ToF-SIMS depth profiles, XPS, and possibly surface-sensitive methods before cleaning.

Primary observables:

```text
Ce(r,z)
N(r,z)
O(r,z)
B(r,z)
surface Ce oxidation state
Ce at seed/new-growth interface
Ce at final surface
```

Important: XPS should be done on as-grown/unpolished surfaces before aggressive cleaning. Otherwise surface Ce/O species may be removed.

### Source and Backside

Because CeO2 may affect sublimation:

```text
source mass loss
grown thickness / growth rate
source morphology after run
graphitized source shell / carbon residue
seed backside carbonization thickness
Ce/O residue on graphite/source/seed holder
```

## How the Model Supports the Experiment

The model should be used as an experiment-design and inference tool, not as a pre-calibrated oracle.

### Before the Run

It can calculate:

- pressure history and time spent in the resolved low-pressure growth window;
- relative growth-exposure proxy;
- terrace-width sensitivity;
- expected spatial hazard concentration under assumed thermal/flux fields;
- which run pairs best isolate Ce, N, and Ce x N.

### During Interpretation

Fit only observable parameters:

```text
Delta beta_4H^Ce
Delta beta_6H^Ce
Delta beta_3C^Ce
Delta beta_15R^Ce
Delta E_attach^Ce
Delta E_diff^Ce
g_flux^CeO2
g_macrostep^(Ce x N)
tau_Ce_surface
theta_Ce_surface
```

### After First Data

The model should report:

- which mechanism is consistent with the data;
- which mechanism is ruled out;
- what next run maximizes information gain;
- whether Ce improved step-flow, polytype selection, or only changed growth rate.

## Decision Table

| Experimental outcome | Interpretation |
|---|---|
| Ce reduces total AFM island density with little bulk Ce | surface-active suppression of 2D nucleation |
| Ce does not reduce island density but reduces 6H/15R/3C Raman area | polytype-selective nucleation or overgrowth mechanism |
| Ce increases growth rate/source mass loss but also increases islands | sublimation/transport enhancement may push supersaturation too high |
| Ce helps at low N but macrosteps appear at high N | Ce x N step-pinning or kinetic roughening |
| delayed N2 suppresses macrosteps vs N2 from start | N is dangerous mainly during initial step organization |
| no difference under nominal recipe | baseline recipe may already be too safe; test a deliberately marginal condition |
| Ce detected only at final surface, not interface | cooldown condensation or late-stage surface residue, not necessarily active nucleation mechanism |
| Ce/O detected at seed/new-growth interface | strong evidence for initial-stage chemical participation |

## Proposed First Furnace Sprint

If furnace time is limited, run this minimum set:

1. no CeO2, minimal N2, interrupted at early 2 Torr;
2. 0.5 wt% CeO2 in source, minimal N2, interrupted at early 2 Torr;
3. no CeO2, normal N2 from start, interrupted at early 2 Torr;
4. 0.5 wt% CeO2 in source, normal N2 from start, interrupted at early 2 Torr;
5. 0.5 wt% CeO2 in source, delayed N2, interrupted at early 2 Torr;
6. optional CeO2 near/on-seed microdose, minimal N2, interrupted only.

Then choose the best two conditions for 4-5 h confirmation runs.

## Why This Is Scientifically Strong

The project connects:

```text
Tairov startup kinetics
-> Vallejos source-vapor thermodynamics
-> 4 degree vicinal step-flow geometry
-> Shiramomo/Kakimoto 2D nucleation
-> CeO2/N2 impurity chemistry
-> interrupted 165-mm furnace experiments
```

The novel claim to test is:

```text
CeO2 shifts the initial step-flow / 2D-nucleation boundary in 4H-SiC PVT,
and this shift depends on N2 timing, local terrace structure, and Ce delivery route.
```

That is stronger than saying CeO2 stabilizes 4H, because it explains when, where, and why it stabilizes the starting layer.

## References

1. Racka-Szmidt, Tymicki, Raczkiewicz, Sar, Wejrzanowski, Grasza, `Effect of cerium impurity on the stable growth of the 4H-SiC polytype by the physical vapour transport method`, Journal of Crystal Growth 586 (2022) 126616. DOI: 10.1016/j.jcrysgro.2022.126616.
2. Avdonin, Racka, Tymicki, Grasza, Jakiela, Pisarek, Dobrowolski, `Structural and Electrical Properties of SiC Grown by PVT Method in the Presence of the Cerium Vapor`, Acta Physica Polonica A 124 (2013) 761-764. DOI: 10.12693/APhysPolA.124.761.
3. Racka et al., `Magnetic, optical and electrical characterization of SiC doped with scandium during the PVT growth`, Journal of Crystal Growth 413 (2015) 86-93. DOI: 10.1016/j.jcrysgro.2014.11.035.
4. Racka et al., `Growth of SiC by PVT method with different sources for doping by a cerium impurity, CeO2 or CeSi2`, Journal of Crystal Growth 401 (2014) 677-680. DOI: 10.1016/j.jcrysgro.2014.02.041.
5. Vallejos-Burgos, Yost, Abrahamson, `Thermodynamics of SiC sublimation in PVT crystal growth`, Journal of Crystal Growth 694 (2026) 128763. DOI: 10.1016/j.jcrysgro.2026.128763.
6. Shiramomo et al., `Thermodynamical analysis of polytype stability during PVT growth of SiC using 2D nucleation theory`, Journal of Crystal Growth 352 (2012) 177-180.
7. Markov and related surfactant-mediated epitaxial nucleation/growth literature on surface-active species and step-flow transitions.
8. Quah, Lim, Cheong, Hassan, Lockman, `Comparison of metal-organic decomposed (MOD) cerium oxide (CeO2) gate deposited on GaN and SiC substrates`, Journal of Crystal Growth 326 (2011) 2-8. DOI: 10.1016/j.jcrysgro.2011.01.040.
