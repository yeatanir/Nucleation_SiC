# Edge-localized polytype formation during 165-mm 4H-SiC PVT startup: a coupled CFD, vicinal-step, and two-dimensional nucleation analysis

**Target journal style:** Journal of Crystal Growth  
**Manuscript type:** Full research article / modeling plus experimental interpretation  
**Status:** Draft for internal review; spatial trends are supported by the current coupled model, while absolute nucleation probabilities remain uncalibrated until local supersaturation, AFM terrace statistics, and nucleation prefactors are measured.

## Authors

Yeatanir [surname], Anirban Phukan, [additional authors]

## Affiliations

[Department / institution]  
[Company / laboratory, if applicable]

## Corresponding Author

[Name, email]

## Highlights

- A wafer-scale 4H-SiC PVT startup model was coupled to radial CFD-derived species fluxes and seed temperature profiles.
- The model predicts that reduced nucleation hazard is strongly localized at the seed edge, consistent with observed edge polytype formation.
- Edge localization survives even for a flat 1BL terrace field, showing that CFD flux focusing alone is already edge-selective.
- Edge terrace widening amplifies the flux-driven edge localization; it is a sensitivity assumption that must be constrained by AFM.
- Critical nucleus sizes cannot be uniquely determined from flux alone, but sensitivity analysis shows that modest increases in supersaturation can collapse the critical island size from hundreds of SiC units to tens or fewer.

## Abstract

Polytype control during the initial stage of physical vapor transport (PVT) growth of 4H-SiC is often limited by localized nucleation events that occur before the growth front reaches a steady step-flow morphology. In 165-mm growth experiments considered here, foreign polytypes are observed preferentially near the seed edge. To interpret this behavior, we developed a coupled reactor-to-surface model that converts CFD-derived seed-surface species fluxes and radial temperature profiles into local elemental arrival rates, vicinal-terrace Burton-Cabrera-Frank (BCF) buildup, and a reduced spatial nucleation-risk metric on a nominal 4 degree off-cut C-face 4H-SiC seed. The CFD input consists of steady radial molar fluxes for Si, Si2C, SiC2, and minor clusters Si2C2, Si3C2, and Si2C3. Seed temperature profiles were digitized from radial temperature plots and treated as center-referenced Delta T(r) fields. The model predicts a strongly nonuniform carbon-limited growth proxy, with a deep mid-radius minimum near 44 mm and a maximum at the outer edge. Under the nominal terrace-bunching assumption, the 80-82.5 mm edge band comprises about 5% of the wafer area but contributes about 88% of the reduced integrated risk; the outer 10% of wafer area contributes about 98%. A flat 1BL terrace-width control still places about 73-74% of the reduced risk in the same 80-82.5 mm band, demonstrating that the edge localization is not solely imposed by the terrace-width assumption. Edge terrace widening amplifies the absolute risk by about two orders of magnitude in the reduced model. Across the digitized temperature profiles, the risk map remains edge-localized; temperature changes modify the reduced hazard much less than the radial flux and terrace-width fields. The results support a mechanism in which edge-enhanced flux, edge terrace bunching, and heterogeneous edge/corner nucleation sites push the seed periphery out of stable 4H step-flow and into new-island or macrostep-wall nucleation. A critical-nucleus-size analysis is presented separately in sensitivity form because the present CFD data provide fluxes but not local equilibrium supersaturation. For a representative line energy of 0.10 eV/A at 2319 K, the classical 2D critical island size decreases from approximately 708 SiC units at S_eff = 1.1 to about 39 units at S_eff = 1.5 and about 13 units at S_eff = 2.0. These estimates show why modest local supersaturation enhancement at the seed edge can plausibly activate foreign-polytype nucleation even when most of the wafer remains in step-flow.

## Keywords

Silicon carbide; physical vapor transport; polytype control; 4H-SiC; two-dimensional nucleation; CFD coupling; Burton-Cabrera-Frank; step flow; seed edge; critical nucleus

## Nomenclature

| Symbol | Meaning |
|---|---|
| r | radial coordinate from seed center |
| T_seed | local seed surface temperature |
| J_i | molar flux of vapor species i arriving at the seed |
| J_Si,atom | elemental silicon arrival flux |
| J_C,atom | elemental carbon arrival flux |
| S_eff | effective carbon-carrier supersaturation |
| Delta mu | chemical-potential driving force |
| L | vicinal terrace width |
| D_s | surface diffusivity |
| beta | 2D island step/edge line energy |
| Omega_2D | surface area per SiC unit in a 2D island |
| r* | critical 2D island radius |
| N* | critical number of SiC units in a 2D island |
| H | integrated nucleation hazard |

## 1. Introduction

Silicon carbide PVT growth combines high-temperature gas transport, source evolution, surface kinetics, and polytype thermodynamics. Although the stable growth of 4H-SiC is routinely achieved in optimized processes, the initial stage remains sensitive to local deviations from polytype-preserving step flow. Once an incompatible 2D island, macrostep-wall nucleus, or heterogeneous edge nucleus forms, subsequent growth can preserve or amplify the resulting stacking sequence, producing 6H, 3C, 15R, or mixed-polytype regions.

The startup stage is therefore not simply a question of maximizing mass transport. It is a transition problem: material delivery must increase enough to initiate useful growth, but not so abruptly or nonuniformly that adatoms accumulate on terraces faster than the pre-existing vicinal step train can incorporate them. Tairov and Tsvetkov emphasized this kinetic picture in their early analysis of SiC polytype control, arguing that an exponential or otherwise gradual increase in supersaturation can preserve the step-flow state while abrupt changes can trigger secondary nucleation. Later thermodynamic analyses by Kakimoto and co-workers and Shiramomo and co-workers connected this picture to PVT carbon-carrier supersaturation and C-face polytype stability.

In the present project, the motivating experimental observation is that foreign polytypes appear preferentially at the edges of 165-mm 4H-SiC seeds. This spatial selectivity is a strong constraint on the mechanism. If bulk temperature or global furnace pressure were the only drivers, polytype formation would be expected to be more uniform. Edge localization instead suggests that local transport, local terrace morphology, or heterogeneous edge nucleation lowers the effective barrier at the seed periphery.

Here we develop and apply a reduced wafer-scale model that couples CFD-derived seed-surface fluxes to a vicinal-step and 2D-nucleation interpretation layer. The purpose is not to claim a fully calibrated absolute nucleation rate. Rather, it is to identify which local quantities control the spatial risk pattern and to test whether the edge-polytype observation follows naturally from the measured or simulated reactor fields. The model uses species-resolved CFD fluxes, digitized radial temperature profiles, a 4 degree vicinal terrace model, BCF terrace buildup, and a reduced integrated hazard law. We then use classical 2D nucleation theory to estimate the critical nucleus size that would be expected once a local supersaturation is known.

## 2. Physical Picture

### 2.1 Reactor transport and species arrival

PVT growth of SiC is controlled by vapor species including Si, Si2C, and SiC2, with additional higher clusters possible depending on the reactor chemistry and CFD mechanism. A graphite-buffered SiC source does not generally produce a congruent 1:1 Si:C vapor. Vallejos-Burgos, Yost, and Abrahamson emphasized that the physically appropriate source reference for subliming SiC in contact with graphite is SiC(s) + C(graphite), giving a Si-rich vapor under typical PVT source temperatures.

At the seed, molecular fluxes are converted to elemental arrival fluxes. For the major species,

```text
J_Si,atom = J_Si + 2 J_Si2C + J_SiC2
```

```text
J_C,atom = J_Si2C + 2 J_SiC2
```

In the coupled model used here, minor clusters in the CFD spreadsheet are also included:

```text
Si2C2 -> 2 Si + 2 C
Si3C2 -> 3 Si + 2 C
Si2C3 -> 2 Si + 3 C
```

The reduced growth proxy is the carbon-limited SiC-unit flux,

```text
J_SiC,proxy = min(J_Si,atom, J_C,atom)
```

because the present CFD fluxes are Si-rich across the wafer.

### 2.2 Vicinal step-flow competition with terrace nucleation

For a nominal 4 degree off-cut 4H-SiC seed, the ideal terrace width for a one-bilayer step is approximately

```text
L_1BL = h_BL / tan(4 deg) ~ 3.6 nm
```

where h_BL is the 4H-SiC bilayer height. If steps bunch into m-bilayer macrosteps, L scales approximately as m L_1BL. This matters strongly because the perfect-sink BCF center buildup on a terrace scales as

```text
n_center - n_step = F L^2 / (8 D_s)
```

where F is the local arriving growth-unit flux and D_s is the relevant surface diffusivity. Thus doubling terrace width increases the buildup by a factor of four at fixed flux and diffusivity. A region with both increased flux and bunched terraces can become much more nucleation-prone than either effect alone would suggest.

### 2.3 Why edges are special

The seed edge differs from ordinary vicinal terrace regions in several ways:

1. Gas transport can focus at or near the edge.
2. Thermal gradients and boundary layers can change rapidly near the seed perimeter.
3. Steps can bunch or terminate at the edge, creating macrostep walls and facets.
4. The seed, holder, and graphite environment can provide heterogeneous nucleation sites.
5. Local supersaturation and Si/C ratio can differ from the wafer interior.

Therefore, edge polytype formation should not be interpreted only as ordinary homogeneous 2D nucleation on a flat terrace. It is likely a mixed problem: terrace adatom buildup feeds either 2D island formation, macrostep-wall nucleation, or seed-edge heterogeneous nucleation.

## 3. Model and Methods

### 3.1 Wafer geometry and mesh

The wafer was represented as a circular 165-mm seed with radius 82.5 mm and area 213.8 cm2. The computational mesh used 80 radial bins and 180 azimuthal bins. The CFD input used in this manuscript is axisymmetric, so azimuthal variation in the coupled output arises only from the mesh representation and not from the flux boundary condition.

### 3.2 CFD radial flux input

The CFD-derived radial flux data were supplied in the Excel file `flux data.xlsx`. These data were converted into

```text
data/cfd_flux_radial_steady_from_excel.csv
```

The table contains radial molar fluxes in mol/m2/s for:

```text
Si, Si2C, SiC2, Si2C2, Si3C2, Si2C3
```

The radial coordinate spans 0-82 mm. The fluxes are treated as steady in time based on the process statement that they do not vary during the modeled interval.

Key flux statistics from the extracted table are:

| Quantity | Area-/point-scale interpretation | Value |
|---|---:|---:|
| minimum all-species carbon-limited flux | near r = 41-44 mm | about 1.09e-5 mol/m2/s |
| maximum all-species carbon-limited flux | near r = 82 mm | about 1.03e-2 mol/m2/s |
| area-weighted carbon-limited flux in coupled wafer mesh | all species included | 8.39e-4 mol/m2/s |
| area-weighted arriving Si/C | all species included | 1.86 |

The flux field has a pronounced mid-radius minimum and an outer-edge maximum. This nonmonotonicity is central to the results.

### 3.3 Radial temperature profiles

The temperature profiles were supplied as a one-page PDF plot,

```text
/Users/yeatanir/Downloads/tprofile.pdf
```

showing Delta T_r relative to the seed center as a function of radius. The plot includes five profiles labeled B+29, M+29, F+29, P+29, and Q+29. Because the PDF contains an embedded raster rather than tabular data, the curves were digitized by color-threshold extraction. The extracted table is

```text
data/seed_temperature_profiles_digitized.csv
```

and the extraction notes are in

```text
data/seed_temperature_profiles_digitized_notes.md
```

The center temperature was taken from the current recipe model:

```text
T_center = 2046 C = 2319.15 K
```

The local temperature field was then

```text
T_seed(r) = T_center + Delta T(r)
```

The digitized profiles show a cold or near-center-reference seed center, hotter annular regions in some cases, and an edge drop in the cooler profiles.

### 3.4 Terrace-width field

The current coupled calculation used the pre-existing reduced wafer terrace assumption:

```text
1 BL terrace multiplier at center
4 BL terrace multiplier at edge
smooth radial interpolation
```

This gives:

```text
mean terrace width = 8.98 nm
p95 terrace width = 13.21 nm
maximum terrace width = 14.24 nm
```

This assumption is physically plausible for an edge-stressed or bunched morphology, but it must ultimately be replaced or constrained by AFM measurements of actual step height and terrace-width distributions.

### 3.5 Surface diffusivity

The reference surface diffusivity was the existing reduced-model sensitivity value:

```text
D_s,ref = 1.0e-8 m2/s at T_ref = 2046 C
```

For the coupled temperature-field runs, an Arrhenius temperature correction was included:

```text
D_s(T) = D_s,ref exp[-E_D/kB (1/T - 1/T_ref)]
```

The activation energy used for this draft was

```text
E_D = 0.96 eV
```

This is a C-face Si-adatom literature prior from a graphitization-context DFT study and should be treated as a sensitivity parameter, not a final calibrated PVT surface diffusivity. C adatom mobility on the C-face remains mechanistically uncertain because excess carbon can drive reconstruction rather than simple hopping.

### 3.6 Reduced BCF-screening hazard

The local BCF buildup was converted into a reduced nucleation-risk metric using the project's existing phenomenological wafer model. This model is not a calibrated classical-nucleation-theory (CNT) rate law. It is a screening metric used to identify where the supplied CFD flux field and terrace morphology concentrate risk before local supersaturation and line-energy data are available. For polytype alpha,

```text
I_alpha(r) = I0_alpha [B(r)/B_ref]^p f_T(r) f_chem(r)
```

with exponent p = 2 in the nominal configuration. The exponent is a sensitivity parameter that represents a nonlinear increase in island probability with terrace adatom buildup; it should not be interpreted as a fundamental nucleation exponent. The base rates are also uncalibrated sensitivity parameters:

```text
I0_4H = 1.0e-8 m-2 s-1
I0_6H = 2.0e-9 m-2 s-1
I0_3C = 5.0e-10 m-2 s-1
```

Therefore, absolute expected-nucleus counts should not yet be interpreted as predictive probabilities. In this draft, we use the metric primarily for relative spatial concentration, terrace-profile comparisons, and sensitivity analysis. A self-consistent CNT rate map would require local S_eff(r), beta_alpha, and an edge/heterogeneous nucleation correction.

For each cell,

```text
H_alpha(r) = integral I_alpha(r,t) dt
```

and the probability of at least one nucleus in area A_j is

```text
P_j = 1 - exp[-A_j H_total,j]
```

The exposure time used for the coupled steady-flux run was 294 min, corresponding to the 144 min pump-down interval plus a 150 min low-pressure hold in the current configuration. Because the flux input is steady, changing this exposure rescales absolute integrated hazards but does not change the normalized spatial concentration reported below.

### 3.7 Classical critical nucleus size

Classical circular 2D island nucleation was used separately to estimate critical size scales:

```text
Delta G(r) = 2 pi r beta - pi r^2 Delta mu / Omega_2D
```

so

```text
r* = beta Omega_2D / Delta mu
```

and

```text
Delta G* = pi beta^2 Omega_2D / Delta mu
```

with

```text
Delta mu = kB T ln(S_eff)
```

The effective carbon-carrier supersaturation used in the Shiramomo/Kakimoto framework is

```text
S_eff = (p_Si2C + 2 p_SiC2) / (p0_Si2C + 2 p0_SiC2)
```

The present CFD input provides fluxes, not local partial pressures or equilibrium p0 values at the seed. Therefore, r*(r) cannot yet be uniquely determined from the current CFD spreadsheet. We report critical size as a sensitivity analysis over plausible S_eff and beta values rather than mixing an uncalibrated flux-to-supersaturation conversion into the main spatial result.

For 4H-SiC, using a = 3.073 A gives the basal 2D area per SiC surface unit:

```text
Omega_2D = sqrt(3) a^2 / 2 = 8.18 A2
```

### 3.8 Diagnostic sensitivity tests

Three additional diagnostic calculations were performed to avoid attributing all edge localization to a single modeling choice:

1. **Flat-terrace control.** The coupled model was rerun with a spatially uniform 1BL terrace width. This isolates the contribution of the CFD flux field from the assumed 1BL-to-4BL edge bunching profile.
2. **Buildup exponent and diffusion activation sensitivity.** The BCF-screening exponent p was varied from 1 to 3, and the surface-diffusion activation energy was varied from 0 to 1.44 eV.
3. **Mesh refinement.** The B+29 nominal case was rerun with 40, 80, 160, and 320 radial bins. The outermost 2.5 mm fraction is sensitive to bin-edge definitions because it is a narrow annulus, so the outer-10%-area metric is used as the more robust headline concentration measure.

The diagnostic tables are stored in

```text
outputs/cfd_coupled_diagnostics/
```

## 4. Results

### 4.1 Radial flux produces a highly nonuniform growth proxy

The coupled model predicts an area-weighted carbon-limited growth proxy:

```text
37.7 um/h
```

but the local range is much wider:

```text
minimum near r = 44 mm: about 0.5 um/h
maximum near r = 82 mm: about 457 um/h
```

Thus the wafer does not experience a simple center-edge gradient. Instead, the CFD flux field creates a low-growth annulus near mid-radius and a high-growth edge band. The edge receives both high carbon arrival and a Si-rich composition, with area-weighted arriving Si/C about 1.86.

This is the first central result: the edge is not only geometrically special; it is also the region of maximum delivered growth flux.

### 4.2 Temperature profile changes are secondary in the current reduced model

The five digitized temperature profiles produced similar normalized risk maps. Table 1 summarizes the temperature spread in the nominal reduced model, while avoiding overinterpretation of absolute uncalibrated counts.

**Table 1. Coupled steady-CFD wafer results for the five digitized temperature profiles. Absolute reduced-risk units are uncalibrated; the useful quantities are relative spread and spatial concentration.**

| Profile | min Delta T (K) | max Delta T (K) | area-weighted Delta T (K) | relative total risk | 80-82.5 mm risk fraction | outer-10%-area risk fraction |
|---|---:|---:|---:|---:|---:|---:|
| B+29 | 0.14 | 12.69 | 10.09 | 1.00 | 0.875 | 0.983 |
| M+29 | -1.48 | 3.52 | 2.18 | 1.03 | 0.875 | 0.983 |
| F+29 | 0.09 | 4.26 | 3.27 | 1.02 | 0.875 | 0.983 |
| P+29 | 0.19 | 12.27 | 9.49 | 1.01 | 0.875 | 0.983 |
| Q+29 | -2.78 | 2.31 | 0.82 | 1.04 | 0.875 | 0.983 |

The warmest profiles slightly reduce the predicted hazard by increasing D_s. The coolest-edge Q+29 profile gives the largest reduced risk in the nominal p = 2, E_D = 0.96 eV case. However, the key result is not the few-percent profile ordering, which depends on the chosen D_s activation energy and digitization uncertainty. The robust result is that all five temperature profiles give the same edge-localized risk pattern.

This does not mean temperature is unimportant in general. It means that for the supplied flux field and the present reduced kinetic calibration, the edge flux/terrace combination is already so strong that modest Delta T variations do not change the location of risk.

### 4.3 Separating CFD flux focusing from terrace-width assumptions

The nominal terrace model assumes a smooth increase from 1BL terraces at the center to 4BL terraces at the edge. Because BCF buildup scales as L^2, this assumption can strongly amplify edge risk. To determine whether edge localization is already present in the CFD field, the model was rerun with a flat 1BL terrace width everywhere.

**Table 2. Effect of terrace-width assumption on edge concentration for the coupled CFD field. Values are fractions of total reduced risk.**

| Terrace model | Mean terrace width (nm) | 80-82.5 mm risk fraction | outer-10%-area risk fraction | relative total risk |
|---|---:|---:|---:|---:|
| flat 1BL | 3.59 | 0.73-0.74 | 0.84 | 1 |
| radial 1BL-to-4BL | 8.98 | 0.875 | 0.983 | about 200 |

The flat-terrace control is important: even without imposed edge terrace widening, approximately three quarters of the reduced risk remains in the outer 2.5 mm band. Therefore, the CFD flux field alone is strongly edge-selective. The radial terrace-bunching assumption does not create the edge localization from nothing; it amplifies the absolute risk and sharpens the localization.

This also identifies the most important experimental calibration need. AFM-measured terrace widths and macrostep statistics at center, mid-radius, outer radius, and edge are required before the model can predict absolute edge risk.

### 4.4 Nucleation hazard is overwhelmingly edge-localized

The most important result is the radial localization of the reduced hazard. For a representative high-Delta-T profile (B+29), the radial zone analysis is shown in Table 3.

**Table 3. Representative radial-zone decomposition for the B+29 temperature profile with the nominal radial 1BL-to-4BL terrace model. Absolute reduced-risk units are uncalibrated.**

| Radius zone (mm) | Area fraction | area-weighted growth proxy (um/h) | area-weighted terrace width (nm) | reduced-risk contribution | fraction of reduced risk |
|---|---:|---:|---:|---:|---:|
| 0-10 | 0.0156 | 244.9 | 3.68 | 3.40e-6 | 0.00054 |
| 10-20 | 0.0408 | 82.3 | 3.98 | 1.56e-6 | 0.00025 |
| 20-30 | 0.0750 | 16.1 | 4.61 | 2.20e-7 | 0.000035 |
| 30-40 | 0.1063 | 0.79 | 5.58 | 1.21e-9 | 0.00000019 |
| 40-50 | 0.1223 | 0.60 | 6.82 | 1.87e-9 | 0.00000030 |
| 50-60 | 0.1656 | 0.77 | 8.37 | 1.01e-8 | 0.0000016 |
| 60-70 | 0.1969 | 1.79 | 10.32 | 1.95e-7 | 0.000031 |
| 70-80 | 0.2281 | 46.6 | 12.61 | 7.77e-4 | 0.124 |
| 80-82.5 | 0.0494 | 365.8 | 14.11 | 5.48e-3 | 0.875 |

The outer 2.5 mm edge band contains only about 4.9% of the wafer area but contributes about 87.5% of the nominal reduced risk. The outermost 10% of wafer area contributes approximately 98%. Mesh-refinement tests preserve the edge localization, although the precise 80-82.5 mm fraction depends on how the narrow edge annulus cuts through radial cells. The outer-10%-area concentration is therefore the more robust headline metric.

The spatial concentration can be understood directly from the BCF scaling:

```text
B(r) ~ F(r) L(r)^2 / D_s(r)
```

At the edge, F is high and L is large. In the cooler-edge profiles, D_s is also lower. These factors multiply.

### 4.5 Input-field correlations identify the dominant raw drivers

Because the reduced hazard is defined as a monotonic function of BCF buildup, correlating BCF buildup with hazard is tautological. Table 4 therefore separates independent input fields from derived fields. For the coupled runs, area-weighted correlations of independent or semi-independent fields with the local reduced hazard H_total were approximately:

| Driver | Correlation with local hazard |
|---|---:|
| carbon atom flux / growth proxy | about 0.874 |
| terrace width | about 0.380 |
| Delta T | negative, about -0.29 to -0.59 depending on profile |
| surface diffusivity | negative, similar in magnitude to Delta T |
| arriving Si/C | about -0.33 |

Carbon flux is the strongest individual raw field. Terrace width is less correlated alone because it increases smoothly with radius, while the flux has a sharper edge maximum and a mid-radius minimum. Temperature enters through surface diffusivity and has a secondary effect in this dataset. The derived BCF buildup remains the best single predictor by construction, but it is not an independent explanatory variable.

### 4.6 Sensitivity to p, D_s activation energy, and mesh

The absolute reduced hazard changes strongly with the assumed BCF-screening exponent p, as expected for an uncalibrated nonlinear screening law. For B+29 with the nominal radial terrace model, changing p from 1 to 3 changes the integrated reduced risk by orders of magnitude. However, edge localization remains robust:

| p | E_D range (eV) | 80-82.5 mm risk fraction | outer-10%-area risk fraction |
|---:|---:|---:|---:|
| 1.0 | 0-1.44 | 0.635 | 0.856 |
| 1.5 | 0-1.44 | 0.789 | 0.952 |
| 2.0 | 0-1.44 | 0.875 | 0.983 |
| 2.5 | 0-1.44 | 0.926 | 0.994 |
| 3.0 | 0-1.44 | 0.956 | 0.998 |

Thus the absolute reduced-risk scale is not publishable without calibration, but the conclusion that the edge concentrates risk is stable across a broad exponent range. Temperature-profile spread increases with both p and E_D; for p = 2, the relative spread across the five digitized profiles is 0% at E_D = 0, about 2% at E_D = 0.48 eV, about 4% at E_D = 0.96 eV, and about 6% at E_D = 1.44 eV. This is why the manuscript treats the five-profile temperature ordering as a sensitivity result rather than as a precise quantitative prediction.

Mesh refinement from 40 to 320 radial bins changed the absolute reduced risk by less than about 7% in the B+29 nominal case. The outer-10%-area risk fraction remained near 0.98. The narrow 80-82.5 mm edge-band fraction is more sensitive to the radial-bin cut because it is only 2.5 mm wide and the edge flux changes steeply there; for that reason the outer-10%-area fraction is the preferred robust concentration metric.

### 4.7 Agreement with experimental edge polytypes

The experimental observation motivating this work is that foreign polytypes are seen at seed edges. At present this agreement is qualitative: the current draft does not yet include the number of growth runs, the characterization method, the edge-area fraction affected, or a run-by-run comparison between temperature-profile labels and observed defect severity. Those data should be added before submission. Nevertheless, the coupled model independently predicts that the edge is where new-island or edge-nucleation risk is concentrated. This agreement supports the following mechanism:

```text
edge flux focusing + edge terrace bunching + heterogeneous edge geometry
-> high BCF buildup and low effective nucleation barrier
-> edge-localized 2D/macrostep/heterogeneous nuclei
-> foreign polytype patches near the seed edge
```

This mechanism is more specific than a generic statement that the edge is hotter or colder. In the current calculation, the cold center does not dominate because the center has narrower terraces and does not have the largest carbon-limited flux. The edge dominates because it combines high flux with wide terraces and possible heterogeneous nucleation sites.

## 5. Critical Nucleus Size

### 5.1 What can and cannot be determined from the current data

The supplied CFD table gives species fluxes, not local partial pressures or equilibrium supersaturation. Therefore it is not yet possible to compute a unique critical radius r*(r) directly from the spreadsheet. The missing quantity is local S_eff, or equivalently Delta mu.

To compute r*(r) directly, future CFD output should include either:

```text
p_Si2C(r), p_SiC2(r), and local T_seed(r)
```

plus the corresponding equilibrium values

```text
p0_Si2C(T_seed), p0_SiC2(T_seed)
```

or a validated boundary-layer relation between the normal species fluxes and local supersaturation.

### 5.2 Sensitivity estimates

At T = 2319 K and Omega_2D = 8.18 A2, the critical size depends strongly on both beta and S_eff. Table 5 shows representative values.

**Table 5. Classical 2D critical nucleus size sensitivity at T = 2319 K.**

| beta (eV/A) | S_eff | r* (nm) | N* (SiC units) | Delta G*/kBT |
|---:|---:|---:|---:|---:|
| 0.05 | 1.10 | 2.15 | 177 | 16.9 |
| 0.05 | 1.50 | 0.51 | 9.8 | 4.0 |
| 0.05 | 2.00 | 0.30 | 3.3 | 2.3 |
| 0.10 | 1.10 | 4.29 | 708 | 67.5 |
| 0.10 | 1.50 | 1.01 | 39 | 15.9 |
| 0.10 | 2.00 | 0.59 | 13 | 9.3 |
| 0.20 | 1.10 | 8.59 | 2833 | 270 |
| 0.20 | 1.50 | 2.02 | 157 | 63.5 |
| 0.20 | 2.00 | 1.18 | 54 | 37.1 |
| 0.50 | 1.50 | 5.05 | 978 | 397 |
| 0.50 | 2.00 | 2.95 | 335 | 232 |
| 0.50 | 3.00 | 1.86 | 133 | 146 |

The important qualitative message is robust: near-equilibrium supersaturation gives large critical islands and large barriers, while modest increases in S_eff can shrink N* dramatically. For beta = 0.10 eV/A, increasing S_eff from 1.1 to 1.5 reduces N* from about 708 SiC units to about 39 units. Increasing S_eff to 2.0 reduces N* to about 13 units.

This is a plausible route to edge polytypes. If most of the wafer is near a safe step-flow supersaturation but the edge has enhanced carbon-carrier delivery or a heterogeneous barrier reduction, the edge can cross into a regime where critical nuclei are small enough to form during startup.

### 5.3 Heterogeneous edge correction

The classical circular-island expression above describes homogeneous 2D nucleation on a terrace. Edge nucleation should have a lower effective barrier. In a heterogeneous nucleation analogy,

```text
Delta G*_heterogeneous = f(theta) Delta G*_homogeneous
```

with f(theta) < 1 depending on contact geometry. Macrostep walls, seed-edge facets, and graphite/seed/holder composite sites can all lower the barrier. Yang et al. specifically considered heterogeneous initial PVT nucleation near seed-edge/graphite composite regions and reported lower nucleation thresholds for the preferred edge-associated site under their assumptions. The exact geometry and interfacial energies from that work should not be transplanted directly, but the qualitative conclusion supports treating the seed edge as a separate nucleation channel.

Therefore, the critical nucleus values in Table 5 should be interpreted as upper-bound terrace estimates unless the edge line energy and geometry are explicitly included.

## 6. Discussion

### 6.1 Cause of edge polytypes

The combined experimental and modeling evidence points to an edge-localized nucleation mechanism rather than a uniform thermodynamic instability. The cause is not simply that the edge is hotter, colder, or lower pressure. The cause is a local crossing of the step-flow stability boundary due to the product of transport, morphology, and heterogeneous nucleation:

```text
local supersaturation / flux
    x terrace-width amplification
    x reduced edge/macrostep nucleation barrier
    x lower diffusivity in cooler-edge cases
```

In BCF language, high F and large L raise the terrace adatom buildup. In classical nucleation language, high S_eff raises Delta mu and reduces r* and Delta G*. In edge-nucleation language, the geometric factor lowers the barrier further.

### 6.2 Why the center cold spot does not dominate

The seed center is cold or near the center-reference temperature in the digitized profiles, but it does not dominate the predicted hazard. The reasons are:

1. The center terrace width is small in the nominal morphology model.
2. The center does not have the largest carbon-limited flux.
3. The center is a small fraction of the wafer area.
4. The outer edge has a much stronger combination of high flux and widened terraces.

This is consistent with the experimental observation that polytypes appear at the edges rather than at the cold center.

### 6.3 Implications for process design

The model suggests that process improvements should target edge conditions specifically:

- reduce edge flux focusing;
- reduce edge terrace bunching or macrostep formation during conditioning;
- modify seed/holder geometry to reduce edge/corner supersaturation;
- avoid early high supersaturation at low pressure before the step train stabilizes;
- measure and control edge temperature and boundary-layer behavior, but recognize that temperature alone may not be the primary lever.

If only one diagnostic is available, interrupted-growth AFM should be performed at center, mid-radius, outer radius, and edge after the initial growth stage. The key measurements are terrace width, step bunching, macrostep density, and 2D island density. Raman or XRD maps should then be compared to the predicted edge-localized hazard.

### 6.4 What would make the model quantitatively predictive

The present model is a mechanistic reduced model. To make it quantitatively predictive, the following inputs are needed:

1. Local CFD partial pressures p_Si2C and p_SiC2 at the seed, not only normal fluxes.
2. Equilibrium p0_Si2C and p0_SiC2 at the local seed temperature using the chosen thermodynamic reference.
3. AFM-measured terrace-width distributions across radius.
4. Calibrated or DFT-derived C-face line energies beta_4H, beta_6H, beta_3C.
5. Separate terrace 2D nucleation and edge/macrostep heterogeneous nucleation channels.
6. Interrupted-growth island densities to fit the remaining prefactors without calibrating to the desired conclusion.

## 7. Conclusions

1. A coupled CFD-to-surface nucleation model was built for a 165-mm 4H-SiC PVT startup stage using radial species fluxes and digitized radial seed temperature profiles.

2. The CFD flux profile is highly nonuniform. It produces a carbon-limited growth proxy with a deep mid-radius minimum and a strong outer-edge maximum.

3. The predicted reduced nucleation hazard is overwhelmingly localized at the seed edge. In the representative B+29 profile, the 80-82.5 mm band contributes about 88% of the nominal reduced risk while comprising only about 5% of the wafer area; a flat-1BL terrace control still places about 73-74% of the reduced risk in this band.

4. This predicted edge localization agrees with the experimental observation that foreign polytypes appear at seed edges.

5. The likely cause is the combined effect of edge flux focusing, edge terrace bunching, and heterogeneous edge or macrostep nucleation, with temperature-mediated diffusivity playing a secondary role in the present calculation.

6. Critical nucleus size cannot yet be uniquely determined from the current flux-only CFD file. However, classical 2D nucleation sensitivity estimates show that modest edge supersaturation can shrink the critical island from hundreds of SiC units to tens or fewer, making edge polytype nucleation plausible.

7. The next decisive measurement/modeling step is to obtain local seed partial pressures or S_eff(r), plus AFM terrace distributions, so that maps of r*(r), N*(r), and Delta G*(r) can be computed directly.

## 8. Data and Code Availability

The reduced model, input tables, and generated outputs are stored in the project repository:

```text
sic_pvt_nucleation_model/
```

Important files for this manuscript draft:

```text
data/cfd_flux_radial_steady_from_excel.csv
data/seed_temperature_profiles_digitized.csv
data/seed_temperature_profiles_digitized_notes.md
configs/wafer_165mm_cfd_coupled.yaml
configs/wafer_165mm_cfd_coupled_flat_1bl.yaml
src/sic_pvt/cfd_coupling.py
scripts/run_cfd_coupled_wafer.py
outputs/cfd_coupled_steady_flux/cfd_coupled_summary.csv
outputs/cfd_coupled_steady_flux/*/wafer_cells.csv
outputs/cfd_coupled_steady_flux_flat_1bl/cfd_coupled_summary.csv
outputs/cfd_coupled_diagnostics/*.csv
```

The temperature profiles were digitized from a raster plot and should be replaced by original numerical CFD output for publication-quality analysis.

## 9. Figure Captions

**Figure 1.** Workflow for coupling reactor transport to wafer-scale nucleation risk. CFD provides species fluxes and temperature profiles at the seed surface. Species fluxes are converted to elemental Si and C arrival rates, then to a carbon-limited growth proxy. The vicinal-surface model combines local flux, terrace width, and surface diffusivity to compute BCF buildup and reduced nucleation hazard.

**Figure 2.** Digitized radial seed temperature profiles from `tprofile.pdf`. The profiles are plotted as Delta T relative to the seed center and show a cold or near-reference center, a hotter annular region for B+29 and P+29, and edge cooling in M+29 and Q+29.

Suggested file:

```text
outputs/cfd_coupled_steady_flux/Bplus29/delta_T_from_center_map.png
```

**Figure 3.** CFD-derived carbon atom flux or carbon-limited growth proxy across the wafer. The supplied steady radial CFD field creates a deep mid-radius minimum and a strong edge maximum.

Suggested files:

```text
outputs/cfd_coupled_steady_flux/Bplus29/carbon_flux_map.png
outputs/cfd_coupled_steady_flux/Bplus29/growth_rate_um_h_proxy_map.png
```

**Figure 4.** Arriving Si/C ratio map computed from the CFD species fluxes. The wafer is Si-rich in the area-weighted mean, with local radial variation.

Suggested file:

```text
outputs/cfd_coupled_steady_flux/Bplus29/arrival_Si_C_ratio_map.png
```

**Figure 5.** BCF center-buildup proxy map. The edge maximum arises from high local flux, wider terraces, and temperature-dependent diffusivity.

Suggested file:

```text
outputs/cfd_coupled_steady_flux/Bplus29/bcf_buildup_map.png
```

**Figure 6.** Integrated reduced nucleation hazard map. The hazard is sharply localized to the seed edge, consistent with experimental edge polytype formation.

Suggested file:

```text
outputs/cfd_coupled_steady_flux/Bplus29/nucleation_hazard_total.png
```

**Figure 7.** Critical nucleus sensitivity analysis showing r*, N*, and Delta G*/kBT as functions of S_eff for several assumed line energies beta. The plot illustrates that modest supersaturation enhancement can collapse the critical island size from hundreds of SiC units to tens or fewer.

## 10. Suggested Additional Tables

**Table S1.** Full extracted radial CFD species flux table.  
Source: `data/cfd_flux_radial_steady_from_excel.csv`

**Table S2.** Full digitized temperature-profile table.  
Source: `data/seed_temperature_profiles_digitized.csv`

**Table S3.** Full wafer-cell output for each temperature profile.  
Source: `outputs/cfd_coupled_steady_flux/*/wafer_cells.csv`

## 11. Declarations

### Competing Interests

The authors declare [no competing financial interests / specify as appropriate].

### Funding

[Insert funding sources.]

### Author Contributions

Conceptualization: [names]  
CFD calculations: [names]  
Model development: [names]  
Experimental characterization: [names]  
Writing - original draft: [names]  
Writing - review and editing: [names]

### Acknowledgments

The authors thank [names] for discussions on SiC PVT growth, CFD export formats, and wafer-edge characterization.

## References

1. F. Vallejos-Burgos, M. Yost, J. Abrahamson, Thermodynamics of SiC sublimation in PVT crystal growth, Journal of Crystal Growth 694 (2026) 128763. https://doi.org/10.1016/j.jcrysgro.2026.128763

2. Yu. M. Tairov, V. F. Tsvetkov, General principles of growing large-size single crystals of various silicon carbide polytypes, Journal of Crystal Growth 52 (1981) 146-150.

3. Yu. M. Tairov, V. F. Tsvetkov, Progress in controlling the growth of polytypic crystals, Progress in Crystal Growth and Characterization 7 (1983) 111-162.

4. K. Kakimoto, B. Gao, T. Shiramomo, S. Nakano, S.-i. Nishizawa, Thermodynamic analysis of SiC polytype growth by physical vapor transport method, Journal of Crystal Growth 324 (2011) 78-81. https://doi.org/10.1016/j.jcrysgro.2011.03.059

5. T. Shiramomo, B. Gao, F. Mercier, S. Nishizawa, S. Nakano, Y. Kangawa, K. Kakimoto, Thermodynamical analysis of polytype stability during PVT growth of SiC using 2D nucleation theory, Journal of Crystal Growth 352 (2012) 177-180. https://doi.org/10.1016/j.jcrysgro.2012.01.023

6. T. Shiramomo, B. Gao, F. Mercier, S. Nishizawa, S. Nakano, K. Kakimoto, Study of the effect of doped impurities on polytype stability during PVT growth of SiC using 2D nucleation theory, Journal of Crystal Growth 385 (2014) 95-99. https://doi.org/10.1016/j.jcrysgro.2013.03.036

7. H.-J. Guo et al., A competitive lattice model Monte Carlo method for simulation competitive growth of different polytypes in close-packed crystals: 4H and 6H silicon carbide, Computational Materials Science 100 (2015) 159-165. https://doi.org/10.1016/j.commatsci.2014.11.056

8. M. Camarda, A. La Magna, P. Fiorenza, F. Giannazzo, F. La Via, Defect formation and evolution in the step-flow growth of silicon carbide: A Monte Carlo study, Journal of Crystal Growth 310 (2008) 971-975.

9. N. Yang et al., A study of nucleation at initial growth stage of SiC single crystal by physical vapor transport, Journal of Crystal Growth 585 (2022) 126591. https://doi.org/10.1016/j.jcrysgro.2022.126591

10. W. Ai et al., Kinetic Monte Carlo study on the island shape evolution of the SiC crystal during the sub-monolayer nucleation growth, Journal of Crystal Growth 654 (2025) 128075.

11. K. Seino, A. Oshiyama, Microscopic mechanism of adatom diffusion on stepped SiC surfaces revealed by first-principles calculations, Applied Surface Science 561 (2021) 149927. https://doi.org/10.1016/j.apsusc.2021.149927

12. J. Borysiuk, J. Soltys, S. Krukowski et al., Role of structure of C-terminated 4H-SiC(000-1) surface in growth of graphene layers: transmission electron microscopy and density functional theory studies, arXiv:1109.6916.
