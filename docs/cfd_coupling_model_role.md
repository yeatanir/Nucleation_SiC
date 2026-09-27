# How the SiC PVT Nucleation Model Supports CFD

Date: 2026-09-03

## Purpose

A CFD model of SiC PVT can predict the reactor-side thermal, flow, pressure, and species-transport fields. That is necessary, but it is not sufficient for deciding whether a recipe will produce a stable 4H-SiC starting layer.

The crystal-growth question is:

```text
Will the local gas environment at the seed produce stable 4H step-flow,
or will it trigger 2D nucleation, macrosteps, or foreign polytypes?
```

The reduced nucleation model is therefore a **surface/nucleation interpretation layer** for CFD.

```text
CFD:
temperature, flow, pressure, species transport

↓

surface / nucleation model:
species arrival, surface supersaturation, BCF terrace buildup,
step-flow probability, 2D nucleation hazard, polytype-risk metrics

↓

experiment:
AFM, Raman, XRD, SIMS, XPS, growth rate, morphology
```

The CFD says where heat and mass go. The nucleation model says whether that heat and mass create useful 4H step-flow or dangerous secondary nucleation.

## What CFD Should Provide

For each seed-surface location and time, the most useful CFD outputs are:

```text
T_seed(r, phi, t)
T_source(r, z, t)
P_total(t)
u(r, z, t)
p_Si(r, z, t)
p_SiC2(r, z, t)
p_Si2C(r, z, t)
J_Si(r, phi, t)
J_SiC2(r, phi, t)
J_Si2C(r, phi, t)
```

The highest-value seed-side fields are:

- local seed temperature;
- local Si, SiC2, and Si2C fluxes;
- local carbon-carrier supersaturation;
- radial and azimuthal flux nonuniformity;
- center-edge thermal nonuniformity;
- edge/corner flux enhancement;
- pressure-ramp-dependent transition from high-pressure transport to low-pressure diffusive transport.

These are exactly the quantities that are currently simplified in the reduced wafer model.

## What The Nucleation Model Adds

The nucleation model takes CFD fields and asks:

```text
Given this local arriving vapor,
what happens on the 4 degree offcut C-face 4H-SiC surface?
```

It adds:

- 4 degree vicinal step density;
- terrace-width distribution;
- BCF terrace adatom buildup;
- step-flow capture versus terrace island formation;
- integrated 2D nucleation hazard;
- foreign-polytype hazard;
- seed-edge / macrostep risk;
- CeO2 and N2 sensitivity variables;
- links to AFM/Raman/SIMS/XPS observables.

The coupled logic is:

```text
CFD reactor model
    ↓
T_seed(r,phi,t), J_Si, J_SiC2, J_Si2C
    ↓
surface BCF / nucleation model
    ↓
step-flow vs 2D nucleation map
    ↓
4H / 6H / 3C / 15R risk metrics
```

## Better Source Boundary Conditions

One of the most important improvements from the current work is that the CFD source boundary should not be a guessed single “SiC vapor” species.

Using Vallejos-Burgos, Yost & Abrahamson 2026, the source should be represented by the graphite-buffered equilibrium:

```text
SiC(s) + C(graphite)
```

with:

```text
a_SiC = 1
a_C = 1
```

Then source temperature sets the equilibrium source partial pressures:

```text
T_source -> p_Si, p_SiC2, p_Si2C
```

At 2473 K, the graphite-buffered source vapor values are approximately:

```text
p_Si   = 96.24 Pa
p_SiC2 = 23.08 Pa
p_Si2C = 14.25 Pa
P_vap  = 136.2 Pa
Si/C   = 2.42
```

This gives CFD a physically defensible source-vapor boundary condition.

Instead of:

```text
SiC(s) -> generic SiC vapor
```

the CFD should transport:

```text
Si(g)
SiC2(g)
Si2C(g)
```

This matters because most vapor-phase carbon is carried by SiC2 and Si2C, while much of the vapor can be atomic Si.

## Species Bookkeeping At The Seed

Once CFD gives species fluxes to the seed, the nucleation model converts molecular fluxes into elemental arrival fluxes:

```text
J_Si,atom = J_Si + J_SiC2 + 2 J_Si2C
```

```text
J_C,atom = 2 J_SiC2 + J_Si2C
```

Then:

```text
Si/C_arriving = J_Si,atom / J_C,atom
```

and a reduced carbon-limited SiC growth proxy is:

```text
J_SiC,proxy = min(J_Si,atom, J_C,atom)
```

Two CFD cases can have the same total mass flux but different Si/SiC2/Si2C composition. Those cases may have different surface C/Si ratios, different 2D nucleation tendencies, and different polytype stability.

## From CFD Flux To Step-Flow Risk

The 4 degree offcut creates a dense train of pre-existing steps.

For 4H-SiC:

```text
h_BL ≈ 0.2513 nm
```

For a 4 degree offcut:

```text
L = m_BL h_BL / tan(4 deg)
```

So:

```text
1BL terrace ≈ 3.595 nm
2BL terrace ≈ 7.19 nm
4BL terrace ≈ 14.38 nm
```

The BCF perfect-sink terrace buildup is:

```text
n_center - n_step = F L^2 / (8 D_s)
```

This equation is a direct bridge between CFD and nucleation.

CFD supplies:

```text
F(r, phi, t)
```

AFM or a terrace model supplies:

```text
L(r, phi, t)
```

surface kinetics supplies:

```text
D_s(T)
```

Then the model estimates terrace adatom buildup.

If buildup remains low:

```text
arriving material is captured by existing steps -> step-flow
```

If buildup becomes too high:

```text
terrace adatom concentration rises -> 2D island nucleation risk
```

This is the central interpretation that CFD alone does not provide.

## Wafer-Scale Integrated Hazard

For a 165-mm wafer:

```text
A = pi(82.5 mm)^2 = 213.8 cm2
```

Therefore local nucleation rates must be integrated over both time and area.

For each polytype or nucleation channel:

```text
H_alpha(r, phi) = integral I_alpha(r, phi, t) dt
```

For a cell with area `A_j`:

```text
P_alpha,j = 1 - exp[-A_j H_alpha,j]
```

For the whole wafer:

```text
H_foreign = integral_A integral_t [I_3C + I_6H + I_15R] dt dA
```

```text
P(any foreign nucleus) = 1 - exp[-H_foreign]
```

This is where CFD becomes much more actionable. CFD gives spatial nonuniformity; the surface model converts that nonuniformity into wafer-scale starting-layer risk.

## Recipe Comparison

CFD can simulate different pressure programs:

```text
current ramp
instant drop
fast exponential
slow exponential
linear-pressure ramp
log-linear ramp
with / without 2 Torr hold
```

The nucleation model can then rank those recipes by growth-relevant metrics:

```text
time to reach low-pressure diffusive window
resolved growth exposure
step-flow area fraction
2D nucleation hazard
foreign-polytype hazard
edge/corner hazard
macrostep hazard
```

The current reduced model shows why this is important:

```text
current ramp enters the <20 Torr resolved window around 92 min
instant drop enters almost immediately
fast exponential enters much earlier
linear-pressure-delayed looks low-risk only because it delays useful growth
```

For CFD, the nucleation model is therefore the scoring function. CFD gives detailed transport; the surface model says which transport history is safer for the starting layer.

## Edge And Macrostep Risk

CFD is especially useful near:

- seed edge;
- crucible wall;
- source/seed gap changes;
- porous graphite inserts;
- flow channels;
- thermal nonuniformities;
- local hot/cool spots.

These regions may have:

```text
higher or lower flux
different C/Si arrival ratio
different temperature
different supersaturation
different boundary-layer thickness
different step-bunching tendency
```

The nucleation model should treat the seed edge and macrosteps separately from ordinary flat terraces, because heterogeneous nucleation at an edge/corner or macrostep wall is not the same problem as 2D nucleation on a regular vicinal terrace.

## CeO2 / N2 Coupling

CeO2 and N2 introduce additional mechanisms that CFD and the surface model should handle together.

Possible CeO2-related mechanisms:

```text
CeO2 changes source sublimation
Ce-containing vapor reaches seed
Ce/O modifies surface or step energetics
Ce interacts with N
Ce + N causes macrosteps
Ce changes effective C/Si delivery
```

CFD can help answer the reactor-side questions:

- where Ce-containing vapor would be transported;
- whether CeO2 source placement changes local gas composition;
- whether CeO2 increases source mass loss;
- whether carrier-gas flow delivers Ce/O species uniformly;
- whether the seed edge is enriched relative to the center.

The surface model handles the nucleation-side interpretation:

```text
Ce coverage proxy
N2 activity / timing
Ce-induced 2D barrier shift
Ce-induced step-capture change
Ce x N macrostep penalty
```

In reduced form:

```text
theta_Ce(r, phi, t) = theta_0(r, phi) exp(-t / tau_Ce)
```

and:

```text
I_alpha -> I_alpha exp[-DeltaG_chem,alpha(theta_Ce, N2) / kBT]
```

This does not claim a calibrated Ce mechanism yet. It defines what must be measured and what model parameter each measurement constrains.

## Parameters CFD Can Improve

CFD can reduce uncertainty in:

```text
T_source(r,z,t)
T_seed(r,phi,t)
source-seed temperature gradient
species partial pressures
species fluxes at seed
boundary-layer thickness
radial flux nonuniformity
edge/corner enhancement
effect of pressure ramp on transport
effect of source geometry
effect of porous graphite inserts
```

These are currently crude, proxy, or sensitivity variables in the reduced model.

For example, the current reduced transport law is:

```text
below about 20 Torr: J_i proportional to 1/P
above about 20 Torr: unresolved
```

CFD can replace that with:

```text
J_i(r, phi, t)
```

That is a major upgrade.

## What The Nucleation Model Gives Back To CFD

CFD does not automatically know which output matters for crystal quality.

The nucleation model gives CFD target metrics:

```text
minimize integrated 2D nucleation hazard
minimize 3C/6H/15R hazard
avoid high BCF terrace buildup
avoid excessive carbon-carrier supersaturation
avoid edge/corner nucleation
avoid macrostep-prone conditions
maximize useful step-flow growth exposure
```

This changes the CFD design objective from generic uniformity to crystal-growth outcome.

For example:

```text
Recipe A may give higher growth rate,
but if it pushes bunched edge terraces above the 2D-nucleation threshold,
it is not a better startup recipe.
```

The coupled CFD/surface model can find the recipe that balances growth rate with low starting-layer risk.

## Practical Data Exchange Format

The CFD model should export a seed-surface table such as:

```text
time_s
r_m
phi_rad
T_seed_K
P_total_Pa
J_Si_mol_m2_s
J_SiC2_mol_m2_s
J_Si2C_mol_m2_s
p_Si_Pa
p_SiC2_Pa
p_Si2C_Pa
u_normal_m_s
u_tangential_m_s
```

The nucleation model will add:

```text
J_Si_atom
J_C_atom
SiC_arriving
S_eff
terrace_width_nm
step_density_m_inv
BCF_buildup
I_4H
I_6H
I_3C
I_15R
H_4H
H_6H
H_3C
H_15R
P_step_flow
P_2D_nuc
P_foreign
```

The resulting plots should include:

```text
temperature map
carbon-carrier flux map
Si/C arrival map
terrace-width map
BCF buildup map
2D hazard map
foreign-polytype risk map
edge-risk map
macrostep-risk map
```

## Coupling Workflow

Recommended workflow:

```text
1. CFD simulation
   Input:
     furnace geometry, source, seed, pressure recipe,
     thermal boundary conditions, source chemistry assumptions
   Output:
     T(r,z,t), u(r,z,t), p_i(r,z,t), J_i(seed,t)

2. Species conversion
   Use Si / SiC2 / Si2C fluxes.
   Compute elemental Si/C and carbon-carrier supersaturation.

3. Wafer surface model
   Use 4 degree offcut, terrace distribution, BCF buildup,
   step-flow capture, and 2D nucleation hazard.

4. Experimental comparison
   AFM: terrace width, step height, island density.
   Raman/XRD: polytype maps.
   SIMS/XPS: Ce, N, O.
   Mass/thickness: growth rate and sublimation.

5. Calibration
   Fit uncertain surface parameters only to independent observables.

6. Recipe/design iteration
   Change pressure ramp, source placement, CeO2 dose,
   N2 timing, thermal gradient, or porous insert geometry.
```

## How This Helps Furnace Design

The combined CFD plus nucleation model can answer practical process questions:

### Is the current pressure ramp protecting the seed?

The model can test whether the ramp avoids high supersaturation before the step train can consume arriving species.

### Where should the wafer be inspected?

The model can identify likely high-risk regions:

```text
center
mid-radius
near-edge
edge/corner
hot zones
high-flux zones
bunched-step zones
```

### Should N2 be delayed?

If early N2 increases macrostep or foreign-polytype risk in the coupled model, delayed N2 becomes a testable strategy. Total pressure must be held fixed by replacing removed N2 with Ar.

### Does CeO2 help or hurt?

The coupled model can separate:

```text
CeO2 as 4H stabilizer
CeO2 as sublimation enhancer
CeO2 as step modifier
CeO2 + N as macrostep risk
```

### Do porous graphite inserts help?

CFD can predict how inserts redistribute temperature, flow, and species. The nucleation model can say whether that redistribution reduces 2D nucleation or merely changes local C/Si.

### Should the edge be treated separately?

Yes. The edge/corner region is a distinct heterogeneous nucleation environment. CFD can quantify edge flux and temperature; the surface model can convert that into an edge-risk metric.

## Guardrails

The coupled model should not overclaim.

Current honest outputs:

```text
relative hazard
sensitivity to terrace width
sensitivity to ramp timing
where risk is expected to concentrate under assumed fields
which experiments discriminate mechanisms
```

Current non-calibrated quantities:

```text
absolute 3C/6H/15R nuclei count
absolute Ce surface coverage
exact 4H/6H probability
true N incorporation profile
true Ce-containing gas species
absolute source-to-seed species flux without CFD or calibration
```

Those require CFD fields, interrupted-growth data, and chemistry/transport calibration.

## Final Framing

The CFD model provides the reactor truth:

```text
what temperature, flow, and species fields reach the seed
```

The nucleation model provides the crystal-growth interpretation:

```text
whether those fields produce safe 4H step-flow or dangerous 2D nucleation
```

The combined model is the useful process-development tool:

```text
furnace design / recipe / CeO2 / N2
    ↓
CFD transport fields
    ↓
surface step-flow and 2D nucleation model
    ↓
measurable wafer morphology and polytype outcomes
```

This is how CFD becomes directly useful for growing better SiC crystals, not only for visualizing gas flow.
