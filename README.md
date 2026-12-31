# SiC PVT growth: from the furnace drawing to the atoms

A multiscale model of 4H-SiC physical-vapour-transport (PVT) growth. It goes from the furnace drawing, through heat, vapour and
Si:C chemistry, to the growth front. From there it follows the boule and its (000-1) facet, the steps on the surface, and the
atoms in them. It answers one practical question at every scale: **where and when does growth leave clean 4H step flow?**
That happens through carbon inclusions, Si droplets, 2D nucleation of foreign polytypes on the facet, and polycrystal at the
seed edge.

The same engine runs in Python (`sic_pvt.reactor`) and in the browser (**SiC Growth Studio 7**, one self-contained HTML file).

![Model architecture](docs/img/architecture.svg)

---

## Contents

1. [Quick start](#quick-start)
2. [The studio](#the-studio)
3. [Physics, scale by scale](#physics-scale-by-scale)
   1. [Furnace: induction, heat, surface-to-surface radiation](#1-furnace-induction-heat-surface-to-surface-radiation)
   2. [Vapour transport and Si:C chemistry](#2-vapour-transport-and-sic-chemistry-at-the-surfaces)
   3. [The growth front, the boule and the facet](#3-the-growth-front-the-boule-and-the-facet)
   4. [Terraces, 2D nucleation and polytypes](#4-terraces-2d-nucleation-and-polytypes)
   5. [Seed-edge polycrystal guardrail](#5-seed-edge-polycrystal-guardrail)
   6. [Start-up and the pressure ramp](#6-start-up-and-the-pressure-ramp)
   7. [Morphology and atoms windows](#7-morphology-and-atoms-windows)
4. [Validation and open-data checks](#validation-and-open-data-checks)
5. [What is calibrated, what is assumed](#what-is-calibrated-what-is-assumed)
6. [Repository map](#repository-map)
7. [References](#references)

---

## Quick start

```bash
pip install -e '.[dev]'
pytest                                              # all tests, including Python ↔ browser parity
sic-pvt studio                                      # the studio on the Python engine (local server)
open studio/dist/SiC_Growth_Studio.html             # or the studio on its own browser engine, no install

sic-pvt import my_furnace.dxf -o furnaces/mine/furnace.json   # your own hot zone (plug and play)
sic-pvt check  furnaces/mine/furnace.json --png preview.png   # see what was recognised
sic-pvt run    furnaces/mine/furnace.json -o outputs/run1     # full recipe: heat-up → growth → cool-down
python scripts/leoben_benchmark.py furnaces/mine/furnace.json --rays --paper   # cross-checks vs Ramadan et al. 2026
```

A DXF half-section of any hot zone becomes a `furnace.json`: regions, materials, roles (seed, source, growth cavity), coil,
pyrometers and recipe. Keep private drawings and logs in `furnaces/private/`, which is git-ignored. Details:
[docs/reactor_and_studio.md](docs/reactor_and_studio.md).

## The studio

Studio 7 has four linked windows over one run. **Click anywhere on the wafer map** and the Morphology and Atoms windows show
that spot, at the time on the timeline.

| | |
|---|---|
| **Furnace**: the live 3D hot zone. Glow is black-body colour from the computed temperatures; Si/Si₂C/SiC₂ particles follow the computed vapour fluxes; the HUD gauges read the growth front live. ![Furnace](docs/img/studio/furnace.jpg) | **Boule**: the grown boule from the integrated growth rate, cut along the off-cut plane. The cut shows growth striations every 2 h and the darker facet core (N-rich, as in real N-doped boules). The wafer map can be coloured by appearance, rate, σ, terrace width, 2D hazard or facet. ![Boule](docs/img/studio/boule.jpg) |
| **Facet & off-cut map**: the (000-1) facet sits off-centre on the up-step side; colour = local tilt to (0001). ![Facet](docs/img/studio/boule_facet.jpg) | **Morphology, facet**: on the facet, steps come from screw-dislocation spirals, two 0.5 nm arms spaced by λ_sp = 19 r*. ![Spiral](docs/img/studio/morph_facet.jpg) |
| **Morphology, flank**: BCF step train with 4H step pairing and bunching, at the local terrace width and σ. ![Steps](docs/img/studio/morph_vicinal.jpg) | **Atoms, step flow**: KMC on a true 4H lattice (Si and C sublattices, ABCB stacking, C- or Si-face) at the probe T and vapour C/Si. ![KMC](docs/img/studio/atoms_kmc.jpg) |
| **Atoms, 2D island**: registry-resolved island nucleation. Mint islands continue 4H; red ones sit in the faulted hollow (a stacking fault, the seed of 6H/3C). Δμ starts at the probe value, with a what-if slider. ![Island](docs/img/studio/atoms_island.jpg) | **Atoms, polytypes**: 2H/3C/4H/6H/15R built from their stacking sequences with real a, c and the 1.89 Å Si–C bond; h/k sites labelled. ![Polytypes](docs/img/studio/atoms_poly.jpg) |

The **Analyze** tab keeps the engineering instruments: geometry and materials editor, run charts, fields, and seed and
nucleation profiles. Snapshots above are of the bundled generic 150 mm example furnace.

---

## Physics, scale by scale

Each section gives the idea in words, then the equations the code solves. Symbols: T temperature, p partial pressure,
σ supersaturation, a_C carbon activity, h grown thickness, θ₀ = 4° off-cut, β step free energy, Ω₂ area per site in a
bilayer island, x_s adatom diffusion length, kT thermal energy.

### 1. Furnace: induction, heat, surface-to-surface radiation

![Furnace physics](docs/img/furnace_physics.svg)

**Idea.** The RF coil drives eddy currents in the skin of the graphite crucible. That heat flows by conduction through
graphite and felt and by radiation across gas gaps, then leaves through the lid, where a pyrometer reads it and a PID loop
sets the power. Inside the growth cavity the seed and the source see each other and the hot walls by radiation, and that
exchange decides how the temperature varies across the seed.

**Equations.** The flux function ψ = rA_φ solves

```math
-\partial_r\!\left(\tfrac{1}{r}\partial_r\psi\right)-\partial_z\!\left(\tfrac{1}{r}\partial_z\psi\right)+\frac{j\omega\mu_0\sigma}{r}\,\psi=\mu_0 J_\varphi,
\qquad q=\tfrac12\sigma\omega^2\left|\psi/r\right|^2
```

and the heat equation is solved with implicit finite volumes, temperature-dependent properties and Newton-linearised
radiation to the outside:

```math
\rho c\,\partial_t T=\nabla\!\cdot(k\nabla T)+q+\sum_{b}S_{ab}\,\sigma\!\left(T_b^4-T_a^4\right)
```

In the growth cavity the last term is a gray, diffuse **surface-to-surface radiosity** exchange. View factors F between ring
faces are ray-traced through the axisymmetric geometry (Halton-stratified, cosine-weighted, reciprocity enforced). With E the
emissivities,

```math
K=(I-F)\,\big(I-(I-E)F\big)^{-1}E
```

The links are linearised with σ(T_a² + T_b²)(T_a + T_b). Other gas gaps use an effective radiative conductivity.

### 2. Vapour transport and Si:C chemistry at the surfaces

**Idea.** The source (SiC + C) sublimes into Si, Si₂C and SiC₂. They diffuse through argon to the cooler seed. At 2 Torr the
vapour is most of the gas, so Stefan flow speeds transport several-fold. At every surface, evaporation and condensation
compete (Hertz–Knudsen). The crystal must take Si and C in a 1:1 ratio, and that constraint sets its carbon activity a_C:
- **a_C = 1**: the surface is carbon-saturated, so graphite inclusions can form.
- **a_C at its lower bound**: Si is in excess, so Si droplets can form.

Graphite walls react: they become SiC + C where Si deposits and stay bare graphite (corroding, releasing C) elsewhere. Some Si
also leaks through them.

```math
\nabla\!\cdot\!\left(\frac{D_i\,\nabla p_i}{(1-x_v)RT}\right)=0,\qquad
J_i=\frac{\alpha\,(p_i-p_i^*)}{\sqrt{2\pi M_iRT}},\qquad p_i^*=p_{i,\mathrm{eq}}(T)\,a_C^{\,c_i-s_i}
```

```math
\sum_i (s_i-c_i)\,J_i=0\;\Rightarrow\;a_C\in[a_{C,\min},1],\qquad
G=\frac{M_{\mathrm{SiC}}}{\rho_{\mathrm{SiC}}}\min(J_{\mathrm{Si}},J_{\mathrm C}),\qquad
\sigma=\sqrt{\frac{p_{\mathrm{Si}}\,p_{\mathrm{SiC_2}}}{p_{\mathrm{Si,eq}}\,p_{\mathrm{SiC_2,eq}}}}-1
```

Here s_i and c_i are the Si and C atoms in species i. Equilibrium pressures over SiC + C follow Vallejos-Burgos et al. 2026.
D_i is Chapman–Enskog in Ar, or optionally Kaldis–Piechotka as in Ramadan et al. 2026.

### 3. The growth front, the boule and the facet

![Facet formation](docs/img/facet.svg)

**Idea.** On a 4°-off seed the surface starts as a uniform staircase of 3.6 nm terraces. As the front turns convex, its
slope adds to the off-cut on one side and cancels it on the other (the up-step side, φ = 180°). Where the cancellation is
complete the surface is singular (000-1): a **facet**. The off-cut supplies no steps there; they must come from spirals at
threading screw dislocations, or from 2D nucleation. Growing that way needs extra supersaturation, so the facet lags behind
the dome until it reaches it. The facet is therefore the flat (000-1) cut of the dome at that lag depth: the Brice/Voronkov
facet model, written here for vapour growth.

**Equations** (`sic_pvt/reactor/nucleation_map.py`, same in the browser):

```math
\tan\theta_{\mathrm{loc}}(r,\varphi)=\left|\tan\theta_0\,\hat x-\nabla h\right|,\qquad
L_{\mathrm{flank}}=\frac{h_{BL}}{\tan\theta_{\mathrm{loc}}}\;(h_{BL}=0.2513\ \mathrm{nm})
```

```math
\sigma_f=\sqrt{\sigma_v\,\sigma_1},\quad \sigma_1=\frac{19\,\beta\,\Omega_2}{2\,x_s\,kT},\qquad
\delta=\frac{\sigma_f-\sigma_v}{(\mathrm d\sigma/\mathrm dT)\,G_{T,\mathrm{crystal}}},\qquad
\text{facet}=\{\,h_c\ge\max h_c-\delta\,\},\; h_c=h-\tan\theta_0\,x
```

The spiral law (BCF: growth rate ∝ σ²/σ₁) is matched to step flow (∝ σ) to get σ_f. G_T is the axial gradient in the
crystal behind the front, because the lagging facet sits on that isotherm field. On the facet the terraces are spiral-spaced,
λ_sp = 19 r* with r* = βΩ₂/Δμ, provided the facet holds at least one TSD (ρ_TSD = 10³ cm⁻²). Otherwise they are as wide as
the facet.

### 4. Terraces, 2D nucleation and polytypes

![BCF and CNT](docs/img/bcf_cnt.svg)

**Idea.** Adatoms land on a terrace, diffuse a distance x_s ≈ 20 nm, and attach to a step. On the 3.6 nm flank terraces
they reach a step almost at once, so the supersaturation at the terrace centre stays tiny and no islands form. On the
200 nm facet terraces the centre approaches the vapour σ, and an island can form if it beats the edge energy. An island can
also form in the **wrong stacking position**. That costs only a small excess energy Ω₂Δσ_α, but it matters exponentially
when the barrier is large. Such an island is how 6H/3C/15R inclusions start, and it is why they appear on and around facets
in real boules.

```math
\sigma_s(x)=\sigma_v\!\left[1-\frac{\cosh\!\big((x-L/2)/x_s\big)}{\cosh\!\big(L/2x_s\big)}\right],\qquad
\Delta\mu_\alpha=kT\ln(1+\sigma_s)-\Omega_2\,\Delta\sigma_\alpha
```

```math
\Delta G^*_\alpha=\frac{\pi\beta^2\Omega_2}{\Delta\mu_\alpha},\qquad
J_\alpha=n_1\,\omega^*\,Z\,e^{-\Delta G^*_\alpha/kT},\qquad
H_\alpha(r,\varphi)=\int J_\alpha\,\mathrm dt,\qquad P_{\text{step flow}}=e^{-\sum_\alpha\int H_\alpha\,\mathrm dA}
```

β is the step free energy with the terrace–step–kink correction (edge energy prior 0.6 eV per site). Δσ_α is the polytype
surface-energy excess (6H: 0.0092, 3C: 0.0147 J m⁻²). The rate is averaged over the BCF profile. Because the absolute count
depends exponentially on β², the studio also reports a **nucleation margin**: σ_facet / σ_onset, where σ_onset gives one
nucleus per facet per hour. Above 1, expect islands and foreign polytypes on the facet.

![Stacking](docs/img/stacking.svg)

### 5. Seed-edge polycrystal guardrail

**Idea.** The graphite holder and guide around the seed edge can grow polycrystalline SiC if the vapour there is
supersaturated with respect to SiC + C. This is 3D heterogeneous nucleation, kept separate from the terrace physics.

```math
\Delta G^*=f\,\frac{16\pi\gamma^3\Omega^2}{3\,(kT\ln S)^2},\qquad J=J_0\,e^{-\Delta G^*/kT},\qquad S=1+\sigma_{\text{wall}}
```

f γ³ is calibrated so that J(S* = 1.43, 2700 K) = 1 nucleus m⁻² h⁻¹, which reproduces the onset Yang et al. 2022 report at
the seed-edge/crucible corner (γ_eff ≈ 0.42 J m⁻²). That window holds under their assumptions; it is not a universal limit.

### 6. Start-up and the pressure ramp

The recipe supports a conditioning hold at high Ar pressure (`tHold`) and two pump-down shapes (`pumpShape`):
- `log`: exponential decay of the pressure.
- `linear`: linear in P, so most of the drop comes at the end.

Output steps refine to tPump/12 through pump-down and the first growth hour. Generic 150 mm furnace, full recipe:

| start-up | peak σ in pump-down | peak σ in the 1st growth hour | peak facet margin (4H / 6H / 3C) | boule centre / edge |
|---|---|---|---|---|
| 0.5 h log ramp (default) | 0.047 | 0.056 | 0.42 / 0.38 / 0.36, at the start of growth | 13.8 / 4.1 mm |
| 3 h log ramp | 0.049 | 0.052 | 0.44 / 0.40 / 0.38, later in growth | 13.9 / 4.2 mm |
| 0.5 h linear ramp | 0.007 | **0.060** | 0.43 / 0.39 / 0.37, at the start of growth | 13.8 / 4.1 mm |
| 2 h hold + 3 h log ramp | 0.049 | 0.052 | 0.44 / 0.40 / 0.38 | 13.9 / 4.2 mm |

In this furnace the ramp shape changes the peak σ by under 10 %, and no variant reaches the 2D-nucleation onset. The
linear ramp gives the sharpest σ spike at the start of growth. In this furnace, nucleation risk is set by the facet during
steady growth, not by the ramp. Your furnace may differ; `run_case` gives the same table for any `furnace.json`.

### 7. Morphology and atoms windows

* **Step train** (`studio/src/micro/steps.js`): BCF terraces with the two 4H step types, which have different kinetics and
  pair into 0.5 nm half-unit-cell steps. It includes step–step repulsion, line stiffness and shot noise. It runs at the
  probe T, σ, rate and local tilt.
* **Facet spiral**: an Archimedean double spiral with arm spacing λ_sp = 19 r* at the facet σ_f. The 0.5 nm arms are the
  two halves of a 1c TSD, as AFM shows on C-facets.
* **4H lattice KMC** (`micro/kmc.js`): rejection-free KMC on a true 4H lattice. It has Si and C sublattices, nearest-neighbour
  Si–C bonds (3 tilted + 1 vertical), next-nearest same-species bonds, and C- or Si-face termination (Krzyżewski &
  Załuska-Kotur scheme). The window holds 4 or 8 steps; the helical boundary needs a multiple of the 4H period.
* **Registry island KMC** (`micro/island.js`): a lattice gas on the two hollow registries of the layer below.
  - Bond energy = edge energy; a faulted site pays Ω₂Δσ.
  - Detailed balance against the kink site.
  - Adatoms hop between hollows (a/√3) and islands of different registry exclude each other.
  - Islands nucleate where CNT says they should, around Δμ ≈ 2.5 kT, ΔG*/kT ≈ 8. At high driving force faulted and correct
    islands appear in equal numbers: the known link between high supersaturation and stacking disorder.
* **Polytypes** (`micro/polytype.js`): 2H, 3C, 4H, 6H and 15R built from their stacking letters with room-temperature a and c.
  The tilted in-bilayer bonds join different letters and the 1.89 Å bond along c joins the same letter. h/k sites follow
  the Jagodzinski rule (4H 50 %, 6H 33 %, 15R 40 % hexagonal).

---

## Validation and open-data checks

| check | result | where |
|---|---|---|
| View factors, coaxial disks vs analytic | 0.2725 vs 0.2711, 0.6728 vs 0.6721, no lost rays | `tests/test_radiation.py` |
| Radiation convergence, 24 → 768 rays | seed T ± 0.2 K, power ± 2 W | `scripts/leoben_benchmark.py --rays` |
| Python ↔ browser engines | steady state and a 9 h transient (boule, facet history, margins, edge S) agree to ~1e-9 | `tests/test_reactor_studio.py` |
| Atom budgets | Si and C balance close (source = crystal + walls + leak) | `tests/test_reactor.py` |
| Seed a_Si vs ΔT (Ramadan et al. 2026, Fig. 7a) | 0.31 → 0.51 vs 0.27 → 0.46 for ΔT 20 → 100 K, same slope | `tests/test_leoben_benchmark.py` |
| Equilibrium p_Si over SiC at 2500 K (Lilov, via arXiv:1103.3552) | ours 126 Pa vs 187 Pa (1.4 Torr); both rise ×2.6 per 100 K | `scripts/leoben_benchmark.py` |
| Growth rate | generic furnace 0.34 mm/h at 3 Torr. Open reports: 0.34–0.38 mm/h at 20 mbar (Arzig et al., 75 mm); 0.1–0.3 mm/h at 5–20 mbar; 0.2–2.5 mm/h at 2–50 Torr (US 6,780,243) | studio run |
| Facet position | off-centre on the up-step side for 4° seeds; centred for on-axis C-face (Kwansei, PMC8621953) | `tests/test_nucleation_map.py` |
| Facet step height | spiral arms 0.5 nm; AFM shows 0.5 nm half-unit-cell trains on C-facets (Kwansei) | Morphology window |
| Front slope at the facet rim | model max 12°; CT shows ~10° at the rim rising to ~20° (Arzig et al., arXiv:1912.06506) | Boule window |
| Where inclusions start | model margin peaks at start-up and on the facet. Reports: foreign polytypes nucleate early and on facets (US 8,410,488); inclusions at the facet-to-flank transition where steps pile up (Wellmann group, MSF 1062) | Boule/HUD |
| Facet N enrichment | 20–50 % more N, darker core (patent literature, Dudley group) | Boule appearance |
| TSD density | 1 × 10³ cm⁻² used for the facet spiral supply (Arzig et al. Table 1) | `process.tsd_density_cm2` |

## What is calibrated, what is assumed

Each parameter in `data/parameter_registry.yaml` carries a source and a status.

* **Calibrated.** On the 144 mm private furnace, coil efficiency and felt ageing are fitted to a furnace log: power and
  pyrometer. The edge guardrail's f γ³ is calibrated to Yang et al. 2022, under their assumptions.
* **Literature priors that dominate the uncertainty.**
  - Edge energy 0.6 eV: the 2D barrier goes as β².
  - Adatom diffusion length 20 nm: sets σ₁ and with it the facet size.
  - Condensation coefficient 0.1 and wall sticking 0.02.
  - Emissivities.
  - Diffusivity model: Chapman–Enskog vs Kaldis differ by 1.7–2.4×. At 2 Torr, together with Stefan flow, this makes
    the absolute growth rate uncertain by about 2–3×.
* **What would pin them.** These are cheap observations on boules you already have:
  - one measured boule thickness (centre and edge) for a logged run;
  - the facet diameter and its offset from the centre;
  - the step height and spacing on the facet by AFM;
  - where any inclusions sit.

## Repository map

```text
src/sic_pvt/reactor/          furnace model: dxf, regions, induction, thermal, radiation (S2S), transport, nucleation_map,
                              pipeline (run_case), benchmarks, server, CLI
src/sic_pvt/surface_kinetics  BCF + CNT per polytype (TSK step free energy)
src/sic_pvt/kmc/              numba SOS vicinal KMC (reference backend)
src/sic_pvt/…                 wafer model, CFD coupling, thermodynamics, edge nucleation, recipe tools
studio/src/engine/            browser engine (line-for-line ports, parity-tested)
studio/src/micro/             steps.js, kmc.js (4H lattice), island.js (registries), polytype.js
studio/src/                   app.js, play.js, views.js (Boule/Morphology/Atoms), scene3d.js, index.html
studio/dist/                  SiC_Growth_Studio.html (single file, public example furnaces only)
furnaces/examples/            generic 150 mm, COMSOL-demo 60 mm;  furnaces/private/ (git-ignored)
scripts/                      build_studio.py, make_readme_figures.py, leoben_benchmark.py, …
docs/                         reactor_and_studio.md (details, checks), reaxff_workflow.md, physics notes
tests/                        unit, regression and parity tests
```

The ReaxFF and DFT calibration workflow, and the KMC validation gates, are in [docs/reaxff_workflow.md](docs/reaxff_workflow.md).

## References

* Ramadan, Taucher, Hammer, Romaner, *J. Cryst. Growth* 693 (2026) 128724, [doi:10.1016/j.jcrysgro.2026.128724](https://doi.org/10.1016/j.jcrysgro.2026.128724). Cross-checks above.
* Vallejos-Burgos, Yost, Abrahamson, *J. Cryst. Growth* 694 (2026) 128763. Source thermodynamics.
* Yang et al., *J. Cryst. Growth* 585 (2022) 126591. Seed-edge nucleation.
* Arzig, Salamon, Hsiao, Uhlmann, Wellmann, [arXiv:1912.06506](https://arxiv.org/abs/1912.06506). Interface shape, facet, dislocation densities.
* Undulated step structure on the (000-1) facet of PVT 4H-SiC, *Materials* 14 (2021) 6816, [PMC8621953](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8621953/).
* Influence of gas-phase composition on step bunching and polytype switches, [MSF 1062, 89](https://www.scientific.net/MSF.1062.89.pdf).
* Burton, Cabrera, Frank (1951). Spiral spacing 19 r*, σ₁. Brice (1970), Voronkov. Facet lag.
* Krzyżewski & Załuska-Kotur, *PRB* (2014). 4H lattice KMC scheme. Kaldis & Piechotka (1994). Diffusivity.
* More in [REFERENCES.md](REFERENCES.md).

All internal units are SI unless a field says otherwise.
