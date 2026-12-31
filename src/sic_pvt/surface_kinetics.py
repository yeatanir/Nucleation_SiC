"""Supersaturation-based surface kinetics for the startup nucleation model.

This module replaces the flux-power-law hazard (``rate ∝ (F L²/8D)^2``) with a
chain that is driven by the local chemical-potential difference, as nucleation
theory requires:

1. Vapour supersaturation at the seed, ``σ_v = S_eff − 1``, from one of
   a. local partial pressures at the seed (CFD export or the reactor model):
      Fissel/Shiramomo carbon-carrier ``S_eff``;
   b. the net carbon deposition flux (CFD fluxes only), by inverting the
      Hertz–Knudsen condensation law at the local seed temperature;
   c. a transport-limited closure between source and seed (reduced recipe
      model without CFD).
2. Adatom supersaturation across a terrace, ``σ_s(x)``, from the steady BCF
   equation with desorption (diffusion length ``x_s``) and finite, possibly
   asymmetric, step kinetic coefficients (kinetic lengths ``d± = D_s/k±``;
   an Ehrlich–Schwoebel barrier makes ``d−`` large).
3. Classical 2D nucleation of a disk-shaped bilayer island on the terrace,
   with Zeldovich factor and diffusion-limited attachment, evaluated at each
   point of the terrace and averaged. A polytype-mismatched island pays an
   interface/stacking excess ``Δσ_α`` per unit area (Markov–Kaischew form).

Limits that the tests check: with no desorption (``x_s → ∞``) and perfect
sinks, ``σ_s,max → σ_v · L²/(8 x_s²)`` reproduces the old ``F L²/8D`` scaling
(now multiplied by the supersaturation and the correct temperature
dependence); for ``L ≫ x_s`` the terrace centre sees the full vapour
supersaturation.

All energies are in SI units (J) unless the name says eV.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from sic_pvt.constants import K_B_EV
R_GAS = 8.314462618  # J mol⁻¹ K⁻¹

K_B_J = 1.380649e-23
EV_J = 1.602176634e-19
N_A = 6.02214076e23

MOLAR_MASS_KG_MOL = {"Si": 28.0855e-3, "Si2C": 68.182e-3, "SiC2": 52.107e-3}
CARBON_ATOMS = {"Si": 0, "Si2C": 1, "SiC2": 2}


@dataclass(frozen=True)
class SurfaceKineticsParameters:
    """Surface parameters for one face/temperature window.

    Defaults are *priors*, not calibrations: see ``data/parameter_registry.yaml``
    (section ``surface_kinetics_sigma_model``) for status and sources. The
    parameters that matter most for absolute hazard are ``edge_energy_eV``
    (sets the 2D barrier, enters squared) and ``diffusion_length_ref_m``.
    """

    lattice_a_m: float = 3.073e-10
    attempt_frequency_hz: float = 1.0e13
    hop_barrier_eV: float = 0.96                 # C-face Si adatom prior (arXiv:1109.6916)
    diffusion_length_ref_m: float = 20.0e-9      # x_s at reference_temperature_k (assumed; sweep)
    diffusion_length_activation_eV: float = 0.0  # (E_des − E_hop)/2; x_s ∝ exp(+E/kT)
    reference_temperature_k: float = 2319.15
    kinetic_length_ascending_m: float = 0.0      # d+ = D_s/k+ for attachment from the lower terrace (0 = perfect sink)
    kinetic_length_descending_m: float = 0.0     # d− for attachment from the upper terrace; np.inf = full ES barrier
    adatom_equilibrium_coverage: float = 1.0e-3  # θ_eq, adatoms per site at equilibrium (assumed; prefactor only)
    edge_energy_eV: float = 0.60                 # bare edge energy per site (β₀·a); ≤0.3 eV gives a thermally rough (0001) surface in the KMC at 2300 K
    condensation_coefficient: float = 1.0        # α in Hertz–Knudsen inversion of CFD fluxes
    edge_free_energy_model: str = "tsk"          # "tsk": terrace-step-kink entropy correction; "bare": β·a = edge_energy_eV
    kink_energy_fraction: float = 0.5            # kink energy / edge energy (0.5 for a close-packed step, triangular lattice)
    polytype_excess_j_m2: dict = field(default_factory=lambda: {"4H": 0.0, "6H": 0.0092, "3C": 0.0147})
    barrier_shift_eV: dict = field(default_factory=dict)   # optional extra per-polytype barrier shifts (Ce, N hooks)

    @property
    def omega_2d_m2(self) -> float:
        """Area per SiC unit in a (0001) bilayer island, a²·√3/2."""
        return self.lattice_a_m**2 * np.sqrt(3.0) / 2.0

    @property
    def step_free_energy_j_m(self) -> float:
        """Bare (T = 0) step energy per length, β₀ = E_edge/a."""
        return self.edge_energy_eV * EV_J / self.lattice_a_m

    def step_free_energy_at(self, temperature_k):
        """Step free energy per length at temperature T.

        "tsk": β(T)·a = E_edge − kT·ln coth(E_kink/2kT), the terrace–step–kink result for a step whose
        thermal kinks cost E_kink each (E_kink = kink_energy_fraction·E_edge). At 2300 K and E_edge = 0.5 eV
        this lowers β by ~25 %, which the solid-on-solid KMC reproduces; using the bare value underestimates
        2D nucleation by one to two orders of magnitude at small critical sizes.
        """
        t = np.asarray(temperature_k, dtype=float)
        if self.edge_free_energy_model == "bare":
            return np.full_like(t, self.step_free_energy_j_m, dtype=float)
        kT_eV = K_B_EV * t
        e_k = self.kink_energy_fraction * self.edge_energy_eV
        beta_a = self.edge_energy_eV - kT_eV * np.log(1.0 / np.tanh(e_k / (2.0 * kT_eV)))
        return np.maximum(beta_a, 1.0e-3 * self.edge_energy_eV) * EV_J / self.lattice_a_m

    def diffusion_length_m(self, temperature_k):
        t = np.asarray(temperature_k, dtype=float)
        return self.diffusion_length_ref_m * np.exp(
            self.diffusion_length_activation_eV / K_B_EV * (1.0 / t - 1.0 / self.reference_temperature_k)
        )

    def hop_rate_hz(self, temperature_k):
        return self.attempt_frequency_hz * np.exp(-self.hop_barrier_eV / (K_B_EV * np.asarray(temperature_k, dtype=float)))

    def surface_diffusivity_m2_s(self, temperature_k):
        """Hexagonal lattice in 2D: D = z Γ a²/(2d) = 1.5 Γ a², with Γ the hop rate to each of the z = 6 neighbours."""
        return self.lattice_a_m**2 * self.hop_rate_hz(temperature_k) * 6.0 / 4.0


# --------------------------------------------------------------------------- vapour supersaturation
def hertz_knudsen_carbon_scale(temperature_k, equilibrium_pressure_pa: dict, condensation_coefficient: float = 1.0):
    """One-way carbon flux at equilibrium, Σ n_C,i α p_i,eq /√(2π M_i R T)  [mol C m⁻² s⁻¹]."""
    t = np.asarray(temperature_k, dtype=float)
    total = 0.0
    for species, n_c in CARBON_ATOMS.items():
        if n_c == 0 or species not in equilibrium_pressure_pa:
            continue
        p = np.asarray(equilibrium_pressure_pa[species], dtype=float)
        total = total + n_c * p / np.sqrt(2.0 * np.pi * MOLAR_MASS_KG_MOL[species] * R_GAS * t)
    return condensation_coefficient * total


def supersaturation_from_net_carbon_flux(net_carbon_flux_mol_m2_s, temperature_k, source, condensation_coefficient: float = 1.0):
    """σ_v from the CFD net deposition flux of carbon, assuming the near-surface carbon carriers are
    uniformly supersaturated (p_i = S·p_i,eq): J_C,net = α Σ n_C,i (S−1) p_i,eq/√(2πM_iRT).

    Negative flux (net etching) gives negative σ_v.
    """
    p_eq = source.partial_pressure_pa(temperature_k)
    scale = hertz_knudsen_carbon_scale(temperature_k, p_eq, condensation_coefficient)
    return np.asarray(net_carbon_flux_mol_m2_s, dtype=float) / scale


def supersaturation_from_partial_pressures(local_partial_pressure_pa: dict, temperature_k, source):
    """σ_v = S_eff − 1 with the Fissel/Shiramomo carbon-carrier definition."""
    return source.effective_supersaturation(local_partial_pressure_pa, temperature_k) - 1.0


def chapman_enskog_diffusivity_m2_s(temperature_k, pressure_pa, *, m1=52.107e-3, m2=39.948e-3,
                                    sigma1_A=4.2, sigma2_A=3.542, eps1_K=300.0, eps2_K=93.3):
    """Binary diffusivity (default SiC2 in Ar), Chapman–Enskog with the Neufeld collision integral.

    SiC2 Lennard-Jones parameters are estimates (registry status: assumed); replace with the
    values used by the CFD when available.
    """
    t = np.asarray(temperature_k, dtype=float)
    sig = 0.5 * (sigma1_A + sigma2_A)
    ts = t / np.sqrt(eps1_K * eps2_K)
    omega = 1.06036 / ts**0.15610 + 0.19300 / np.exp(0.47635 * ts) + 1.03587 / np.exp(1.52996 * ts) + 1.76474 / np.exp(3.89411 * ts)
    d_cm2 = 0.0018583 * t**1.5 * np.sqrt(1.0 / (m1 * 1e3) + 1.0 / (m2 * 1e3)) / ((np.asarray(pressure_pa) / 101325.0) * sig**2 * omega)
    return d_cm2 * 1.0e-4


def transport_limited_supersaturation(source, source_temperature_k, seed_temperature_k, pressure_pa, gap_length_m,
                                      condensation_coefficient: float = 1.0, diffusivity_m2_s=None):
    """σ_v at the seed from a series resistance: gas diffusion across the gap, then Hertz–Knudsen at the surface.

    J = k_d (p_src − p_s) = k_s (p_s − p_eq) ⇒ σ_v = (S_src − 1) · k_d/(k_d + k_s),
    with S_src the carbon-carrier pressure ratio between source and seed, k_d = D/(R T L_gap) and
    k_s = α/√(2π M R T) for SiC2 (the dominant carbon carrier). This is a reduced closure for runs
    without CFD; it ignores Stefan flow and radial transport, so prefer CFD pressures when available.
    """
    t_seed = np.asarray(seed_temperature_k, dtype=float)
    t_mean = 0.5 * (t_seed + float(source_temperature_k))
    s_src = source.carbon_supersaturation(source_temperature_k, t_seed)
    d = chapman_enskog_diffusivity_m2_s(t_mean, pressure_pa) if diffusivity_m2_s is None else np.asarray(diffusivity_m2_s)
    k_d = d / (R_GAS * t_mean * gap_length_m)
    k_s = condensation_coefficient / np.sqrt(2.0 * np.pi * MOLAR_MASS_KG_MOL["SiC2"] * R_GAS * t_seed)
    return (s_src - 1.0) * k_d / (k_d + k_s)


# --------------------------------------------------------------------------- BCF terrace profile
def _bcf_coefficients(terrace_width_m, xs_m, d_asc_m, d_desc_m):
    """Solve for A, B in s(x) = σ_v [1 + a cosh(x/x_s) + b sinh(x/x_s)] on 0 ≤ x ≤ L.

    x = 0 is the descending edge of this terrace (adatoms leave downward, kinetic length d−);
    x = L is the ascending step (adatoms attach from below, kinetic length d+).
    Boundary conditions: D n'(0) = k−(n−n_eq), −D n'(L) = k+(n−n_eq).
    Returned a, b are normalised by σ_v so that the solution is linear in σ_v.
    """
    L = np.asarray(terrace_width_m, dtype=float)
    xs = np.asarray(xs_m, dtype=float)
    lam = np.minimum(L / xs, 60.0)
    c, s = np.cosh(lam), np.sinh(lam)
    dm = np.asarray(d_desc_m, dtype=float) / xs
    dp = np.asarray(d_asc_m, dtype=float) / xs
    # eq1 (x=0):  dm*b − a = 1            ; reflecting (dm=inf) ⇒ b = 0
    # eq2 (x=L): −dp(a s + b c) − (a c + b s) = 1 ; reflecting (dp=inf) ⇒ a s + b c = 0
    inf_m, inf_p = np.isinf(dm), np.isinf(dp)
    dm_f, dp_f = np.where(inf_m, 0.0, dm), np.where(inf_p, 0.0, dp)
    a11, a12, r1 = np.where(inf_m, 0.0, -1.0), np.where(inf_m, 1.0, dm_f), np.where(inf_m, 0.0, 1.0)
    a21 = np.where(inf_p, s, -dp_f * s - c)
    a22 = np.where(inf_p, c, -dp_f * c - s)
    r2 = np.where(inf_p, 0.0, 1.0)
    det = a11 * a22 - a12 * a21
    a = (r1 * a22 - a12 * r2) / det
    b = (a11 * r2 - a21 * r1) / det
    return a, b, lam


def terrace_supersaturation_profile(vapour_supersaturation, terrace_width_m, diffusion_length_m,
                                    kinetic_length_ascending_m=0.0, kinetic_length_descending_m=0.0, n_points: int = 41):
    """σ_s(x) on n_points across each terrace. Returns (x/L grid, σ_s with trailing axis n_points)."""
    sig = np.asarray(vapour_supersaturation, dtype=float)
    a, b, lam = _bcf_coefficients(terrace_width_m, diffusion_length_m, kinetic_length_ascending_m, kinetic_length_descending_m)
    u = np.linspace(0.0, 1.0, n_points)
    xu = np.asarray(lam)[..., None] * u
    prof = 1.0 + np.asarray(a)[..., None] * np.cosh(xu) + np.asarray(b)[..., None] * np.sinh(xu)
    return u, sig[..., None] * prof


def max_terrace_supersaturation(vapour_supersaturation, terrace_width_m, diffusion_length_m,
                                kinetic_length_ascending_m=0.0, kinetic_length_descending_m=0.0):
    """σ_s,max (analytic maximum of the BCF profile, clipped to the terrace)."""
    sig = np.asarray(vapour_supersaturation, dtype=float)
    a, b, lam = _bcf_coefficients(terrace_width_m, diffusion_length_m, kinetic_length_ascending_m, kinetic_length_descending_m)
    # d/dx [a cosh + b sinh] = 0 ⇒ tanh(ξ) = −b/a
    with np.errstate(invalid="ignore", divide="ignore"):
        ratio = np.clip(-b / a, -0.999999999, 0.999999999)
        xi = np.clip(np.arctanh(ratio), 0.0, lam)
    f = lambda z: 1.0 + a * np.cosh(z) + b * np.sinh(z)
    best = np.maximum(np.maximum(f(np.zeros_like(lam)), f(lam)), f(xi))
    return sig * best


def capture_efficiency(terrace_width_m, diffusion_length_m, kinetic_length_ascending_m=0.0, kinetic_length_descending_m=0.0):
    """Fraction of adsorbed (net) adatoms that reach a step before desorbing: ⟨1 − σ_s/σ_v⟩ over the terrace.

    Perfect sinks, symmetric: η = (2x_s/L) tanh(L/2x_s).
    """
    _u, prof = terrace_supersaturation_profile(1.0, terrace_width_m, diffusion_length_m,
                                               kinetic_length_ascending_m, kinetic_length_descending_m, n_points=201)
    return 1.0 - np.trapezoid(prof, dx=1.0 / 200.0, axis=-1)


# --------------------------------------------------------------------------- 2D nucleation
def nucleation_rate_m2_s(adatom_supersaturation, temperature_k, params: SurfaceKineticsParameters, polytype: str = "4H"):
    """Classical 2D nucleation rate of a bilayer disk island  [nuclei m⁻² s⁻¹].

    Δμ = kT ln(1+σ_s) − Ω₂·Δσ_α,   ΔG* = π β² Ω₂/Δμ,   N* = π β² Ω₂/Δμ²,   r* = β Ω₂/Δμ
    Z  = Δμ^{3/2} / (2π β √(Ω₂ kT))           (Zeldovich factor, 2D disk)
    ω* = (2π r*/a) Γ_hop θ                       (diffusion-limited attachment to the critical rim)
    J  = n₁ ω* Z exp(−ΔG*/kT),   n₁ = θ/Ω₂,  θ = θ_eq (1+σ_s)

    When N* < 1 the island is barrierless; the rate is then capped at the dimer encounter rate n₁ ω.
    """
    sig = np.asarray(adatom_supersaturation, dtype=float)
    t = np.asarray(temperature_k, dtype=float)
    kT = K_B_J * t
    om = params.omega_2d_m2
    beta = params.step_free_energy_at(t)
    excess = float(params.polytype_excess_j_m2.get(polytype, 0.0))
    shift = float(params.barrier_shift_eV.get(polytype, 0.0)) * EV_J
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        dmu = kT * np.log1p(np.maximum(sig, -0.999999)) - om * excess
        theta = params.adatom_equilibrium_coverage * (1.0 + np.maximum(sig, 0.0))
        n1 = theta / om
        gamma = params.hop_rate_hz(t)
        good = dmu > 0.0
        dmu_s = np.where(good, dmu, 1.0)
        dg = np.pi * beta**2 * om / dmu_s + shift
        n_star = np.pi * beta**2 * om / dmu_s**2
        r_star = beta * om / dmu_s
        z = dmu_s**1.5 / (2.0 * np.pi * beta * np.sqrt(om * kT))
        omega_att = 2.0 * np.pi * r_star / params.lattice_a_m * gamma * theta
        rate = n1 * omega_att * z * np.exp(-dg / kT)
        cap = n1 * 6.0 * gamma * theta
        rate = np.where(n_star < 1.0, cap, np.minimum(rate, cap))
    return np.where(good, rate, 0.0)


def critical_nucleus(adatom_supersaturation, temperature_k, params: SurfaceKineticsParameters, polytype: str = "4H"):
    """(N*, ΔG*/kT) for reporting."""
    sig = np.asarray(adatom_supersaturation, dtype=float)
    kT = K_B_J * np.asarray(temperature_k, dtype=float)
    om, beta = params.omega_2d_m2, params.step_free_energy_at(temperature_k)
    dmu = kT * np.log1p(np.maximum(sig, -0.999999)) - om * float(params.polytype_excess_j_m2.get(polytype, 0.0))
    with np.errstate(divide="ignore", invalid="ignore"):
        n_star = np.where(dmu > 0, np.pi * beta**2 * om / dmu**2, np.inf)
        dg_kt = np.where(dmu > 0, np.pi * beta**2 * om / dmu / kT, np.inf)
    return n_star, dg_kt


@dataclass(frozen=True)
class LocalKinetics:
    vapour_supersaturation: np.ndarray
    max_terrace_supersaturation: np.ndarray
    capture_efficiency: np.ndarray
    diffusion_length_m: np.ndarray
    nucleation_rate_m2_s: dict
    critical_nucleus_size: np.ndarray
    barrier_kT: np.ndarray


def local_kinetics(vapour_supersaturation, temperature_k, terrace_width_m, params: SurfaceKineticsParameters,
                   polytypes=("4H", "6H", "3C"), n_points: int = 41, rate_multiplier=1.0) -> LocalKinetics:
    """Terrace-averaged 2D nucleation rates per polytype for arrays of (σ_v, T, L).

    The rate is averaged over the BCF σ_s(x) profile, because nucleation is dominated by the
    terrace centre where σ_s peaks; averaging (not just the peak) keeps the result consistent
    with a full-terrace KMC count.
    """
    sig = np.asarray(vapour_supersaturation, dtype=float)
    t = np.broadcast_to(np.asarray(temperature_k, dtype=float), sig.shape)
    L = np.broadcast_to(np.asarray(terrace_width_m, dtype=float), sig.shape)
    xs = params.diffusion_length_m(t)
    _u, prof = terrace_supersaturation_profile(sig, L, xs, params.kinetic_length_ascending_m,
                                               params.kinetic_length_descending_m, n_points)
    rates = {}
    for alpha in polytypes:
        r = nucleation_rate_m2_s(prof, t[..., None], params, alpha)
        rates[alpha] = np.trapezoid(r, dx=1.0 / (n_points - 1), axis=-1) * rate_multiplier
    smax = max_terrace_supersaturation(sig, L, xs, params.kinetic_length_ascending_m, params.kinetic_length_descending_m)
    n_star, dg = critical_nucleus(smax, t, params, "4H")
    eta = capture_efficiency(L, xs, params.kinetic_length_ascending_m, params.kinetic_length_descending_m)
    return LocalKinetics(sig, smax, eta, xs, rates, n_star, dg)


def surface_kinetics_from_config(section: dict | None) -> SurfaceKineticsParameters | None:
    """Build parameters from a YAML ``kinetics:`` section; returns None when absent."""
    if not section:
        return None
    base = SurfaceKineticsParameters()
    kw = {}
    simple = {
        "lattice_a_nm": ("lattice_a_m", 1e-9), "attempt_frequency_hz": ("attempt_frequency_hz", 1.0),
        "hop_barrier_eV": ("hop_barrier_eV", 1.0), "diffusion_length_nm": ("diffusion_length_ref_m", 1e-9),
        "diffusion_length_activation_eV": ("diffusion_length_activation_eV", 1.0),
        "kinetic_length_ascending_nm": ("kinetic_length_ascending_m", 1e-9),
        "kinetic_length_descending_nm": ("kinetic_length_descending_m", 1e-9),
        "adatom_equilibrium_coverage": ("adatom_equilibrium_coverage", 1.0), "edge_energy_eV": ("edge_energy_eV", 1.0),
        "condensation_coefficient": ("condensation_coefficient", 1.0),
        "kink_energy_fraction": ("kink_energy_fraction", 1.0),
    }
    for key, (attr, scale) in simple.items():
        if key in section:
            v = section[key]
            kw[attr] = np.inf if isinstance(v, str) and v.lower() in ("inf", "reflecting") else float(v) * scale
    if "edge_free_energy_model" in section:
        kw["edge_free_energy_model"] = str(section["edge_free_energy_model"])
    if "reference_temperature_C" in section:
        kw["reference_temperature_k"] = float(section["reference_temperature_C"]) + 273.15
    if "polytype_excess_J_m2" in section:
        kw["polytype_excess_j_m2"] = {k: float(v) for k, v in section["polytype_excess_J_m2"].items()}
    if "barrier_shift_eV" in section:
        kw["barrier_shift_eV"] = {k: float(v) for k, v in section["barrier_shift_eV"].items()}
    return SurfaceKineticsParameters(**{**base.__dict__, **kw})
