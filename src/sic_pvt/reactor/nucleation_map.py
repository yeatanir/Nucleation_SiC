"""Wafer-resolved 2D-nucleation risk: local vicinal angle, facet, polytype hazard map, seed-edge guardrail.

Why a map and not one terrace width
-----------------------------------
A 4°-off-cut seed only has uniform 3.6 nm terraces while the front is flat. Once the front becomes convex, the
local surface tilts by the front slope s = dh/dr (h = grown thickness). The basal planes then make the angle

    tan θ_loc(r, φ) = | tan θ₀ x̂ − s(r) r̂ | = √[(tan θ₀ − s cos φ)² + (s sin φ)²]

with the local surface. φ is measured from the off-cut direction. Where the slope cancels the off-cut
(φ = π, |s| = tan θ₀) the surface is singular (0001): a **facet**. Steps there do not come from the off-cut;
they come from spirals at threading screw dislocations. A spiral's step spacing is set by the critical radius
(Burton-Cabrera-Frank): λ_sp = 19 r*, with r* = β Ω₂/Δμ. The local terrace width is therefore

    L(r, φ) = min( h_BL / tan θ_loc , λ_sp )        (h_BL = 0.2513 nm, one Si-C bilayer)

The facet is not just the tangent point: a singular (0001) face needs extra supersaturation to grow, so
it lags behind the dome by δ and is the flat cut of the dome at that depth (the Brice/Voronkov facet model,
written for vapour growth):

    σ_f = √(σ_v σ₁),   σ₁ = 19 β Ω₂ / (2 x_s kT)       (BCF spiral, R ∝ σ²/σ₁, matched to step flow, R ∝ σ)
    δ   = (σ_f − σ_v) / (dσ/dT · G_T)                 (G_T: axial temperature gradient at the front)
    facet = { h_c ≥ max h_c − δ },   h_c = h(r) − tan θ₀ · r cos φ   (height along [000-1])

On the flanks L ≈ 3.6 nm and adatoms reach a step long before they meet each other. On the facet L ≈ 10²
nm, the adatom supersaturation at the terrace centre approaches the vapour value, and 2D islands nucleate.
Their stacking can be foreign (6H/3C). This is where real boules show polytype inclusions (facet,
facet-to-flank transition) and the "facet effect" (≈ 20–50 % more N, a darker core in N-doped crystals).
If a facet holds fewer than one TSD (area × ρ_TSD < 1) there is no spiral: λ is set by the facet size and
growth there proceeds by 2D nucleation alone.

Seed-edge guardrail (Yang et al. 2022, separate from terrace nucleation)
------------------------------------------------------------------------
Heterogeneous 3D nucleation of SiC on the graphite around the seed edge (holder, guide) follows classical
nucleation theory:

    ΔG* = f · 16π γ³ Ω² / [3 (kT ln S)²],     J = J₀ exp(−ΔG*/kT)

with S = 1 + σ_w the wall supersaturation relative to SiC + C at the wall temperature. Yang et al. report an
onset S* ≈ 1.43 at the preferred seed-edge/crucible corner under their interfacial-energy assumptions. We
reproduce that onset by calibrating the lumped f γ³ so that J(S*, 2700 K) = 1 nucleus m⁻² h⁻¹ with
J₀ = 1e30 m⁻² s⁻¹. This gives γ_eff ≈ 0.42 J/m². The parameter is labelled "calibrated to the paper" in the
registry, and the 1.43–1.50 window is *not* a universal limit.
"""
from __future__ import annotations

import math

import numpy as np

from ..surface_kinetics import SurfaceKineticsParameters, local_kinetics

BILAYER_M = 1.0053e-9 / 4          # 4H: c/4
K_B_J = 1.380649e-23
SIC_MOLECULAR_VOLUME_M3 = 40.0962e-3 / 3210.0 / 6.02214076e23
EDGE_J0 = 1e30                      # m⁻² s⁻¹, heterogeneous prefactor (assumed)
EDGE_ONSET_S, EDGE_ONSET_T, EDGE_ONSET_J = 1.43, 2700.0, 1.0 / 3600.0


def _edge_fgamma3():
    """f·γ³ (J³/m⁶) such that J(S*, T*) = J_onset (Yang 2022 onset reproduced under our prefactor)."""
    kT = K_B_J * EDGE_ONSET_T
    n = math.log(EDGE_J0 / EDGE_ONSET_J)
    return n * 3.0 * kT ** 3 * math.log(EDGE_ONSET_S) ** 2 / (16.0 * math.pi * SIC_MOLECULAR_VOLUME_M3 ** 2)


EDGE_FGAMMA3 = _edge_fgamma3()


def edge_rate_m2_s(S, T):
    """Yang-type heterogeneous nucleation rate on graphite (m⁻² s⁻¹); 0 for S ≤ 1."""
    S = np.asarray(S, float)
    T = np.asarray(T, float)
    kT = K_B_J * T
    lnS = np.log(np.maximum(S, 1.0 + 1e-12))
    dg = 16.0 * math.pi * EDGE_FGAMMA3 * SIC_MOLECULAR_VOLUME_M3 ** 2 / (3.0 * kT ** 2 * lnS ** 2)
    return np.where(S > 1.0, EDGE_J0 * np.exp(-np.minimum(dg / kT, 700.0)), 0.0)


def phi_grid(n_phi: int = 36) -> np.ndarray:
    return (np.arange(n_phi) + 0.5) * 2.0 * math.pi / n_phi


def front_slope(r_mm, h_mm) -> np.ndarray:
    """dh/dr of the grown-thickness profile at the face radii (central differences, one-sided at the ends)."""
    r = np.asarray(r_mm, float)
    h = np.asarray(h_mm, float)
    if len(r) < 2:
        return np.zeros_like(r)
    ru, inv = np.unique(r, return_inverse=True)        # faces can share a radius (stepped front): average them
    if len(ru) < 2:
        return np.zeros_like(r)
    hu = np.bincount(inv, weights=h) / np.bincount(inv)
    return np.gradient(hu, ru)[inv]


def spiral_spacing_m(sigma_v, T, kin: SurfaceKineticsParameters):
    """λ_sp = 19 r*, r* = β(T) Ω₂ / [kT ln(1+σ)] (BCF single spiral); ∞ where σ ≤ 0."""
    sig = np.asarray(sigma_v, float)
    T = np.asarray(T, float)
    dmu = K_B_J * T * np.log1p(np.maximum(sig, -0.999999))
    beta = kin.step_free_energy_at(T)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(dmu > 0, 19.0 * beta * kin.omega_2d_m2 / dmu, np.inf)


def bcf_sigma1(T, kin: SurfaceKineticsParameters):
    """BCF characteristic supersaturation σ₁ = 19 β Ω₂ / (2 x_s kT): below σ₁ a spiral grows ∝ σ², above ∝ σ."""
    T = np.asarray(T, float)
    return 19.0 * kin.step_free_energy_at(T) * kin.omega_2d_m2 / (2.0 * kin.diffusion_length_m(T) * K_B_J * T)


def facet_supersaturation(sigma_v, T, kin):
    """σ_f the facet needs to keep pace with the vicinal flank: spiral R ∝ σ²/σ₁ vs step flow R ∝ σ → σ_f = √(σ_v σ₁)."""
    sig = np.maximum(np.asarray(sigma_v, float), 0.0)
    s1 = bcf_sigma1(T, kin)
    return np.where(sig < s1, np.sqrt(sig * s1), sig)


def onset_sigma(T, L, kin, target_rate_m2_s, polytype="4H"):
    """Vapour σ at which the terrace-averaged 2D rate reaches target (bisection in log σ); inf if beyond σ = 30."""
    def rate(sv):
        return float(local_kinetics(np.array([sv]), np.array([T]), np.array([L]), kin, polytypes=(polytype,), n_points=21)
                     .nucleation_rate_m2_s[polytype][0])
    lo, hi = -3.0, 1.5
    if rate(10 ** hi) < target_rate_m2_s:
        return float("inf")
    for _ in range(50):
        m = 0.5 * (lo + hi)
        if rate(10 ** m) >= target_rate_m2_s:
            hi = m
        else:
            lo = m
    return 10 ** hi


def terrace_map(r_mm, h_mm, sigma_v, T, offcut_deg, kin, n_phi=36, tsd_density_cm2=1e3, seed_radius_mm=None,
                grad_T_K_mm=2.0, dsigma_dT=0.01):
    """Facet, local supersaturation and terrace width on the (r, φ) grid.

    h_c(r, φ) = h(r) − tan θ₀ · r cos φ is the height along [000-1]. The facet is the (0001) cut of the dome within
    δ of its most advanced point: h_c ≥ max h_c − δ, δ = Δσ_f / (dσ/dT · G_T). The facet sees σ_f, and its
    terraces are spiral-spaced (λ_sp at σ_f); the flanks see σ_v with terraces h_BL / tan θ_loc."""
    r = np.asarray(r_mm, float)
    sig = np.maximum(np.asarray(sigma_v, float), 0.0)
    Ts = np.asarray(T, float)
    s = front_slope(r, h_mm)
    t0 = math.tan(math.radians(offcut_deg))
    ph = phi_grid(n_phi)
    cph, sph = np.cos(ph)[None, :], np.sin(ph)[None, :]
    tl = np.sqrt((t0 - s[:, None] * cph) ** 2 + (s[:, None] * sph) ** 2)
    hc = np.asarray(h_mm, float)[:, None] - t0 * r[:, None] * cph
    sf = facet_supersaturation(sig, Ts, kin)
    dsf = float(sf[0] - sig[0]) if len(sig) and sig[0] > 1e-4 else 0.0     # facet lag from the centre; none when not growing
    delta_mm = dsf / max(dsigma_dT * max(grad_T_K_mm, 1e-3), 1e-9) if dsf > 0 else 0.0
    facet = hc >= hc.max() - delta_mm if (delta_mm > 0 and np.ptp(hc) > 0) else np.zeros_like(hc, bool)
    R = seed_radius_mm if seed_radius_mm is not None else (r[-1] + 0.5 * (r[-1] - r[-2]) if len(r) > 1 else 1.0)
    edges = np.concatenate([[0.0], 0.5 * (r[1:] + r[:-1]), [R]]) * 1e-3
    dA = (np.pi * (edges[1:] ** 2 - edges[:-1] ** 2) / n_phi)[:, None] * np.ones((1, n_phi))
    a_facet = float(dA[facet].sum())
    n_tsd = a_facet * tsd_density_cm2 * 1e4
    sig_map = np.where(facet, sf[:, None], sig[:, None])
    lam = spiral_spacing_m(sf, Ts, kin)[:, None] * np.ones((1, n_phi))
    with np.errstate(divide="ignore"):
        Lv = np.where(tl > 0, BILAYER_M / tl, np.inf)
    L = np.where(facet, lam, Lv)
    if 0.0 < n_tsd < 1.0:              # facet without a spiral: terraces as wide as the facet
        L = np.where(facet, math.sqrt(a_facet / math.pi), L)
    L = np.minimum(L, 1e-3)
    if facet.any():
        rr = r[:, None] * np.ones((1, n_phi))
        w = dA[facet]
        cx = float(np.average((rr * cph)[facet], weights=w))
        cy = float(np.average((rr * sph)[facet], weights=w))
    else:
        cx = cy = None                 # no facet (None, not NaN, so results stay valid JSON)
    stats = {"facet_area_mm2": a_facet * 1e6, "facet_diameter_mm": 2 * math.sqrt(a_facet / math.pi) * 1e3,
             "facet_center_mm": [cx, cy], "facet_tsd_count": n_tsd, "facet_lag_mm": delta_mm,
             "sigma_facet": float(sf[0]) if len(sf) else 0.0, "grad_T_K_mm": grad_T_K_mm,
             "max_front_slope_deg": float(math.degrees(math.atan(np.max(np.abs(s))))) if len(s) else 0.0}
    return L, tl, facet, dA, sig_map, stats


class NucleationMap:
    """Accumulates the (r, φ) polytype hazard H_α = ∫ J_α dt and the seed-edge guardrail over a run."""

    def __init__(self, kin: SurfaceKineticsParameters, offcut_deg: float, polytypes=("4H", "6H", "3C"), n_phi: int = 36,
                 tsd_density_cm2: float = 1e3, edge_window_mm: float = 10.0):
        self.kin, self.offcut, self.polys, self.n_phi = kin, offcut_deg, tuple(polytypes), n_phi
        self.tsd, self.edge_window = tsd_density_cm2, edge_window_mm
        self.H = None
        self.H_facet = {a: 0.0 for a in self.polys}
        self.H_stage = {}
        self.r = None
        self.dA = None
        self.facet_seen = None
        self.facet_hist = []
        self.margin_max = {}
        self.edge = {"S_max": 1.0, "T_at_S_max": None, "where": None, "expected_edge_nuclei": 0.0, "hours_above_onset": 0.0}

    def step(self, t_h, dt_s, stage, r_mm, h_mm, sigma_v, T, seed_radius_mm, walls=None, front_edge=None,
             grad_T_K_mm=2.0, dsigma_dT=0.01):
        r = np.asarray(r_mm, float)
        sig = np.maximum(np.asarray(sigma_v, float), 0.0)
        Ts = np.asarray(T, float)
        L, tl, facet, dA, sig_map, st = terrace_map(r, h_mm, sig, Ts, self.offcut, self.kin, self.n_phi, self.tsd,
                                                    seed_radius_mm, grad_T_K_mm, dsigma_dT)
        lk = local_kinetics(sig_map, np.repeat(Ts[:, None], self.n_phi, 1), L, self.kin, polytypes=self.polys, n_points=21)
        if self.H is None or self.H[self.polys[0]].shape != L.shape:
            self.H = {a: np.zeros_like(L) for a in self.polys}
            self.facet_seen = np.zeros(L.shape, bool)
        nucl = {}
        for a in self.polys:
            inc = lk.nucleation_rate_m2_s[a] * dt_s
            self.H[a] += inc
            self.H_facet[a] += float((inc * dA)[facet].sum())
            nucl[a] = float((inc * dA).sum())
        self.H_stage[stage] = self.H_stage.get(stage, 0.0) + sum(nucl.values())
        self.facet_seen |= facet
        self.r, self.dA = r, dA
        st.update(t_h=t_h, L_center_nm=float(L[0].mean() * 1e9), L_min_nm=float(L.min() * 1e9), L_max_nm=float(L.max() * 1e9),
                  sigma_s_max_facet=float(lk.max_terrace_supersaturation[facet].max()) if facet.any() else 0.0)
        # 2D-nucleation margin on the facet: σ_f / σ_onset, σ_onset = vapour σ giving one nucleus per facet per hour
        margin = {}
        if facet.any() and st["sigma_facet"] > 0:
            kf = np.argwhere(facet)[0]
            Lf, Tf = float(L[kf[0], kf[1]]), float(Ts[kf[0]])
            target = 1.0 / max(st["facet_area_mm2"] * 1e-6, 1e-8) / 3600.0
            for a in self.polys:
                so = onset_sigma(Tf, Lf, self.kin, target, a)
                margin[a] = st["sigma_facet"] / so if np.isfinite(so) and so > 0 else 0.0
                self.margin_max[a] = max(self.margin_max.get(a, 0.0), margin[a])
        st["nucleation_margin"] = margin
        self.facet_hist.append(st)
        edge_now = self._edge(walls, front_edge, dt_s) if walls else None
        return st, edge_now, L, facet, lk

    def _edge(self, walls, front_edge, dt_s):
        """Max wall supersaturation within edge_window of the seed edge and the Yang-type nuclei count there."""
        re, ze = front_edge
        near = [w for w in walls if math.hypot(w["r_mm"] - re, w["z_mm"] - ze) <= self.edge_window]
        if not near:
            return None
        S = np.array([1.0 + w["sigma"] for w in near])
        T = np.array([w["T_K"] for w in near])
        A = np.array([w["area_m2"] for w in near])
        J = edge_rate_m2_s(S, T)
        k = int(np.argmax(S))
        self.edge["expected_edge_nuclei"] += float((J * A).sum() * dt_s)
        if S[k] > self.edge["S_max"]:
            self.edge.update(S_max=float(S[k]), T_at_S_max=float(T[k]), where=[near[k]["r_mm"], near[k]["z_mm"]])
        if S[k] >= EDGE_ONSET_S:
            self.edge["hours_above_onset"] += dt_s / 3600.0
        return {"S_max": float(S[k]), "T_K": float(T[k]), "r_mm": near[k]["r_mm"], "z_mm": near[k]["z_mm"], "J_m2_s": float(J[k])}

    def result(self):
        if self.H is None:
            return {"r_mm": [], "phi_deg": [], "hazard_per_m2": {}, "expected_nuclei": {}, "facet_nuclei": {}, "by_stage": {}, "margin_max": {},
                    "facet_mask": [], "facet_history": [], "edge": self.edge}
        exp = {a: float((self.H[a] * self.dA).sum()) for a in self.polys}
        return {"r_mm": np.round(self.r, 2).tolist(), "phi_deg": np.round(np.degrees(phi_grid(self.n_phi)), 2).tolist(),
                "hazard_per_m2": {a: self.H[a].tolist() for a in self.polys}, "expected_nuclei": exp,
                "facet_nuclei": dict(self.H_facet), "by_stage": dict(self.H_stage), "margin_max": dict(self.margin_max), "facet_mask": self.facet_seen.astype(int).tolist(),
                "facet_history": self.facet_hist, "edge": self.edge, "edge_onset_S": EDGE_ONSET_S,
                "edge_gamma_eff_J_m2": EDGE_FGAMMA3 ** (1 / 3)}
