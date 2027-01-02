"""SiC powder source as a reacting porous bed: sublimation, graphitization, recrystallization; porous graphite plate.

Follows the source-evolution framework of Chen et al., Mater. Adv. 7 (2026) 1311 (ESI eqs 2-8), with two changes:
the vapour composition comes from our per-species equilibrium pressures, not a fixed Si:Si2C:SiC2 = 4:1:2, and
the inventory is kept per atom, so Si and C are conserved exactly.

Per bed cell (volume V, inter-grain porosity ε):

    reactive area     a = α_A · 3 φ / r_g                      (Chen eq 5-6: ΔA/ΔV = α N_T A_c / ΔV, α_A = 0.8)
                      φ = φ_SiC for sublimation, φ_SiC + φ_res for deposition
    exchange          R_i = a V α_s (p_i* − p_i) / √(2π M_i R T)    (Hertz-Knudsen on the grains, α_s = 0.012)
    surface           p_i* = p_i,eq(T) a_C^(c_i − s_i), the same Si:C chemistry as the seed:
                      free carbon in the cell → SiC + C buffered, a_C = 1 (incongruent loss graphitizes the grains,
                      condensing Si eats the residue); pure SiC → a_C from Σ(s_i − c_i) R_i = 0 on [a_C,min, 1]
                      (deposition and loss are carbon-limited, so a fresh or recrystallized grain stays stoichiometric)
    inventory         per atom: Si_tot −= Σ s_i R_i dt, C_tot −= Σ c_i R_i dt;
                      N_SiC = min(Si_tot, C_tot), residue carbon = C_tot − N_SiC, liquid Si = Si_tot − N_SiC
    volume fractions  φ_SiC = N_SiC M_SiC / ρ_SiC V,   φ_res = N_C M_C / ρ_res V,   ε = 1 − φ_SiC − φ_res

The carbon residue keeps the shape of its grains (pseudomorph): a fully converted grain holds ρ_res ≈ 550 kg m⁻³ of
carbon at our vapour composition. The inter-grain porosity therefore stays near 0.65 where the source graphitizes,
and drops where SiC recrystallizes, as Chen's CT/XPS maps show. Vapour moves through the bed with D_eff = D ε^1.5
(Bruggeman).

Heat-conduction feedback: k = φ_SiC k_SiC + φ_res k_res + ε (k_Ar + 8/3 ε_r σ T³ d_g). Graphitized zones (low k_res)
insulate and recrystallized zones conduct; Steiner/Wellmann measured both by laser flash (Materials 12, 2019).

A porous graphite plate (Chen's PG design) is the same bed with a dense-graphite skeleton (ρ = 1850 kg m⁻³, no SiC
at start). Si condensing in its pores converts carbon to SiC, which swells (12.5 vs 5.3 cm³/mol) and clogs the plate.
"""
from __future__ import annotations

import numpy as np

M_SIC, RHO_SIC, M_C = 40.0962e-3, 3210.0, 12.011e-3
RHO_GRAPHITE = 1850.0
SIGMA_SB = 5.670374419e-8

BED_DEFAULTS = {"source_grain_mm": 1.0, "source_area_factor": 0.8, "source_sticking": 0.012, "source_porosity": 0.65,
                "residue_density": 550.0, "residue_k": 3.0, "plate_pore_mm": 0.05, "pore_close": 0.35}


def bed_params(proc: dict) -> dict:
    p = dict(BED_DEFAULTS)
    for k in BED_DEFAULTS:
        if k in proc:
            p[k] = float(proc[k])
    return p


def add_porous_plate(spec: dict, case, cg) -> bool:
    """Insert Chen's porous graphite plate across the growth cavity: `process.porous_plate = {gap_mm, thickness_mm,
    porosity}` (gap above the source top). Cavity gas cells in that band become porous graphite, role 'plate'."""
    pp = (spec.get("process") or {}).get("porous_plate")
    if not pp:
        return False
    src = (cg.role == "source") & case.active
    cav = (cg.role == "growth_cavity") & case.gas
    if not src.any() or not cav.any():
        return False
    ztop = float(case.zf[np.nonzero(src.any(axis=1))[0].max() + 1])
    z0 = ztop + float(pp.get("gap_mm", 10.0)) * 1e-3
    z1 = z0 + float(pp.get("thickness_mm", 3.0)) * 1e-3
    band = (case.zc[:, None] > z0) & (case.zc[:, None] < z1) & cav
    if not band.any():
        return False
    cg.material[band] = "porous_graphite"
    cg.role[band] = "plate"
    return True


class SourceBed:
    """Inventory of SiC and carbon in every source and plate cell (absolute moles per cell)."""

    def __init__(self, furnace):
        c, cg = furnace.case, furnace.cg
        proc = furnace.spec.get("process", {}) or {}
        self.p = bed_params(proc)
        # a porous-graphite part drawn inside the source region (e.g. a plate over the powder) is a graphite
        # skeleton, not SiC powder: it joins the plate cells
        pg_in_src = (cg.role == "source") & (cg.material == "porous_graphite")
        self.src = (cg.role == "source") & ~pg_in_src & c.active
        self.plate = ((cg.role == "plate") | pg_in_src) & c.active
        self.mask = self.src | self.plate
        V = np.where(self.mask, c.vol, 0.0)
        self.V = V
        e0 = self.p["source_porosity"]
        ep = float(((proc.get("porous_plate") or {}).get("porosity", 0.4)))
        self.rho_res = np.where(self.plate, RHO_GRAPHITE, self.p["residue_density"])
        self.r_g = np.where(self.plate, 0.5 * self.p["plate_pore_mm"], 0.5 * self.p["source_grain_mm"]) * 1e-3
        self.N_SiC = np.where(self.src, (1 - e0) * V * RHO_SIC / M_SIC, 0.0)
        self.N_C = np.where(self.plate, (1 - ep) * V * RHO_GRAPHITE / M_C, 0.0)
        self.N_Si = np.zeros_like(self.N_SiC)  # liquid Si (droplets) where the solid ran Si-rich
        self.N_SiC0 = self.N_SiC.copy()
        self.N_C0 = self.N_C.copy()
        self.recryst = 0.0                 # mol SiC formed by recrystallization in the source (cumulative)
        self.sublimed = 0.0                # mol SiC sublimed from the source (cumulative)

    # ---------------------------------------------------------------- state
    def fractions(self):
        Vs = np.where(self.mask, self.V, 1.0)
        f_sic = np.where(self.mask, self.N_SiC * M_SIC / RHO_SIC / Vs, 0.0)
        f_res = np.where(self.mask, self.N_C * M_C / self.rho_res / Vs, 0.0)
        eps = np.where(self.mask, np.clip(1.0 - f_sic - f_res, 0.02, 0.98), 1.0)
        return f_sic, f_res, eps

    def exchange_area(self):
        """(a_sub, a_dep) in m² per m³ of cell: SiC grains sublime; any solid surface takes deposits. Necks close the
        pores as recrystallization densifies a cell: the open area falls linearly to zero at ε = pore_close (0.35,
        set by the densest recrystallized layer Chen et al. 2026 measured, 37–42 % at the top centre after 168 h)."""
        f_sic, f_res, eps = self.fractions()
        k = self.p["source_area_factor"] * 3.0 / self.r_g
        e0 = self.p["source_porosity"]
        open_ = np.clip((eps - self.p["pore_close"]) / max(e0 - self.p["pore_close"], 1e-6), 0.0, 1.0)
        return k * f_sic * open_, k * (f_sic + f_res) * open_

    def has_carbon(self):
        return self.mask & (self.N_C > 1e-9 * np.maximum(self.N_SiC0, self.N_C0) + 1e-30)

    def graphitized(self):
        f_sic, f_res, _ = self.fractions()
        tot = f_sic + f_res
        return np.where(self.mask & (tot > 0), f_res / np.maximum(tot, 1e-30), 0.0)

    def conductivity(self, T, k_sic, k_ar, k_graphite):
        """Mixture conductivity for bed cells (W m⁻¹ K⁻¹)."""
        f_sic, f_res, eps = self.fractions()
        d = 2 * self.r_g
        rad = 8.0 / 3.0 * 0.9 * SIGMA_SB * T ** 3 * d
        k_res = np.where(self.plate, 0.45 * k_graphite / 0.6, self.p["residue_k"])
        return f_sic * k_sic + f_res * k_res + eps * (k_ar + rad)

    # ---------------------------------------------------------------- evolution
    def update(self, si_out, c_out, dt):
        """si_out, c_out: net Si and C atoms leaving each cell (mol/s, > 0 = sublimation). Exact per-atom bookkeeping."""
        if dt <= 0:
            return
        si_tot = self.N_SiC + self.N_Si
        c_tot = self.N_SiC + self.N_C
        dsi, dc = -si_out * dt, -c_out * dt
        # a cell cannot give more atoms than it holds: scale its whole exchange down if it would
        f = np.ones_like(si_tot)
        lim_si = (dsi < 0) & (si_tot + dsi < 0)
        lim_c = (dc < 0) & (c_tot + dc < 0)
        f = np.where(lim_si, np.minimum(f, si_tot / np.maximum(-dsi, 1e-300)), f)
        f = np.where(lim_c, np.minimum(f, c_tot / np.maximum(-dc, 1e-300)), f)
        si_new = np.maximum(si_tot + f * dsi, 0.0)
        c_new = np.maximum(c_tot + f * dc, 0.0)
        sic_new = np.minimum(si_new, c_new)
        dS = np.where(self.src, sic_new - self.N_SiC, 0.0)
        self.sublimed += float(np.clip(-dS, 0, None).sum())
        self.recryst += float(np.clip(dS, 0, None).sum())
        self.N_SiC = np.where(self.mask, sic_new, 0.0)
        self.N_C = np.where(self.mask, c_new - sic_new, 0.0)
        self.N_Si = np.where(self.mask, si_new - sic_new, 0.0)

    def stats(self):
        src = self.src
        m0 = float(self.N_SiC0[src].sum()) * M_SIC
        msic = float(self.N_SiC[src].sum()) * M_SIC
        mc = float(self.N_C[src].sum()) * M_C
        g = self.graphitized()
        f_sic, f_res, eps = self.fractions()
        V = self.V[src].sum()
        g_vol = float((g * self.V)[src].sum() / max(V, 1e-30))
        si_t = self.N_SiC + self.N_Si
        csi = np.where(src & (si_t > 0.01 * self.N_SiC0), (self.N_SiC + self.N_C) / np.maximum(si_t, 1e-30), np.nan)
        out = {"source_SiC_left_frac": msic / m0 if m0 > 0 else 0.0,
               "source_graphitized_frac": g_vol,
               "source_graphitized_vol_frac_gt50": float(self.V[src & (g > 0.5)].sum() / max(V, 1e-30)),
               "source_carbon_g": mc * 1e3, "source_SiC_g": msic * 1e3,
               "source_utilization": (self.sublimed - self.recryst) * M_SIC / m0 if m0 > 0 else 0.0,
               "source_recryst_g": self.recryst * M_SIC * 1e3,
               "source_porosity_min": float(eps[src].min()) if src.any() else 0.0,
               "source_C_Si_max": float(np.nanmax(csi)) if np.isfinite(csi).any() else 1.0,
               "source_Si_liquid_g": float(self.N_Si[src].sum()) * 28.0855e-3 * 1e3}
        if self.plate.any():
            pl = self.plate
            out["plate_SiC_frac"] = float((f_sic * self.V)[pl].sum() / max(self.V[pl].sum(), 1e-30))
            out["plate_porosity"] = float((eps * self.V)[pl].sum() / max(self.V[pl].sum(), 1e-30))
        return out

    def snapshot(self):
        """Per-cell graphitized fraction, porosity and SiC change (fraction of initial) for the bed cells."""
        f_sic, f_res, eps = self.fractions()
        g = self.graphitized()
        dsic = np.where(self.src & (self.N_SiC0 > 0), self.N_SiC / np.maximum(self.N_SiC0, 1e-30) - 1.0, 0.0)
        si_t = self.N_SiC + self.N_Si
        csi = np.where(si_t > 1e-30, (self.N_SiC + self.N_C) / np.maximum(si_t, 1e-30), 0.0)
        J, I = np.nonzero(self.mask)
        return {"j": J.tolist(), "i": I.tolist(), "graphitized": np.round(g[J, I], 4).tolist(),
                "porosity": np.round(eps[J, I], 4).tolist(), "dSiC": np.round(dsic[J, I], 4).tolist(),
                "C_Si": np.round(np.minimum(csi[J, I], 99.0), 3).tolist(),
                "plate": self.plate[J, I].astype(int).tolist()}
