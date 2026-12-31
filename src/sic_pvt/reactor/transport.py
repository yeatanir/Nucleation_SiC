"""Quasi-steady vapour transport of Si, Si₂C and SiC₂ through argon, with Si/C surface chemistry.

Gas phase, for each species i (partial pressure p_i, Pa) on the gas cells of the growth cavity:

    ∇·( D_i/(R T (1 − x_v)) ∇p_i ) = 0

D_i: Chapman–Enskog binary diffusivity in Ar (∝ T^1.5/P); 1/(1 − x_v) is the Stefan-flow enhancement for
vapour moving through stagnant argon (x_v = total vapour mole fraction, Picard-lagged, capped at 0.9).

Surfaces (Hertz–Knudsen, coupled to the Si and C activities as in the Leoben 2026 PVT model):

    J_i = α_i (p_i − p_i*)/√(2π M_i R T_s),   p_i* = K_i(T) a_Si^s_i a_C^c_i,   a_Si a_C = K_SiC(T)

With the SiC+C equilibrium pressures p_i,eq (a_C = 1) this is p_i* = p_i,eq a_C^(c_i − s_i):
Si and Si₂C scale as 1/a_C, SiC₂ as a_C.

* source (role 'source'): graphite-buffered SiC, a_C = 1.
* crystal (sic_crystal): **stoichiometric growth**. On every face a_C is solved so that Si and C deposit
  1:1, Σ(s_i − c_i)J_i = 0. a_C is bounded by graphite (a_C = 1; if C still deposits in excess →
  carbon-inclusion regime) and by liquid silicon (a_Si = 1, a_C = a_Si,eq/1; if Si still deposits in
  excess → Si-droplet regime). ``process.surface_model = "carbon_limited"`` restores a_C = 1.
* graphite walls (graphite, porous graphite, felt): **reactive**, with sticking coefficient
  ``process.wall_sticking``. Where Si would deposit, the wall siliconises and exchanges toward SiC + C at the wall
  temperature (Si uptake). Elsewhere it is bare graphite: a_C = 1 and zero net Si exchange, solved for the wall
  a_Si. Carbon is exchanged freely, so hot walls corrode and release Si₂C and SiC₂. They also **leak** vapour through the porous crucible
  at a permeance ``process.wall_permeance_m_s`` (J = k p/RT; outside vapour ≈ 0). TaC, quartz and other
  solids are inert. ``process.diffusivity``: "chapman_enskog" (default) | "kaldis". ``process.wall_condition``: "reactive" (default) | "inert" | "equilibrium" (wall α = α).

Outputs on the growth front: σ for SiC from the Si/SiC₂ pair, σ = √[(p_Si p_SiC₂)/(p_Si,eq p_SiC₂,eq)] − 1,
which is independent of a_C along the SiC line. Also returned: the carbon-carrier σ (previous definition),
a_C, a_Si, vapour C/Si, regime, and SiC growth rate = min(Si, C) deposition.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .source_bed import SourceBed, M_SIC as M_SIC_KG, RHO_SIC as RHO_SIC_KG
from ..source_thermodynamics import GraphiteBufferedSiCSource
from ..surface_kinetics import MOLAR_MASS_KG_MOL, R_GAS, chapman_enskog_diffusivity_m2_s

SPECIES = ("Si", "Si2C", "SiC2")
SI_ATOMS = {"Si": 1, "Si2C": 2, "SiC2": 1}
C_ATOMS = {"Si": 0, "Si2C": 1, "SiC2": 2}
ACT_EXP = {s: C_ATOMS[s] - SI_ATOMS[s] for s in SPECIES}       # p* = p_eq · a_C^exp
# Lennard-Jones parameters (Å, K). Si: Svehla (1962). Si2C and SiC2: estimates (registry status: assumed).
LJ = {"Si": (2.910, 3036.0), "Si2C": (4.0, 500.0), "SiC2": (4.2, 300.0)}
M_SIC = 40.0962e-3
RHO_SIC = 3210.0
REACTIVE_WALLS = ("graphite", "porous_graphite", "graphite_felt", "rigid_felt")
# liquid-Si vapour pressure, Clausius–Clapeyron through the normal boiling point (3538 K, ΔH_vap 384 kJ/mol)
SI_TB_K, SI_DHVAP = 3538.0, 384e3


def diffusivity(species: str, T, P, model: str = "chapman_enskog"):
    """Binary diffusivity of a vapour species in Ar (m²/s). model "kaldis": D = 5e-6 (T/273)^1.8 (1e5/P),
    species-independent (Kaldis & Piechotka), as used by Ramadan et al. 2026 and Ma et al. 2002."""
    if model == "kaldis":
        return 5e-6 * (np.asarray(T, float) / 273.0) ** 1.8 * (1e5 / P)
    s, e = LJ[species]
    return chapman_enskog_diffusivity_m2_s(T, P, m1=MOLAR_MASS_KG_MOL[species], sigma1_A=s, eps1_K=e)


def p_si_liquid(T):
    return 101325.0 * np.exp(-SI_DHVAP / R_GAS * (1.0 / np.asarray(T, float) - 1.0 / SI_TB_K))


def a_si_sic_c(src, T):
    """Si activity over SiC + C (a_C = 1) = lower bound of a_C on SiC (where a_Si = 1)."""
    return float(src.partial_pressure_pa(T)["Si"] / p_si_liquid(T))


def rayleigh_argon(T_mean, dT, L, P):
    mu = 2.1e-5 * (T_mean / 300.0) ** 0.7
    rho = P * 0.039948 / (R_GAS * T_mean)
    k = 0.0177 * (T_mean / 300.0) ** 0.72
    nu, alpha = mu / rho, k / (rho * 520.0)
    return 9.81 * (1.0 / T_mean) * dT * L ** 3 / (nu * alpha)


@dataclass
class TransportResult:
    p: dict                 # species → (NZ, NR) partial pressure (NaN outside the cavity)
    front: dict             # {"faces": [...]} growth-front faces
    x_vapour: np.ndarray
    source_flux_mol_s: float          # carbon atoms leaving the source
    deposit_flux_mol_s: float         # carbon atoms into crystal faces
    balance: dict = field(default_factory=dict)   # Si and C atom budgets (mol/s) by sink
    rayleigh: float = 0.0
    iterations: int = 0


def solve_transport(furnace, source: GraphiteBufferedSiCSource | None = None, alpha: float | None = None,
                    max_iter: int = 150, tol: float = 3e-6) -> TransportResult | None:
    case, cg = furnace.case, furnace.cg
    src = source or GraphiteBufferedSiCSource()
    proc = furnace.spec.get("process", {})
    a = float(proc.get("condensation_coefficient", 0.1) if alpha is None else alpha)
    wall_mode = proc.get("wall_condition", "reactive")
    a_wall = a if wall_mode == "equilibrium" else float(proc.get("wall_sticking", 0.02))
    k_leak = float(proc.get("wall_permeance_m_s", 1e-3)) if wall_mode != "inert" else 0.0
    stoich = proc.get("surface_model", "stoichiometric") != "carbon_limited"
    dmodel = proc.get("diffusivity", "chapman_enskog")
    cav = (cg.role == "growth_cavity") & case.gas
    if not cav.any():
        return None
    NZ, NR = case.NZ, case.NR
    T = furnace.T
    P = max(float(furnace.pressure), 1.0)
    bed_obj = getattr(furnace, "bed", None)
    if bed_obj is None or bed_obj.mask.shape != cav.shape:
        furnace.bed = bed_obj = SourceBed(furnace)
    bedm = bed_obj.mask & case.active
    dom = cav | bedm                                   # vapour domain: growth cavity + porous source/plate
    idx = -np.ones((NZ, NR), int)
    idx[dom] = np.arange(int(dom.sum()))
    n = int(dom.sum())
    xtal = (cg.material == "sic_crystal") & case.active
    poly_cell = (cg.role == "poly") & case.active
    wall_ok = case.active & ~dom & ~xtal & ~poly_cell & np.isin(cg.material, REACTIVE_WALLS)
    nucleated = getattr(furnace, "_poly_nucleated", set()) & getattr(furnace, "_poly_active", set())

    # boundary faces of cavity cells (vectorised)
    FJ, FI, FJ2, FI2, FD = [], [], [], [], []
    for (dj, di, d) in ((0, 1, 0), (0, -1, 1), (1, 0, 2), (-1, 0, 3)):
        J, I = np.nonzero(dom)
        jj, ii = J + dj, I + di
        ok = (jj >= 0) & (jj < NZ) & (ii >= 0) & (ii < NR)
        J, I, jj, ii = J[ok], I[ok], jj[ok], ii[ok]
        keep = ~dom[jj, ii]
        FJ.append(J[keep]); FI.append(I[keep]); FJ2.append(jj[keep]); FI2.append(ii[keep]); FD.append(np.full(int(keep.sum()), d))
    FJ, FI, FJ2, FI2, FD = map(np.concatenate, (FJ, FI, FJ2, FI2, FD))
    kind = np.where(xtal[FJ2, FI2], 1, np.where(poly_cell[FJ2, FI2], 3, np.where(wall_ok[FJ2, FI2], 2, -1)))
    if nucleated:                                       # polycrystal has nucleated on these graphite faces
        nuc = np.array([(int(a), int(b), int(c_)) in nucleated for a, b, c_ in zip(FJ2, FI2, FD)], bool)
        kind = np.where((kind == 2) & nuc & cav[FJ, FI], 3, kind)
    use = (kind >= 0) & ~((kind == 2) & (wall_mode == "inert"))
    FJ, FI, FJ2, FI2, FD, kind = FJ[use], FI[use], FJ2[use], FI2[use], FD[use], kind[use]
    radial = FD <= 1
    area = np.where(radial, 2 * np.pi * np.where(FD == 0, case.rf[FI + 1], case.rf[FI]) * case.dz[FJ],
                    np.pi * (case.rf[FI + 1] ** 2 - case.rf[FI] ** 2))
    half = np.where(radial, case.dr[FI] / 2, case.dz[FJ] / 2)
    Ts = T[FJ2, FI2].astype(float)
    k = idx[FJ, FI]
    nf = len(k)
    peq_f = src.partial_pressure_pa(Ts)
    PEQ = np.stack([np.asarray(peq_f[s_], float) for s_ in SPECIES], 1)               # (nf, 3)
    EXP = np.array([ACT_EXP[s_] for s_ in SPECIES], float)
    SI = np.array([SI_ATOMS[s_] for s_ in SPECIES], float)
    CA = np.array([C_ATOMS[s_] for s_ in SPECIES], float)
    MM = np.array([MOLAR_MASS_KG_MOL[s_] for s_ in SPECIES], float)
    kHK = 1.0 / np.sqrt(2 * np.pi * MM[None, :] * R_GAS * Ts[:, None])
    # graphite walls passivate as they siliconize: Si must diffuse through the SiC conversion layer they grow,
    # α_eff = α_wall / (1 + δ/δ0), δ = n_Si M_SiC/ρ_SiC from the Si dose taken up so far (parabolic growth)
    dose = getattr(furnace, "_wall_dose", {})
    d0 = float(proc.get("wall_passivation_um", 30.0)) * 1e-6
    pas = np.ones(len(kind))
    if dose and d0 > 0:
        pas = np.array([1.0 / (1.0 + dose.get((int(a_), int(b_), int(c_)), 0.0) * M_SIC_KG / RHO_SIC_KG / d0) if kd == 2 else 1.0
                        for a_, b_, c_, kd in zip(FJ2, FI2, FD, kind)])
    GR = np.where((kind == 2)[:, None], a_wall * pas[:, None], a) * kHK
    GL = np.where((kind == 2)[:, None], k_leak / (R_GAS * Ts)[:, None], 0.0) * np.ones((1, 3))
    is_x = (kind == 1) | (kind == 3)                    # crystal and polycrystal share the Si:C surface chemistry
    aCmin = np.where(is_x, src.partial_pressure_pa(Ts)["Si"] / p_si_liquid(Ts), 1.0)
    # warm start from the previous call on this furnace: a_C by face position, x_v by cell
    state = getattr(furnace, "_transport_state", None)
    peq_cells = src.partial_pressure_pa(np.where(dom, T, 2000.0))
    x_eq = np.where(dom, np.clip(sum(peq_cells[s_] for s_ in SPECIES) / P, 0.0, 0.9), 0.0)
    # porous bed: Bruggeman diffusivity and Hertz-Knudsen exchange with the grains (Chen 2026 ESI eqs 2-6)
    _, _, eps_b = bed_obj.fractions()
    porf = np.where(bedm, np.maximum(eps_b, bed_obj.p["pore_close"]) ** 1.5, 1.0)
    a_sub, a_dep = bed_obj.exchange_area()
    bj, bi = np.nonzero(bedm)
    bk = idx[bj, bi]
    Tb = T[bj, bi].astype(float)
    peq_b = src.partial_pressure_pa(Tb)
    PEQB = np.stack([np.asarray(peq_b[s_], float) for s_ in SPECIES], 1)             # (nb, 3)
    KB0 = bed_obj.p["source_sticking"] * case.vol[bj, bi][:, None] / np.sqrt(2 * np.pi * MM[None, :] * R_GAS * Tb[:, None])
    KB = KB0 * a_sub[bj, bi][:, None]                  # lagged: sublimation area until a cell turns out to condense
    PB = PEQB.copy()
    hasC = bed_obj.has_carbon()[bj, bi]                # free carbon: SiC + C buffered (a_C = 1); else stoichiometric
    aCminB = PEQB[:, 0] / p_si_liquid(Tb) if len(bk) else np.zeros(0)
    prevB = (state or {}).get("aCB", {})
    aCB = np.array([1.0 if hc else min(1.0, max(am, prevB.get((int(j), int(i)), 1.0))) for j, i, hc, am in zip(bj, bi, hasC, aCminB)])
    aC = np.ones(nf)
    xW = np.ones(nf)                       # walls: a_Si / a_Si(SiC+C); 1 = siliconising (SiC + C), < 1 = bare graphite
    is_w = kind == 2
    x_v = x_eq
    if state and state["x_v"].shape == cav.shape:
        prev = state["aC"]
        aC = np.array([prev.get((int(j), int(i), int(d)), 1.0) for j, i, d in zip(FJ, FI, FD)])
        aC = np.clip(aC, aCmin, 1.0)
        pw = state.get("xW", {})
        xW = np.clip(np.array([pw.get((int(j), int(i), int(d)), 1.0) for j, i, d in zip(FJ, FI, FD)]), 1e-12, 1.0)
        xp = state["x_v"]
        x_v = np.where(dom & (xp > 0), np.clip(xp * min(1.0, state["P"] / P), 0.0, 0.9), x_eq)
    A_e = 2 * np.pi * case.rf[None, 1:-1] * case.dz[:, None]
    A_n = np.broadcast_to((np.pi * (case.rf[1:] ** 2 - case.rf[:-1] ** 2))[None, :], (NZ - 1, NR))
    m_e = dom[:, :-1] & dom[:, 1:]
    m_n = dom[:-1, :] & dom[1:, :]
    aa, bb = idx[:, :-1][m_e], idx[:, 1:][m_e]
    cc, dd = idx[:-1, :][m_n], idx[1:, :][m_n]
    rows = np.concatenate([aa, bb, cc, dd]); cols = np.concatenate([bb, aa, dd, cc])
    PC = np.zeros((nf, 3))
    GI = np.zeros((nf, 3))
    pc = {}
    it = 0
    def surface_pstar():
        return PEQ * np.where(is_x[:, None], aC[:, None] ** EXP[None, :], np.where(is_w[:, None], xW[:, None] ** SI[None, :], 1.0))

    def solve_species():
        pstar = surface_pstar()
        for q, s_ in enumerate(SPECIES):
            g = porf * diffusivity(s_, T, P, dmodel) / np.maximum(1e-3, 1.0 - x_v) / (R_GAS * T)
            G = (A_e / (case.dr[None, :-1] / (2 * g[:, :-1]) + case.dr[None, 1:] / (2 * g[:, 1:])))[m_e]
            G2 = (A_n / (case.dz[:-1, None] / (2 * g[:-1, :]) + case.dz[1:, None] / (2 * g[1:, :])))[m_n]
            diag = np.zeros(n)
            for (u, v, w) in ((aa, bb, G), (cc, dd, G2)):
                np.add.at(diag, u, w); np.add.at(diag, v, w)
            gi = g[FJ, FI] / half
            GI[:, q] = gi
            den = gi + GR[:, q] + GL[:, q]
            np.add.at(diag, k, area * gi * (GR[:, q] + GL[:, q]) / den)
            rhs = np.zeros(n)
            np.add.at(rhs, k, area * gi * GR[:, q] * pstar[:, q] / den)
            if len(bk):
                np.add.at(diag, bk, KB[:, q]); np.add.at(rhs, bk, KB[:, q] * PEQB[:, q] * aCB ** EXP[q])
            A = sp.csr_matrix((np.concatenate([-G, -G, -G2, -G2]), (rows, cols)), shape=(n, n)) + sp.diags(diag + 1e-30)
            pc[s_] = spla.spsolve(A.tocsc(), rhs) if n > 1 else rhs / diag
            PC[:, q] = pc[s_][k]
            if len(bk):
                PB[:, q] = pc[s_][bk]
    for it in range(1, max_iter + 1):
        solve_species()
        x_new = np.zeros_like(x_v)
        x_new[dom] = np.clip(sum(pc[s_] for s_ in SPECIES) / P, 0.0, 0.9)
        dx = float(np.max(np.abs(x_new - x_v)))
        x_v = np.where(dom, 0.5 * x_v + 0.5 * x_new, x_v)
        if len(bk) and it <= 20:                       # condensing cells use the full solid area (frozen after 20 sweeps)
            KB_new = KB0 * np.where(PB > PEQB * aCB[:, None] ** EXP[None, :], a_dep[bj, bi][:, None], a_sub[bj, bi][:, None])
            if not np.array_equal(KB_new, KB):
                KB = KB_new
                dx = max(dx, 1.0)
        da = 0.0
        if len(bk) and (~hasC).any():                  # carbon-free grains: stoichiometric a_C (like the seed)
            nc = ~hasC
            a_new = _stoichiometric_aC(PEQB[nc], np.full((int(nc.sum()), 3), 1e30), KB[nc], PB[nc], aCminB[nc], EXP, SI - CA)
            la = 0.3 * np.log(aCB[nc]) + 0.7 * np.log(a_new)
            da = max(da, float(np.max(np.abs(la - np.log(aCB[nc])))))
            aCB[nc] = np.exp(la)
        if stoich and is_x.any():
            a_new = _stoichiometric_aC(PEQ[is_x], GI[is_x], GR[is_x], PC[is_x], aCmin[is_x], EXP, SI - CA)
            la = 0.3 * np.log(aC[is_x]) + 0.7 * np.log(a_new)
            da = max(da, float(np.max(np.abs(la - np.log(aC[is_x])))))
            aC[is_x] = np.exp(la)
        if is_w.any():                     # bare graphite exchanges no net Si; SiC forms only where Si would deposit
            x_new_w = _wall_xSi(PEQ[is_w], GI[is_w], GR[is_w], GL[is_w], PC[is_w], SI)
            lw = 0.3 * np.log(xW[is_w]) + 0.7 * np.log(x_new_w)
            da = max(da, float(np.max(np.abs(lw - np.log(xW[is_w])))))
            xW[is_w] = np.exp(lw)
        if it >= 3 and dx < tol and da < tol:
            break
    solve_species()                       # final pass consistent with the converged a_C and x_v (exact budgets)
    furnace._transport_state = {"aC": {(int(j), int(i), int(d)): float(v) for j, i, d, v in zip(FJ[is_x], FI[is_x], FD[is_x], aC[is_x])},
                                "xW": {(int(j), int(i), int(d)): float(v) for j, i, d, v in zip(FJ[is_w], FI[is_w], FD[is_w], xW[is_w])},
                                "x_v": x_v.copy(), "P": P, "aCB": {(int(j), int(i)): float(v) for j, i, v in zip(bj, bi, aCB)}}

    p_out = {}
    for s_ in SPECIES:
        fld = np.full((NZ, NR), np.nan)
        fld[dom] = pc[s_]
        p_out[s_] = fld
    pstar = surface_pstar()
    PF = (GI * PC + GR * pstar) / (GI + GR + GL)
    JW = GR * (PF - pstar)
    JL = GL * PF
    JSi = JW @ SI
    JC = JW @ CA
    budget = {"Si": {}, "C": {}}
    for lab, vec in (("Si", SI), ("C", CA)):
        Jx = JW @ vec
        budget[lab]["source"] = float(((KB * (PEQB * aCB[:, None] ** EXP[None, :] - PB)) @ vec).sum()) if len(bk) else 0.0
        budget[lab]["crystal"] = float((Jx * area)[kind == 1].sum())
        budget[lab]["poly"] = float((Jx * area)[kind == 3].sum())
        budget[lab]["wall"] = float((Jx * area)[kind == 2].sum())
        budget[lab]["leak"] = float(((JL @ vec) * area)[kind == 2].sum())
    front_rows = []
    for q in np.nonzero((kind == 1) & (FD == 2))[0]:    # seed/boule front only (poly faces are reported below)
        pf = {s_: float(PF[q, m]) for m, s_ in enumerate(SPECIES)}
        peq = {s_: float(PEQ[q, m]) for m, s_ in enumerate(SPECIES)}
        sig = math.sqrt(max(pf["Si"], 0.0) * max(pf["SiC2"], 0.0) / (peq["Si"] * peq["SiC2"])) - 1.0
        sig_carrier = (pf["Si2C"] + 2 * pf["SiC2"]) / (peq["Si2C"] + 2 * peq["SiC2"]) - 1.0
        jsi, jc = float(JSi[q]), float(JC[q])
        regime = "stoichiometric"
        if stoich and aC[q] >= 1.0 - 1e-9 and jc > jsi * (1 + 1e-6):
            regime = "C-rich"
        elif stoich and aC[q] <= aCmin[q] * (1 + 1e-9) and jsi > jc * (1 + 1e-6):
            regime = "Si-rich"
        front_rows.append({
            "r_mm": float(case.rc[FI[q]] * 1e3), "z_mm": float(case.zf[FJ[q] + 1] * 1e3), "T_K": float(Ts[q]),
            "p_face": pf, "J": {s_: float(JW[q, m]) for m, s_ in enumerate(SPECIES)}, "J_C": jc, "J_Si": jsi,
            "sigma_v": float(sig), "sigma_carrier": float(sig_carrier), "a_C": float(aC[q]), "a_Si": float(aCmin[q] / aC[q]),
            "C_Si_vapour": float((pf["Si2C"] + 2 * pf["SiC2"]) / max(pf["Si"] + 2 * pf["Si2C"] + pf["SiC2"], 1e-30)),
            "regime": regime, "excess_C": max(jc - jsi, 0.0), "excess_Si": max(jsi - jc, 0.0),
            "rate_mm_h": float(min(jsi, jc) * M_SIC / RHO_SIC * 1e3 * 3600.0), "i": int(FI[q]), "area_m2": float(area[q])})
    front_rows.sort(key=lambda r: r["r_mm"])
    # graphite wall faces: supersaturation for SiC on graphite (reference SiC + C at the wall temperature)
    wq = np.nonzero(kind == 2)[0]
    sw = np.sqrt(np.maximum(PF[wq, 0], 0.0) * np.maximum(PF[wq, 2], 0.0) / (PEQ[wq, 0] * PEQ[wq, 2])) - 1.0
    fr_ = np.where(FD[wq] == 0, case.rf[FI[wq] + 1], np.where(FD[wq] == 1, case.rf[FI[wq]], case.rc[FI[wq]]))
    fz_ = np.where(FD[wq] == 2, case.zf[FJ[wq] + 1], np.where(FD[wq] == 3, case.zf[FJ[wq]], case.zc[FJ[wq]]))
    wall_rows = [{"r_mm": float(fr_[m] * 1e3), "z_mm": float(fz_[m] * 1e3), "T_K": float(Ts[q]), "sigma": float(sw[m]),
                  "J_Si": float(JSi[q]), "area_m2": float(area[q]), "key": (int(FJ2[q]), int(FI2[q]), int(FD[q])),
                  "cavity": bool(cav[FJ[q], FI[q]])} for m, q in enumerate(wq)]
    # polycrystal faces: deposition rate and the gas cell they grow into
    pq = np.nonzero(kind == 3)[0]
    poly_rows = [{"key": (int(FJ2[q]), int(FI2[q]), int(FD[q])), "gas": (int(FJ[q]), int(FI[q])), "T_K": float(Ts[q]),
                  "r_mm": float((case.rf[FI[q] + 1] if FD[q] == 0 else case.rf[FI[q]] if FD[q] == 1 else case.rc[FI[q]]) * 1e3),
                  "z_mm": float((case.zf[FJ[q] + 1] if FD[q] == 2 else case.zf[FJ[q]] if FD[q] == 3 else case.zc[FJ[q]]) * 1e3),
                  "J_Si": float(JSi[q]), "J_C": float(JC[q]), "area_m2": float(area[q]), "a_C": float(aC[q]),
                  "rate_m_s": float(min(JSi[q], JC[q]) * M_SIC / RHO_SIC),
                  "sigma": float(math.sqrt(max(PF[q, 0], 0.0) * max(PF[q, 2], 0.0) / (PEQ[q, 0] * PEQ[q, 2])) - 1.0)} for q in pq]
    RB = KB * (PEQB * aCB[:, None] ** EXP[None, :] - PB) if len(bk) else np.zeros((0, 3))
    si_out = np.zeros((NZ, NR)); c_out = np.zeros((NZ, NR))
    if len(bk):
        si_out[bj, bi] = RB @ SI
        c_out[bj, bi] = RB @ CA
    Tc = T[cav]
    zc = case.zc[np.nonzero(cav.any(axis=1))[0]]
    Ra = rayleigh_argon(float(Tc.mean()), float(Tc.max() - Tc.min()), float(zc.max() - zc.min() + case.dz.mean()), P)
    return TransportResult(p_out, {"faces": front_rows, "walls": wall_rows, "poly": poly_rows, "bed": {"si_out": si_out, "c_out": c_out}},
                           x_v, budget["C"]["source"], budget["C"]["crystal"], budget, Ra, it)


def _wall_xSi(PEQ, GI, GR, GL, PC, SI):
    """Graphite wall (a_C = 1): x = a_Si/a_Si(SiC+C) in (0, 1] with zero net Si uptake, Σ s_i J_i(x) = 0;
    x = 1 (SiC + C, Si taken up) where Si would still deposit. J_i = GR(gi pc − (gi + GL) p_eq x^s_i)/(gi + GR + GL)."""
    den = GI + GR + GL
    Aq = GR * GI * PC / den
    Bq = GR * (GI + GL) * PEQ / den
    def fn(x):
        return ((Aq - Bq * x[:, None] ** SI[None, :]) * SI[None, :]).sum(1)
    ones = np.ones(len(PEQ))
    f1 = fn(ones)
    lo = np.full(len(PEQ), math.log(1e-12))
    hi = np.zeros(len(PEQ))
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        pos = fn(np.exp(mid)) > 0.0                # f decreases with x
        lo = np.where(pos, mid, lo)
        hi = np.where(pos, hi, mid)
    return np.where(f1 >= 0.0, 1.0, np.exp(0.5 * (lo + hi)))


def _stoichiometric_aC(PEQ, GI, GR, PC, aCmin, EXP, DSC):
    """Per face, the root of Σ(s_i − c_i) J_i(a_C) = 0 on [a_C,min, 1]; f is increasing in a_C.
    Vectorised bisection in ln a_C (identical in the browser port)."""
    W = GI * GR / (GI + GR)
    def fn(aC):
        return ((PC - PEQ * aC[:, None] ** EXP[None, :]) * W * DSC[None, :]).sum(1)
    lo = np.log(aCmin)
    hi = np.zeros_like(lo)
    out = np.empty_like(lo)
    f1 = fn(np.ones_like(lo))
    f0 = fn(aCmin)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        up = fn(np.exp(mid)) > 0.0
        hi = np.where(up, mid, hi)
        lo = np.where(up, lo, mid)
    out = np.exp(0.5 * (lo + hi))
    out = np.where(f1 <= 0.0, 1.0, np.where(f0 >= 0.0, aCmin, out))
    return out
