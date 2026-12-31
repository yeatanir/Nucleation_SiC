"""Quasi-steady vapour transport of Si, Si₂C and SiC₂ through argon in the growth cavity.

For each species i (partial pressure p_i, Pa) on the gas cells of the growth cavity:

    ∇·( D_i/(R T (1 − x_v)) ∇p_i ) = 0

D_i: Chapman–Enskog binary diffusivity in Ar (∝ T^1.5/P); the 1/(1 − x_v) factor is the Stefan-flow
enhancement for vapour moving in one direction through stagnant argon (x_v = total vapour mole
fraction, from the previous Picard iterate, capped at 0.9). Thermal diffusion is neglected.

Boundaries (Hertz–Knudsen with condensation coefficient α):
  source surfaces (role 'source'):  J_in  = α (p_i,eq(T_s) − p_i)/√(2π M_i R T_s)
  crystal surfaces (sic_crystal):   J_out = α (p_i − p_i,eq(T_s))/√(2π M_i R T_s)
  other walls: inert (zero flux), or 'equilibrium' (graphite wall buffered by SiC+C) via
  ``process.wall_condition``.
p_i,eq(T) are the SiC+C equilibrium pressures of :mod:`sic_pvt.source_thermodynamics`.

Each species is solved independently (no Si:C stoichiometry constraint at the crystal surface);
growth is taken as carbon-limited, with rate from the net carbon flux, consistent with
:mod:`sic_pvt.surface_kinetics`.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from ..source_thermodynamics import GraphiteBufferedSiCSource
from ..surface_kinetics import CARBON_ATOMS, MOLAR_MASS_KG_MOL, R_GAS, chapman_enskog_diffusivity_m2_s

SPECIES = ("Si", "Si2C", "SiC2")
# Lennard-Jones parameters (Å, K). Si: Svehla (1962). Si2C and SiC2: estimates (registry status: assumed).
LJ = {"Si": (2.910, 3036.0), "Si2C": (4.0, 500.0), "SiC2": (4.2, 300.0)}
M_SIC = 40.0962e-3
RHO_SIC = 3210.0


def diffusivity(species: str, T, P):
    s, e = LJ[species]
    return chapman_enskog_diffusivity_m2_s(T, P, m1=MOLAR_MASS_KG_MOL[species], sigma1_A=s, eps1_K=e)


@dataclass
class TransportResult:
    p: dict                 # species → (NZ, NR) partial pressure (NaN outside the cavity)
    front: dict             # growth-front faces: r_mm, z_mm, T_K, p_face{species}, J{species}, J_C, sigma_v, rate_mm_h
    x_vapour: np.ndarray
    source_flux_mol_s: float
    deposit_flux_mol_s: float


def solve_transport(furnace, source: GraphiteBufferedSiCSource | None = None, alpha: float | None = None,
                    picard: int = 3) -> TransportResult | None:
    case, cg = furnace.case, furnace.cg
    src = source or GraphiteBufferedSiCSource()
    proc = furnace.spec.get("process", {})
    a = float(proc.get("condensation_coefficient", 1.0) if alpha is None else alpha)
    wall_eq = proc.get("wall_condition", "inert") == "equilibrium"
    cav = (cg.role == "growth_cavity") & case.gas
    if not cav.any():
        return None
    NZ, NR = case.NZ, case.NR
    T = furnace.T
    P = max(float(furnace.pressure), 1.0)
    idx = -np.ones((NZ, NR), int)
    idx[cav] = np.arange(int(cav.sum()))
    n = int(cav.sum())
    src_cell = (cg.role == "source") & case.active
    xtal = (cg.material == "sic_crystal") & case.active
    wall = case.active & ~cav & ~src_cell & ~xtal

    # boundary faces of cavity cells: (cavity flat idx, neighbour (j,i), area, half-distance, kind)
    faces = []
    for (dj, di, d) in ((0, 1, "e"), (0, -1, "w"), (1, 0, "n"), (-1, 0, "s")):
        J, I = np.nonzero(cav)
        jj, ii = J + dj, I + di
        ok = (jj >= 0) & (jj < NZ) & (ii >= 0) & (ii < NR)
        J, I, jj, ii = J[ok], I[ok], jj[ok], ii[ok]
        nb_cav = cav[jj, ii]
        J, I, jj, ii = J[~nb_cav], I[~nb_cav], jj[~nb_cav], ii[~nb_cav]
        for j, i, j2, i2 in zip(J, I, jj, ii):
            kind = "source" if src_cell[j2, i2] else "crystal" if xtal[j2, i2] else ("wall" if wall[j2, i2] else "none")
            if kind == "none" or (kind == "wall" and not wall_eq):
                continue
            if d in "ew":
                area = 2 * np.pi * (case.rf[i + 1] if d == "e" else case.rf[i]) * case.dz[j]
                half = case.dr[i] / 2
            else:
                area = np.pi * (case.rf[i + 1] ** 2 - case.rf[i] ** 2)
                half = case.dz[j] / 2
            faces.append((idx[j, i], j, i, j2, i2, area, half, kind, d))

    peq_cells = src.partial_pressure_pa(np.where(cav, T, 2000.0))
    x_v = np.clip(sum(peq_cells[s] for s in SPECIES) / P, 0.0, 0.9)
    p_out = {}
    front_rows = []
    for _ in range(max(1, picard)):
        p_out = {}
        fluxes = {}
        for s in SPECIES:
            D = diffusivity(s, T, P) / np.maximum(1e-3, 1.0 - x_v)
            g = D / (R_GAS * T)                         # mol/(m s Pa)
            diag = np.zeros(n)
            rhs = np.zeros(n)
            rows, cols, vals = [], [], []
            # east
            m = cav[:, :-1] & cav[:, 1:]
            A_e = (2 * np.pi * case.rf[None, 1:-1] * case.dz[:, None])
            R_e = case.dr[None, :-1] / (2 * g[:, :-1]) + case.dr[None, 1:] / (2 * g[:, 1:])
            G = (A_e / R_e)[m]
            aa, bb = idx[:, :-1][m], idx[:, 1:][m]
            rows += [aa, bb]; cols += [bb, aa]; vals += [-G, -G]
            np.add.at(diag, aa, G); np.add.at(diag, bb, G)
            # north
            m = cav[:-1, :] & cav[1:, :]
            A_n = (np.pi * (case.rf[1:] ** 2 - case.rf[:-1] ** 2))[None, :]
            R_n = case.dz[:-1, None] / (2 * g[:-1, :]) + case.dz[1:, None] / (2 * g[1:, :])
            G = (np.broadcast_to(A_n, R_n.shape) / R_n)[m]
            aa, bb = idx[:-1, :][m], idx[1:, :][m]
            rows += [aa, bb]; cols += [bb, aa]; vals += [-G, -G]
            np.add.at(diag, aa, G); np.add.at(diag, bb, G)
            bf = []
            for (k, j, i, j2, i2, area, half, kind, d) in faces:
                Ts = T[j2, i2]
                kHK = a / np.sqrt(2 * np.pi * MOLAR_MASS_KG_MOL[s] * R_GAS * Ts)
                peq = float(src.partial_pressure_pa(Ts)[s])
                gi = g[j, i] / half
                Gb = area / (1.0 / gi + 1.0 / kHK)
                diag[k] += Gb
                rhs[k] += Gb * peq
                bf.append((k, Gb, peq, gi, kHK, area))
            A = sp.csr_matrix((np.concatenate(vals) if vals else np.zeros(0), (np.concatenate(rows) if rows else np.zeros(0, int), np.concatenate(cols) if cols else np.zeros(0, int))), shape=(n, n)) + sp.diags(diag + 1e-30)
            p = spla.spsolve(A.tocsc(), rhs) if n > 1 else rhs / diag
            field = np.full((NZ, NR), np.nan)
            field[cav] = p
            p_out[s] = field
            fluxes[s] = [(Gb * (p[k] - peq), (p[k] * gi + kHK * peq) / (gi + kHK)) for (k, Gb, peq, gi, kHK, area) in bf]
        x_new = np.clip(sum(np.nan_to_num(p_out[s]) for s in SPECIES) / P, 0.0, 0.9)
        x_v = np.where(cav, 0.5 * x_v + 0.5 * x_new, x_v)

    # growth front and bookkeeping
    src_total = dep_total = 0.0
    for q, (k, j, i, j2, i2, area, half, kind, d) in enumerate(faces):
        J_species = {s: fluxes[s][q][0] / area for s in SPECIES}          # mol m⁻² s⁻¹, + = into the wall
        pf = {s: fluxes[s][q][1] for s in SPECIES}
        JC = sum(CARBON_ATOMS[s] * J_species[s] for s in SPECIES)
        if kind == "source":
            src_total -= JC * area
        elif kind == "crystal":
            dep_total += JC * area
            if d == "n":                                              # crystal above the cavity cell: the growth face
                Ts = float(T[j2, i2])
                peq = src.partial_pressure_pa(Ts)
                S = (pf["Si2C"] + 2 * pf["SiC2"]) / (peq["Si2C"] + 2 * peq["SiC2"])
                front_rows.append({"r_mm": float(case.rc[i] * 1e3), "z_mm": float(case.zf[j + 1] * 1e3), "T_K": Ts,
                                   "p_face": pf, "J": J_species, "J_C": JC, "sigma_v": float(S - 1.0),
                                   "rate_mm_h": float(JC * M_SIC / RHO_SIC * 1e3 * 3600.0), "i": int(i), "area_m2": float(area)})
    front_rows.sort(key=lambda r: r["r_mm"])
    return TransportResult(p_out, {"faces": front_rows}, x_v, src_total, dep_total)
