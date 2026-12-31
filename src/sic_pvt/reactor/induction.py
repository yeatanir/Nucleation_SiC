"""Axisymmetric time-harmonic induction heating.

Solves for the flux function ψ = r·A_φ on an r–z grid extended well beyond the coil:

    −∂_r((1/r) ∂_r ψ) − ∂_z((1/r) ∂_z ψ) + jωμ₀σ ψ / r = μ₀ J_φ

with ψ = 0 on the axis and on the far boundary. Finite volumes; the radial face coefficient
2Δz/(r₂² − r₁²) is exact for a constant (1/r)∂_rψ, which keeps the first cell next to the axis
accurate. Joule heat q = ½σω²|ψ/r|². Coil turns are current-carrying rectangles (each turn carries
the same current), deposited on the grid by area overlap, so the coil can be moved without
regridding. Only the *distribution* of heat is used by the thermal model: the absolute power
comes from the generator power × efficiency, as in the furnace controller.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .materials import electrical_conductivity

MU0 = 4e-7 * np.pi


def _extend(faces, lo, hi, h_edge, ratio=1.35):
    faces = list(faces)
    h = h_edge
    while faces[-1] < hi:
        h *= ratio
        faces.append(faces[-1] + h)
    h = h_edge
    head = []
    x = faces[0]
    while x > lo:
        h *= ratio
        x -= h
        head.append(x)
    return np.array(head[::-1] + faces)


def coil_turns(cg) -> list[list[tuple[float, float, float, float]]]:
    """Each coil turn as a list of rectangles (cells), grouped by region."""
    grid = cg.grid
    out = []
    for rid, mat in sorted(cg.region_material.items()):
        if mat != "coil":
            continue
        J, I = np.nonzero(grid.region == rid)
        out.append([(grid.rf[i], grid.zf[j], grid.rf[i + 1], grid.zf[j + 1]) for j, i in zip(J, I)])
    return out


@dataclass
class InductionField:
    rf: np.ndarray
    zf: np.ndarray
    psi: np.ndarray                 # complex (NZe, NRe)
    q: np.ndarray                   # W/m³ per (A turn current)² on the extended grid
    weights: np.ndarray             # (NZ, NR) fraction of the load power per thermal-grid cell (active cells)
    power_per_amp2: float           # W/A² absorbed in active cells
    offset: tuple[int, int]         # (j0, i0) of the thermal grid inside the extended grid


def solve_induction(cg, T, frequency_hz: float, shift_mm: float = 0.0, active=None) -> InductionField:
    grid = cg.grid
    rf0, zf0 = grid.rf, grid.zf
    NZ, NR = grid.shape
    turns = coil_turns(cg)
    if not turns:
        raise ValueError("no coil turns in the furnace spec")
    r_coil = max(r1 for t in turns for (_, _, r1, _) in t)
    height = zf0[-1] - zf0[0]
    rf = _extend(rf0, 0.0, max(3.0 * r_coil, rf0[-1] + 1.5 * height), rf0[-1] - rf0[-2])
    rf = rf[rf >= 0.0]
    zf = _extend(zf0, zf0[0] - 1.5 * height, zf0[-1] + 1.5 * height, zf0[-1] - zf0[-2])
    i0 = int(np.argmin(np.abs(rf - rf0[0])))
    j0 = int(np.argmin(np.abs(zf - zf0[0])))
    NRe, NZe = len(rf) - 1, len(zf) - 1
    rc = 0.5 * (rf[1:] + rf[:-1]) * 1e-3
    zc = 0.5 * (zf[1:] + zf[:-1]) * 1e-3
    dr = np.diff(rf) * 1e-3
    dz = np.diff(zf) * 1e-3

    # conductivity on the extended grid
    sigma = np.zeros((NZe, NRe))
    act = cg.active if active is None else active
    sig_in = np.zeros((NZ, NR))
    for key in set(cg.material[act].ravel()):
        m = (cg.material == key) & act
        sig_in[m] = electrical_conductivity(key, np.asarray(T)[m])
    sigma[j0:j0 + NZ, i0:i0 + NR] = sig_in

    # current density: 1 A per turn
    Jsrc = np.zeros((NZe, NRe))
    for turn in turns:
        area = sum((r1 - r0) * (z1 - z0) for r0, z0, r1, z1 in turn) * 1e-6
        for r0, z0, r1, z1 in turn:
            _deposit(Jsrc, rf, zf, r0, z0 + shift_mm, r1, z1 + shift_mm, 1.0 / area)

    omega = 2 * np.pi * frequency_hz
    N = NZe * NRe
    idx = np.arange(N).reshape(NZe, NRe)
    rows, cols, vals = [], [], []
    diag = np.zeros(N, complex)
    # radial faces
    Gr = 2.0 * dz[:, None] / (rc[None, 1:] ** 2 - rc[None, :-1] ** 2)          # (NZe, NRe-1)
    a, b = idx[:, :-1].ravel(), idx[:, 1:].ravel()
    g = Gr.ravel()
    rows += [a, b]; cols += [b, a]; vals += [-g, -g]
    np.add.at(diag, a, g); np.add.at(diag, b, g)
    diag[idx[:, 0]] += 2.0 * dz / rc[0] ** 2                                    # axis, ψ = 0
    diag[idx[:, -1]] += 2.0 * dz / ((rf[-1] * 1e-3) ** 2 - rc[-1] ** 2)         # far radius, ψ = 0
    # axial faces
    Gz = (dr / rc)[None, :] / (zc[1:, None] - zc[:-1, None])
    a, b = idx[:-1, :].ravel(), idx[1:, :].ravel()
    g = Gz.ravel()
    rows += [a, b]; cols += [b, a]; vals += [-g, -g]
    np.add.at(diag, a, g); np.add.at(diag, b, g)
    diag[idx[0, :]] += (dr / rc) / (dz[0] / 2)
    diag[idx[-1, :]] += (dr / rc) / (dz[-1] / 2)
    diag += (1j * omega * MU0 * sigma * (dr[None, :] * dz[:, None]) / rc[None, :]).ravel()
    A = sp.csr_matrix((np.concatenate(vals).astype(complex), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
    A = A + sp.diags(diag)
    rhs = (MU0 * Jsrc * dr[None, :] * dz[:, None]).ravel().astype(complex)
    psi = spla.spsolve(A.tocsc(), rhs).reshape(NZe, NRe)
    Aphi = psi / rc[None, :]
    q = 0.5 * sigma * omega ** 2 * np.abs(Aphi) ** 2
    vol = np.pi * ((rf[1:] * 1e-3) ** 2 - (rf[:-1] * 1e-3) ** 2)[None, :] * dz[:, None]
    Pc = (q * vol)[j0:j0 + NZ, i0:i0 + NR] * act
    tot = float(Pc.sum())
    w = Pc / tot if tot > 0 else Pc
    return InductionField(rf, zf, psi, q, w, tot, (j0, i0))


def _deposit(J, rf, zf, r0, z0, r1, z1, value):
    i_lo = max(0, int(np.searchsorted(rf, r0, side="right")) - 1)
    i_hi = min(len(rf) - 1, int(np.searchsorted(rf, r1, side="left")))
    j_lo = max(0, int(np.searchsorted(zf, z0, side="right")) - 1)
    j_hi = min(len(zf) - 1, int(np.searchsorted(zf, z1, side="left")))
    for j in range(j_lo, j_hi):
        oz = max(0.0, min(z1, zf[j + 1]) - max(z0, zf[j]))
        if oz <= 0:
            continue
        for i in range(i_lo, i_hi):
            orr = max(0.0, min(r1, rf[i + 1]) - max(r0, rf[i]))
            if orr <= 0:
                continue
            J[j, i] += value * (orr * oz) / ((rf[i + 1] - rf[i]) * (zf[j + 1] - zf[j]))
