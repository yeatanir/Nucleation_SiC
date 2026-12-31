"""Reference relations from Ramadan et al., J. Cryst. Growth 693 (2026) 128724, evaluated with our thermodynamics.

Used by ``scripts/leoben_benchmark.py`` and the tests: the 1-D activity model (Eq. 35-38, after Ma et al. 2002),
the Kaldis-Piechotka diffusivity (Eq. 15) and the EPP law (Eq. 31).
"""
from __future__ import annotations

import numpy as np

from ..source_thermodynamics import GraphiteBufferedSiCSource
from .transport import p_si_liquid

SRC = GraphiteBufferedSiCSource()


def kaldis(T, P):
    """Eq. 15, m²/s."""
    return 5e-6 * (T / 273.0) ** 1.8 * (1e5 / P)


def epp(T):
    """Eq. 31, Pa: p*_SiC2 = p*_Si in the equal-partial-pressure model."""
    return np.exp(30.77 - 6.71e4 / T)


def a_si_1d(Ts, Tc, P=None):
    """Leoben 1-D model with our thermo. Source C-rich (a_C = 1); seed a_C from equal Si and SiC2 fluxes.
    p*_Si(s) = pSi_eq(Ts)/a_C, p*_SiC2(s) = pSiC2_eq(Ts) a_C. Diffusion: Eq. 35; Stefan flow: Eq. 37."""
    ps, pc = SRC.partial_pressure_pa(Ts), SRC.partial_pressure_pa(Tc)
    A, B, C1, C2 = ps["Si"], ps["SiC2"], pc["Si"], pc["SiC2"]
    if P is None:                                       # C2 - B a = C1 - A/a  ->  B a^2 + (C1 - C2) a - A = 0
        aC = (-(C1 - C2) + np.sqrt((C1 - C2) ** 2 + 4 * A * B)) / (2 * B)
    else:                                               # (P - 2B a)(P - 2C1) = (P - 2A/a)(P - 2C2)
        qa, qb, qc = 2 * B * (P - 2 * C1), P * (P - 2 * C2) - P * (P - 2 * C1), -2 * A * (P - 2 * C2)
        aC = (-qb + np.sqrt(qb * qb - 4 * qa * qc)) / (2 * qa)
    aC = float(np.clip(aC, A / p_si_liquid(Ts), 1.0))
    return A / p_si_liquid(Ts) / aC, aC


def rate_1d(Ts, Tc, L, P):
    """Eq. 30/34: G = 2 M/rho J_SiC2, J = D Δp*/(L R T_avg), Kaldis D (as in the paper)."""
    _, aC = a_si_1d(Ts, Tc)
    Tm = 0.5 * (Ts + Tc)
    dp = SRC.partial_pressure_pa(Tc)["SiC2"] - SRC.partial_pressure_pa(Ts)["SiC2"] * aC
    J = kaldis(Tm, P) * dp / (L * 8.314 * Tm)
    return 2 * 40.0962e-3 / 3210.0 * J * 1e3 * 3600.0
