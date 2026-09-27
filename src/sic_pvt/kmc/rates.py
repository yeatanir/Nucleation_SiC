"""KMC rate expressions."""

from __future__ import annotations

import numpy as np

from sic_pvt.constants import K_B_EV


def arrhenius_rate(prefactor_s: float, barrier_eV: float, temperature_k: float) -> float:
    return float(prefactor_s) * float(np.exp(-float(barrier_eV) / (K_B_EV * float(temperature_k))))


def detailed_balance_reverse_rate(forward_rate: float, delta_g_eV: float, temperature_k: float) -> float:
    return float(forward_rate) * float(np.exp(delta_g_eV / (K_B_EV * float(temperature_k))))
