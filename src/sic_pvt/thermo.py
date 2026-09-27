"""Thermal helper functions."""

from __future__ import annotations

from .constants import K_B, K_B_EV


def kbt_joule(temperature_k: float) -> float:
    return K_B * float(temperature_k)


def kbt_ev(temperature_k: float) -> float:
    return K_B_EV * float(temperature_k)


def equilibrium_partial_pressure_pa(delta_g_j_mol: float, temperature_k: float, standard_pressure_pa: float = 1.0e5) -> float:
    """Return p = p0 exp(-Delta_r G / RT) for a unit-activity condensed reference."""

    gas_constant = K_B * 6.02214076e23
    return float(standard_pressure_pa) * __import__("math").exp(-float(delta_g_j_mol) / (gas_constant * float(temperature_k)))
