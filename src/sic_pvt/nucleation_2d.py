"""Classical 2D terrace-island nucleation models."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .constants import K_B


@dataclass(frozen=True)
class TwoDNucleationParameters:
    polytype: str
    beta_J_m: float
    omega_2d_m2: float
    prefactor_m2_s: float

    def critical_radius_m(self, delta_mu_j: float) -> float:
        return self.beta_J_m * self.omega_2d_m2 / float(delta_mu_j)

    def barrier_j(self, delta_mu_j: float) -> float:
        return np.pi * self.beta_J_m**2 * self.omega_2d_m2 / float(delta_mu_j)

    def rate_m2_s(self, delta_mu_j: float, temperature_k: float) -> float:
        return self.prefactor_m2_s * np.exp(-self.barrier_j(delta_mu_j) / (K_B * temperature_k))


def chemical_potential_from_supersaturation(temperature_k: float, supersaturation) -> np.ndarray:
    s = np.asarray(supersaturation, dtype=float)
    if np.any(s <= 0):
        raise ValueError("Supersaturation must be positive.")
    return K_B * temperature_k * np.log(s)


def integrated_hazard(time_s, rate_m2_s, active_area_m2) -> float:
    t = np.asarray(time_s, dtype=float)
    rate = np.asarray(rate_m2_s, dtype=float)
    area = np.asarray(active_area_m2, dtype=float)
    return float(np.trapezoid(rate * area, t))


def probability_from_hazard(hazard: float) -> float:
    return float(1.0 - np.exp(-hazard))
