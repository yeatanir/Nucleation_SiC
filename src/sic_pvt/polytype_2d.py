"""2D polytype nucleation helpers from Shiramomo/Kakimoto-style theory.

Shiramomo et al. 2014 uses Markov-Kaischew 2D nucleation theory with
Fissel's effective supersaturation definition. The 2014 paper is dopant-focused;
the no-dopant 2012 Shiramomo paper and 2011 Kakimoto paper are still needed for
production 4H/6H C-face parameters.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .constants import K_B


@dataclass(frozen=True)
class MarkovKaischew2DParameters:
    first_neighbor_distance_m: float
    layer_surface_energy_j_m2: float
    interface_energy_j_m2: float
    substrate_surface_energy_j_m2: float

    @property
    def surface_energy_excess_j_m2(self) -> float:
        return self.layer_surface_energy_j_m2 + self.interface_energy_j_m2 - self.substrate_surface_energy_j_m2

    def effective_driving_force_j(self, delta_mu_j) -> np.ndarray:
        area = np.sqrt(3.0) * self.first_neighbor_distance_m**2 / 2.0
        return np.asarray(delta_mu_j, dtype=float) - area * self.surface_energy_excess_j_m2

    def barrier_proxy_j(self, delta_mu_j) -> np.ndarray:
        """Equation-1 algebraic barrier proxy for relative sensitivity only."""

        effective = self.effective_driving_force_j(delta_mu_j)
        return np.divide(
            4.0 * self.first_neighbor_distance_m * self.layer_surface_energy_j_m2**2,
            effective,
            out=np.full_like(effective, np.inf, dtype=float),
            where=effective > 0.0,
        )


def fissel_effective_supersaturation(p_si2c, p_sic2, p0_si2c, p0_sic2) -> np.ndarray:
    numerator = np.asarray(p_si2c, dtype=float) + 2.0 * np.asarray(p_sic2, dtype=float)
    denominator = np.asarray(p0_si2c, dtype=float) + 2.0 * np.asarray(p0_sic2, dtype=float)
    return numerator / denominator


def delta_mu_from_effective_supersaturation(temperature_k: float, s_eff) -> np.ndarray:
    s = np.asarray(s_eff, dtype=float)
    if np.any(s <= 0.0):
        raise ValueError("Effective supersaturation must be positive.")
    return K_B * float(temperature_k) * np.log(s)


def softmax_polytype_probabilities(barrier_kbt: dict[str, float]) -> dict[str, float]:
    names = list(barrier_kbt)
    scores = -np.array([barrier_kbt[name] for name in names], dtype=float)
    scores -= np.max(scores)
    weights = np.exp(scores)
    weights /= np.sum(weights)
    return dict(zip(names, weights, strict=True))
