"""Yang-style heterogeneous seed-edge nucleation guardrail diagnostics."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .constants import K_B


@dataclass(frozen=True)
class EdgeNucleationParameters:
    gamma_J_m2: float
    molecular_volume_m3: float
    geometry_factor: float
    prefactor_s: float

    def delta_g_j(self, temperature_k: float, alpha: float) -> float:
        if alpha <= 1.0:
            raise ValueError("Supersaturation alpha must exceed 1 for nucleation.")
        return K_B * temperature_k * np.log(alpha)

    def critical_radius_m(self, temperature_k: float, alpha: float) -> float:
        return 2.0 * self.gamma_J_m2 * self.molecular_volume_m3 / self.delta_g_j(temperature_k, alpha)

    def formation_work_j(self, temperature_k: float, alpha: float) -> float:
        dg_v = self.delta_g_j(temperature_k, alpha) / self.molecular_volume_m3
        return self.geometry_factor * 16.0 * np.pi * self.gamma_J_m2**3 / (3.0 * dg_v**2)

    def frequency_s(self, temperature_k: float, alpha: float) -> float:
        return self.prefactor_s * np.exp(-self.formation_work_j(temperature_k, alpha) / (K_B * temperature_k))
