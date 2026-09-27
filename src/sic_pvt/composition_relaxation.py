"""Tairov near-interface composition-relaxation diagnostics.

These diffusivities are composition/self-diffusion-like relaxation parameters
near the growth front. They are not terrace adatom surface diffusivities.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .units import velocity_mps_to_mmh


@dataclass(frozen=True)
class CompositionRelaxationParameters:
    D_comp_C_m2_s: float
    D_comp_Si_m2_s: float
    delta_comp_m: float

    def diffusion_velocity_mps(self, species: str) -> float:
        return self.diffusivity(species) / self.delta_comp_m

    def diffusion_velocity_mmh(self, species: str) -> float:
        return velocity_mps_to_mmh(self.diffusion_velocity_mps(species))

    def tau_s(self, species: str) -> float:
        return self.delta_comp_m**2 / self.diffusivity(species)

    def chi(self, species: str, growth_velocity_mps) -> np.ndarray:
        return np.asarray(growth_velocity_mps, dtype=float) * self.delta_comp_m / self.diffusivity(species)

    def diffusivity(self, species: str) -> float:
        key = species.lower()
        if key == "c":
            return self.D_comp_C_m2_s
        if key == "si":
            return self.D_comp_Si_m2_s
        raise ValueError(f"Unknown composition species: {species}")


def relaxation_rhs(X, X_eq, tau_s, arrival=0.0, incorporation=0.0):
    return (X_eq - X) / tau_s + arrival - incorporation


def explicit_relaxation_step(X, X_eq, tau_s, dt_s, arrival=0.0, incorporation=0.0):
    return X + dt_s * relaxation_rhs(X, X_eq, tau_s, arrival, incorporation)
