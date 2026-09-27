"""Burton-Cabrera-Frank terrace concentration models."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class SurfaceDiffusionParameters:
    D_surface_m2_s: float
    tau_residence_s: float | None = None

    @property
    def diffusion_length_m(self) -> float | None:
        if self.tau_residence_s is None:
            return None
        return float(np.sqrt(self.D_surface_m2_s * self.tau_residence_s))


def perfect_sink_profile(x_m, terrace_width_m: float, flux_m2_s: float, D_surface_m2_s: float, n_step: float = 0.0):
    """Steady profile for D d2n/dx2 + F = 0 and n(0)=n(L)=n_step."""

    x = np.asarray(x_m, dtype=float)
    L = float(terrace_width_m)
    return n_step + flux_m2_s * x * (L - x) / (2.0 * D_surface_m2_s)


def perfect_sink_center_buildup(terrace_width_m: float, flux_m2_s: float, D_surface_m2_s: float) -> float:
    return (
        np.asarray(flux_m2_s, dtype=float)
        * np.asarray(terrace_width_m, dtype=float) ** 2
        / (8.0 * np.asarray(D_surface_m2_s, dtype=float))
    )


@dataclass
class StepRelaxationState:
    L_eff_m: float
    tau_step_s: float

    def step(self, L_eq_m: float, dt_s: float) -> float:
        self.L_eff_m += (float(L_eq_m) - self.L_eff_m) * float(dt_s) / self.tau_step_s
        return self.L_eff_m
