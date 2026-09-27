"""Reduced PVT gas transport model with explicit species bookkeeping."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np


@dataclass(frozen=True)
class Species:
    name: str
    molecular_mass_kg_mol: float
    stoichiometry: dict[str, int]
    equilibrium_pressure_model: str = "sensitivity"
    transport_model: str = "inverse_Ar_pressure"


SI = Species("Si", 28.0855e-3, {"Si": 1, "C": 0})
SIC2 = Species("SiC2", (28.0855 + 2 * 12.011) * 1e-3, {"Si": 1, "C": 2})
SI2C = Species("Si2C", (2 * 28.0855 + 12.011) * 1e-3, {"Si": 2, "C": 1})
DEFAULT_SPECIES = (SI, SI2C, SIC2)


def unity_modifier(*_args, **_kwargs) -> float:
    return 1.0


@dataclass(frozen=True)
class InversePressureTransport:
    reference_pressure_torr: float
    reference_flux: dict[str, float]
    temperature_modifier: Callable[..., float] = unity_modifier
    source_modifier: Callable[..., float] = unity_modifier

    def species_fluxes(self, pressure_torr, *, Ts=None, Tseed=None, source_state=None) -> dict[str, np.ndarray]:
        pressure = np.asarray(pressure_torr, dtype=float)
        if np.any(pressure <= 0):
            raise ValueError("Ar pressure must be positive.")
        gt = self.temperature_modifier(Ts, Tseed)
        gs = self.source_modifier(source_state)
        return {
            species: float(j_ref) * gt * gs * (self.reference_pressure_torr / pressure)
            for species, j_ref in self.reference_flux.items()
        }


@dataclass(frozen=True)
class RegimeAwarePressureTransport:
    """Pressure factor with an explicit diffusive window.

    Below `diffusive_transition_torr`, binary-diffusion scaling uses D ~ 1/P.
    Above that threshold, convection/continuum effects are not resolved here.
    The default therefore returns NaN for the high-pressure segment instead of
    silently extending the diffusive law to 600 Torr.
    """

    diffusive_transition_torr: float = 20.0
    high_pressure_factor: float | None = None

    def pressure_factor(self, pressure_torr):
        pressure = np.asarray(pressure_torr, dtype=float)
        if np.any(pressure <= 0):
            raise ValueError("Ar pressure must be positive.")
        factor = self.diffusive_transition_torr / pressure
        high = pressure > self.diffusive_transition_torr
        if self.high_pressure_factor is None:
            factor = np.asarray(factor, dtype=float)
            factor[high] = np.nan
        else:
            factor = np.asarray(factor, dtype=float)
            factor[high] = float(self.high_pressure_factor)
        return factor

    def species_fluxes(self, pressure_torr, source_partial_pressure_pa: dict[str, float]) -> dict[str, np.ndarray]:
        factor = self.pressure_factor(pressure_torr)
        return {species: float(p_i) * factor for species, p_i in source_partial_pressure_pa.items()}


def elemental_fluxes(species_fluxes: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    si = species_fluxes.get("Si", 0.0) + species_fluxes.get("SiC2", 0.0) + 2.0 * species_fluxes.get("Si2C", 0.0)
    c = 2.0 * species_fluxes.get("SiC2", 0.0) + species_fluxes.get("Si2C", 0.0)
    ratio = np.divide(si, c, out=np.full_like(np.asarray(si, dtype=float), np.nan), where=np.asarray(c, dtype=float) != 0)
    return {"J_Si_elem": si, "J_C_elem": c, "SiC_ratio_gas": ratio}


def carbon_limited_sic_flux(elemental: dict[str, np.ndarray]) -> np.ndarray:
    """Stoichiometric SiC-unit flux limited by the scarcer elemental arrival."""

    return np.minimum(elemental["J_Si_elem"], elemental["J_C_elem"])
