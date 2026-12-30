"""Graphite-buffered SiC source thermodynamics from Vallejos-Burgos et al. 2026.

This module is a compact tabulated reference implementation. It is not a full
JANAF/Rocabois/G4MP2 thermochemistry engine; it gives the reactor model a
defensible source-vapor backbone while preserving provenance and upgrade paths.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


DOMINANT_SPECIES = ("Si", "SiC2", "Si2C")


@dataclass(frozen=True)
class GraphiteBufferedPoint:
    temperature_k: float
    total_pressure_pa: float
    mole_fraction: dict[str, float]
    si_c_ratio: float

    @property
    def partial_pressure_pa(self) -> dict[str, float]:
        return {name: self.total_pressure_pa * frac for name, frac in self.mole_fraction.items()}


class GraphiteBufferedSiCSource:
    """Interpolated SiC(s)+C(graphite) source equilibrium table."""

    def __init__(self, points: list[GraphiteBufferedPoint] | None = None):
        self.points = points or default_vallejos_2026_points()
        self._temperature = np.array([p.temperature_k for p in self.points], dtype=float)
        self._log_total_pressure = np.log([p.total_pressure_pa for p in self.points])
        self._si_c_ratio = np.array([p.si_c_ratio for p in self.points], dtype=float)
        self._mole_fraction = {
            species: np.array([p.mole_fraction[species] for p in self.points], dtype=float)
            for species in DOMINANT_SPECIES
        }
        order = np.argsort(self._temperature)
        self._inv_t = 1.0 / self._temperature[order]
        self._log_partial = {
            species: np.log(np.maximum(np.exp(self._log_total_pressure[order]) * self._mole_fraction[species][order], 1.0e-300))
            for species in DOMINANT_SPECIES
        }
        self._log_total_sorted = self._log_total_pressure[order]

    @classmethod
    def from_registry(cls, registry) -> "GraphiteBufferedSiCSource":
        prefix = "source_thermodynamics_vallejos_2026"
        temperature = registry.value(f"{prefix}.table_temperature")
        total_pressure = registry.value(f"{prefix}.table_total_pressure")
        si = registry.value(f"{prefix}.table_mole_fraction_Si_percent")
        sic2 = registry.value(f"{prefix}.table_mole_fraction_SiC2_percent")
        si2c = registry.value(f"{prefix}.table_mole_fraction_Si2C_percent")
        ratio = registry.value(f"{prefix}.table_Si_over_C_atomic")
        points = [
            GraphiteBufferedPoint(
                temperature_k=t,
                total_pressure_pa=p_total,
                mole_fraction={"Si": x_si, "SiC2": x_sic2, "Si2C": x_si2c},
                si_c_ratio=r,
            )
            for t, p_total, x_si, x_sic2, x_si2c, r in zip(
                temperature, total_pressure, si, sic2, si2c, ratio, strict=True
            )
        ]
        return cls(points)

    def _vant_hoff(self, log_values, temperature_k):
        """Piecewise van't Hoff interpolation: ln p linear in 1/T between table points.

        Interpolating ln p linearly in T (the previous behaviour) misstates
        d ln p/dT by up to ~12 % between the 2200 K and 2473 K rows, which
        matters because seed supersaturation is set by few-kelvin differences.
        """
        x = 1.0 / np.asarray(temperature_k, dtype=float)
        # np.interp needs increasing x; 1/T decreases with T, so flip
        return np.interp(x, self._inv_t[::-1], np.asarray(log_values)[::-1])

    def total_pressure_pa(self, temperature_k: float) -> float:
        return float(np.exp(self._vant_hoff(self._log_total_sorted, temperature_k)))

    def mole_fraction(self, temperature_k: float) -> dict[str, float]:
        t = float(temperature_k)
        return {species: float(np.interp(t, self._temperature, values)) for species, values in self._mole_fraction.items()}

    def partial_pressure_pa(self, temperature_k) -> dict:
        """Equilibrium partial pressures over SiC + C(graphite); scalar or array T."""
        scalar = np.ndim(temperature_k) == 0
        out = {species: np.exp(self._vant_hoff(self._log_partial[species], temperature_k)) for species in DOMINANT_SPECIES}
        return {k: float(v) for k, v in out.items()} if scalar else out

    def carbon_carrier_pressure_pa(self, temperature_k):
        """p_Si2C + 2 p_SiC2: the carbon-weighted carrier pressure used by Fissel/Shiramomo S_eff."""
        p = self.partial_pressure_pa(temperature_k)
        return p["Si2C"] + 2.0 * p["SiC2"]

    def effective_supersaturation(self, local_partial_pressure_pa: dict, temperature_k):
        """S_eff = (p_Si2C + 2 p_SiC2) / (p0_Si2C + 2 p0_SiC2) at the local surface temperature."""
        num = np.asarray(local_partial_pressure_pa["Si2C"], dtype=float) + 2.0 * np.asarray(local_partial_pressure_pa["SiC2"], dtype=float)
        return num / self.carbon_carrier_pressure_pa(temperature_k)

    def carbon_supersaturation(self, source_temperature_k, local_temperature_k):
        """Upper bound on S_eff: source carbon-carrier pressure over the local equilibrium value.

        Growth is carbon-limited (Si is in excess), so this - not the Si ratio - is
        the relevant open-system driving force. Transport losses reduce it; see
        :func:`sic_pvt.surface_kinetics.transport_limited_supersaturation`.
        """
        return self.carbon_carrier_pressure_pa(source_temperature_k) / self.carbon_carrier_pressure_pa(local_temperature_k)

    def si_c_ratio(self, temperature_k: float) -> float:
        return float(np.interp(float(temperature_k), self._temperature, self._si_c_ratio))

    def silicon_supersaturation(self, source_temperature_k: float, local_temperature_k: float) -> float:
        """Si-only ratio, kept for backward compatibility. Prefer :meth:`carbon_supersaturation`."""
        p_source = self.partial_pressure_pa(source_temperature_k)["Si"]
        p_local_eq = self.partial_pressure_pa(local_temperature_k)["Si"]
        return p_source / p_local_eq


def default_vallejos_2026_points() -> list[GraphiteBufferedPoint]:
    """Selected Table-2 points. Mole fractions are stored as fractions."""

    rows = [
        (1500.0, 9.0e-6, 99.6, 0.2, 0.2, 190.0),
        (1800.0, 8.98e-3, 97.4, 1.4, 1.2, 24.9),
        (2000.0, 0.290, 93.1, 3.9, 2.9, 9.56),
        (2200.0, 5.18, 85.6, 8.2, 5.6, 4.67),
        (2473.0, 136.2, 70.67, 16.95, 10.47, 2.42),
        (2600.0, 513.0, 62.8, 21.5, 12.7, 1.96),
        (2800.0, 3396.0, 50.8, 28.3, 15.7, 1.55),
        (3000.0, 18290.0, 40.1, 33.9, 17.9, 1.34),
    ]
    return [
        GraphiteBufferedPoint(
            temperature_k=t,
            total_pressure_pa=p_total,
            mole_fraction={"Si": si / 100.0, "SiC2": sic2 / 100.0, "Si2C": si2c / 100.0},
            si_c_ratio=ratio,
        )
        for t, p_total, si, sic2, si2c, ratio in rows
    ]
