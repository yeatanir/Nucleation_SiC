"""Small explicit unit-conversion helpers.

The package uses SI internally. These helpers are intentionally limited to the
units present in the supplied registry and Sprint-1 configs.
"""

from __future__ import annotations

import math
from collections.abc import Sequence


_LENGTH_TO_M = {
    "m": 1.0,
    "cm": 1.0e-2,
    "mm": 1.0e-3,
    "micrometer": 1.0e-6,
    "um": 1.0e-6,
    "nm": 1.0e-9,
    "angstrom": 1.0e-10,
}

_TIME_TO_S = {
    "s": 1.0,
    "sec": 1.0,
    "min": 60.0,
    "h": 3600.0,
}

_PRESSURE_TO_PA = {
    "Pa": 1.0,
    "Torr": 133.32236842105263,
}


def _map_value(value, scale: float):
    if isinstance(value, Sequence) and not isinstance(value, (str, bytes)):
        return [float(v) * scale for v in value]
    return float(value) * scale


def to_si(value, units: str):
    """Convert a scalar or list to SI for supported registry units."""

    if units in ("dimensionless", "categorical", "crystallographic_direction"):
        return value
    if units == "percent":
        return _map_value(value, 1.0e-2)
    if units in _LENGTH_TO_M:
        return _map_value(value, _LENGTH_TO_M[units])
    if units in _TIME_TO_S:
        return _map_value(value, _TIME_TO_S[units])
    if units in _PRESSURE_TO_PA:
        return _map_value(value, _PRESSURE_TO_PA[units])
    if units == "degree":
        return _map_value(value, math.pi / 180.0)
    if units == "degC":
        if isinstance(value, Sequence) and not isinstance(value, (str, bytes)):
            return [float(v) + 273.15 for v in value]
        return float(value) + 273.15
    if units == "degC/cm":
        return _map_value(value, 100.0)
    if units == "cm2/s":
        return _map_value(value, 1.0e-4)
    if units == "J/m2":
        return _map_value(value, 1.0)
    if units == "kJ/mol":
        return _map_value(value, 1.0e3)
    if units == "mm/h":
        return _map_value(value, 1.0e-3 / 3600.0)
    if units == "micrometer/h":
        return _map_value(value, 1.0e-6 / 3600.0)
    if units == "1/s":
        return _map_value(value, 1.0)
    if units == "K":
        return _map_value(value, 1.0)
    if units == "eV":
        return _map_value(value, 1.0)
    if units == "SiC_units_per_s_per_mm2":
        return _map_value(value, 1.0e6)
    raise ValueError(f"Unsupported units: {units}")


def celsius_to_kelvin(value_c: float) -> float:
    return float(value_c) + 273.15


def pressure_torr_to_pa(value_torr: float) -> float:
    return float(value_torr) * _PRESSURE_TO_PA["Torr"]


def pressure_pa_to_torr(value_pa: float) -> float:
    return float(value_pa) / _PRESSURE_TO_PA["Torr"]


def velocity_mps_to_mmh(value_mps: float) -> float:
    return float(value_mps) * 1000.0 * 3600.0
