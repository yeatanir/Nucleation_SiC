"""Time-dependent furnace recipe handling."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import yaml


@dataclass(frozen=True)
class PressureFit:
    A_torr: float
    tau_min: float
    r2_log: float


@dataclass(frozen=True)
class Recipe:
    name: str
    t_min: np.ndarray
    pressure_torr: np.ndarray
    temperature_c: np.ndarray | None = None
    warnings: tuple[str, ...] = ()

    @classmethod
    def from_current_yaml(cls, path: str | Path) -> "Recipe":
        with Path(path).open("r", encoding="utf-8") as handle:
            data = yaml.safe_load(handle)
        ramp = data["main_nucleation_control_ramp"]
        points = ramp["points"]
        warnings = [data.get("meta", {}).get("warning", "")]
        warnings.extend(ramp.get("notes", []))
        t = np.array([p["t_min"] for p in points], dtype=float)
        p = np.array([p["pressure_Torr"] for p in points], dtype=float)
        temp = np.full_like(t, float(ramp["temperature_C_approx"]))
        return cls("current", t, p, temp, tuple(w for w in warnings if w))

    def pressure_at(self, t_min):
        return np.interp(t_min, self.t_min, self.pressure_torr)

    def fit_exponential(self) -> PressureFit:
        if np.any(self.pressure_torr <= 0):
            raise ValueError("Pressure values must be positive for log-linear fit.")
        slope, intercept = np.polyfit(self.t_min, np.log(self.pressure_torr), 1)
        fitted = intercept + slope * self.t_min
        residual = np.log(self.pressure_torr) - fitted
        total = np.log(self.pressure_torr) - np.mean(np.log(self.pressure_torr))
        r2 = 1.0 - float(np.sum(residual**2) / np.sum(total**2))
        return PressureFit(A_torr=float(np.exp(intercept)), tau_min=float(-1.0 / slope), r2_log=r2)


def exponential_recipe(
    name: str,
    start_torr: float,
    end_torr: float,
    duration_min: float,
    tau_min: float,
    n_points: int = 241,
    temperature_c: float = 2046.0,
) -> Recipe:
    t = np.linspace(0.0, duration_min, n_points)
    raw = np.exp(-t / tau_min)
    pressure = end_torr + (start_torr - end_torr) * (raw - raw[-1]) / (raw[0] - raw[-1])
    return Recipe(name, t, pressure, np.full_like(t, temperature_c))


def linear_drop_recipe(
    name: str,
    start_torr: float,
    end_torr: float,
    drop_duration_min: float,
    total_duration_min: float,
    n_points: int = 241,
    temperature_c: float = 2046.0,
) -> Recipe:
    t = np.linspace(0.0, total_duration_min, n_points)
    pressure = np.where(
        t <= drop_duration_min,
        start_torr + (end_torr - start_torr) * t / drop_duration_min,
        end_torr,
    )
    return Recipe(name, t, pressure, np.full_like(t, temperature_c))


def log_linear_drop_recipe(
    name: str,
    start_torr: float,
    end_torr: float,
    total_duration_min: float,
    n_points: int = 241,
    temperature_c: float = 2046.0,
) -> Recipe:
    """Pressure ramp linear in log(P), equivalent to an exponential endpoint fit."""

    t = np.linspace(0.0, total_duration_min, n_points)
    log_p = np.linspace(np.log(start_torr), np.log(end_torr), n_points)
    return Recipe(name, t, np.exp(log_p), np.full_like(t, temperature_c))


def recipe_alternatives(current: Recipe) -> dict[str, Recipe]:
    fit = current.fit_exponential()
    start = float(current.pressure_torr[0])
    end = float(current.pressure_torr[-1])
    duration = float(current.t_min[-1])
    temp = float(current.temperature_c[0]) if current.temperature_c is not None else 2046.0
    return {
        "current": current,
        "instant_drop": linear_drop_recipe("instant_drop", start, end, 3.0, duration, temperature_c=temp),
        "linear_pressure_delayed": linear_drop_recipe(
            "linear_pressure_delayed", start, end, duration, duration, temperature_c=temp
        ),
        "log_linear_pressure": log_linear_drop_recipe("log_linear_pressure", start, end, duration, temperature_c=temp),
        "tau_half": exponential_recipe("tau_half", start, end, duration, fit.tau_min / 2.0, temperature_c=temp),
        "tau_double": exponential_recipe("tau_double", start, end, duration, fit.tau_min * 2.0, temperature_c=temp),
        "no_2torr_hold": current,
        "slow_5h": exponential_recipe("slow_5h", start, end, 300.0, fit.tau_min * 300.0 / duration, temperature_c=temp),
    }
