"""Vicinal 4H-SiC geometry helpers."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class VicinalSurface:
    bilayer_height_m: float
    offcut_rad: float
    offcut_azimuth: str | None = None

    def terrace_width_m(self, m_BL=1.0):
        return np.asarray(m_BL, dtype=float) * self.bilayer_height_m / np.tan(self.offcut_rad)

    def terrace_distribution_m(self, multipliers, probabilities=None):
        widths = self.terrace_width_m(np.asarray(multipliers, dtype=float))
        if probabilities is None:
            probabilities = np.ones_like(widths) / len(widths)
        probabilities = np.asarray(probabilities, dtype=float)
        probabilities = probabilities / probabilities.sum()
        return widths, probabilities


def bunching_index(widths_m) -> float:
    widths = np.asarray(widths_m, dtype=float)
    return float(np.std(widths) / np.mean(widths))
