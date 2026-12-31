"""Material library for the furnace model (SI units, T in K).

Sources (same as Growth Studio 5, where they were calibrated against furnace log 1794906604):
  graphite, cp, insulation: Chen et al., Mater. Adv. 7, 1311 (2026), Table S1
  soft felt k(T): Klein et al., J. Cryst. Growth 222, 832 (2001), Table 3 and Eq. A.4b
  powder bed: Q.S. Chen et al., J. Cryst. Growth 230, 239 (2001)
  graphite resistivity: SGL R6510 data sheet (13 µΩ·m at room temperature)
Electrical conductivities of felt, powder and crystal are order-of-magnitude priors (they barely
heat at 5–20 kHz; the crucible graphite takes the induction power).

A material is identified by a short key used in furnace specs. ``kind`` is one of
solid | porous | gas | coil | ambient | cold.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable

import numpy as np

SIGMA_SB = 5.670374419e-8
KB = 1.380649e-23


def k_argon(T):
    return 0.0177 * (np.asarray(T, float) / 300.0) ** 0.72


def k_graphite(T):
    return 125868.0 / (np.asarray(T, float) + 165.9)


def cp_graphite(T):
    return 1950.0 * (1.0 - np.exp(-np.asarray(T, float) / 620.0))


_KLEIN = np.array([0.25, 0.30, 0.35, 0.39, 0.45, 0.50, 0.67, 0.82, 0.95])


def k_felt_klein(T):
    T = np.asarray(T, float)
    u = np.clip((T - 673.0) / 200.0, 0.0, 8.0)
    i = np.minimum(7, np.floor(u)).astype(int)
    mid = _KLEIN[i] + (_KLEIN[i + 1] - _KLEIN[i]) * (u - i)
    low = 0.25 * np.sqrt(np.maximum(300.0, T) / 673.0)
    high = -0.74475 + 7.5e-4 * T
    return np.where(T <= 673.0, low, np.where(T >= 2273.0, high, mid))


def k_felt_chen(T):
    T = np.asarray(T, float)
    return 2.16e-9 * T * T - 1.43e-5 * T + 0.367


def k_sic(T):
    return 451700.0 * np.asarray(T, float) ** -1.29


def cp_sic(T):
    return 1350.0 * (1.0 - np.exp(-np.asarray(T, float) / 520.0))


def felt_pore_gas_k(T, p_pa, pore_mm):
    """Gas conduction in felt pores with Knudsen suppression, k_Ar/(1 + 2β λ/d), β≈1.6."""
    T = np.asarray(T, float)
    lam = KB * T / (np.sqrt(2.0) * np.pi * 1.3e-19 * max(1.0, float(p_pa)))
    return k_argon(T) / (1.0 + 3.2 * lam / (pore_mm * 1e-3))


def sigma_graphite(T):
    T = np.asarray(T, float)
    rho = 13e-6 * (1.0 - 0.25 * np.clip((T - 300.0) / 2200.0, 0.0, 1.0))
    return 1.0 / rho


@dataclass(frozen=True)
class Material:
    key: str
    label: str
    kind: str
    rho: float                      # kg/m³
    emissivity: float = 0.8
    color: str = "#888888"
    sigma_e: Callable | float = 0.0  # S/m, function of T or constant
    note: str = ""


MATERIALS: dict[str, Material] = {m.key: m for m in [
    Material("gas", "Argon (gas)", "gas", 0.5, 0.0, "#f4f1ea", 0.0),
    Material("graphite", "Graphite (isostatic)", "solid", 1850.0, 0.8, "#7c838a", sigma_graphite),
    Material("porous_graphite", "Porous graphite", "porous", 1250.0, 0.8, "#a3a9ae", lambda T: 0.45 * sigma_graphite(T)),
    Material("graphite_felt", "Graphite felt (soft)", "porous", 160.0, 0.8, "#e9dcb4", 250.0,
             "k from Klein et al. 2001 with pore-gas (Knudsen) correction and ageing"),
    Material("rigid_felt", "Rigid felt (Chen 2026)", "porous", 180.0, 0.8, "#d9c79a", 400.0),
    Material("sic_powder", "SiC powder (source)", "porous", 1500.0, 0.9, "#b9cc9a", 10.0),
    Material("sic_crystal", "SiC crystal (seed)", "solid", 3210.0, 0.85, "#5fb98a", 2.0e3),
    Material("sic_poly", "Polycrystalline SiC deposit", "solid", 3210.0, 0.9, "#6f7b52", 2.0e3),
    Material("tac", "TaC", "solid", 14500.0, 0.6, "#c9a86a", 3.0e6),
    Material("quartz", "Quartz", "solid", 2200.0, 0.85, "#bfe2ef", 0.0),
    Material("coil", "Induction coil (Cu)", "coil", 8960.0, 0.0, "#d98b4a", 0.0),
    Material("cold", "Water-cooled metal", "cold", 7900.0, 0.3, "#c8ccd0", 0.0),
    Material("ambient", "Outside / chamber", "ambient", 0.0, 0.0, "#ffffff", 0.0),
]}


@dataclass
class ThermalOptions:
    """Calibration knobs (defaults = Growth Studio 5 calibration to log 1794906604)."""
    felt_k_scale: float = 0.8           # multiplies the solid part of the felt conductivity
    felt_law: str = "klein"
    felt_gas_fraction: float = 1.8      # pore-gas share (×k_gas) added at the operating pressure
    felt_pore_mm: float = 0.15
    felt_anisotropy_r: float = 1.0
    felt_anisotropy_z: float = 1.0
    felt_ageing: float = 0.0            # current ageing factor (k × (1 + ageing))
    powder_porosity: float = 0.65
    powder_grain_mm: float = 1.0
    porous_plate_k_scale: float = 1.0
    cavity_emissivity: float = 0.8
    pressure_pa: float = 101325.0
    cavity_radiation: str = "s2s"       # growth cavity: "s2s" (view-factor radiosity) | "effective" (4σT³εL)
    s2s_rays: int = 192


def conductivity(key: str, T, opt: ThermalOptions):
    T = np.asarray(T, float)
    if key == "graphite":
        return k_graphite(T)
    if key == "porous_graphite":
        return (0.45 * k_graphite(T) + 1.5e-10 * T ** 3) * opt.porous_plate_k_scale
    if key in ("graphite_felt", "rigid_felt"):
        solid = k_felt_klein(T) if (key == "graphite_felt" and opt.felt_law == "klein") else k_felt_chen(T)
        g_ref = opt.felt_gas_fraction * felt_pore_gas_k(T, 667.0, opt.felt_pore_mm)   # Chen's k(T) was fitted at 5 Torr Ar
        g_now = opt.felt_gas_fraction * felt_pore_gas_k(T, opt.pressure_pa, opt.felt_pore_mm)
        return (solid - g_ref) * opt.felt_k_scale * (1.0 + opt.felt_ageing) + g_now
    if key == "sic_powder":
        e, d = opt.powder_porosity, opt.powder_grain_mm * 1e-3
        return (1 - e) * k_sic(T) + e * (k_argon(T) + 8.0 / 3.0 * 0.9 * SIGMA_SB * T ** 3 * d)
    if key == "sic_crystal":
        return k_sic(T)
    if key == "sic_poly":                       # grain boundaries: ~70 % of single-crystal conductivity (assumed)
        return 0.7 * k_sic(T)
    if key == "tac":
        return 22.0 + 0.008 * np.maximum(0.0, T - 300.0)
    if key == "quartz":
        return 1.4 + 1.2e-3 * np.maximum(0.0, T - 300.0)
    if key == "gas":
        return k_argon(T)
    return np.full_like(T, 50.0)


def heat_capacity(key: str, T):
    T = np.asarray(T, float)
    if key in ("graphite", "porous_graphite", "graphite_felt", "rigid_felt"):
        return cp_graphite(T)
    if key in ("sic_powder", "sic_crystal", "sic_poly"):
        return cp_sic(T)
    if key == "tac":
        return 190.0 + 0.03 * np.maximum(0.0, T - 300.0)
    if key == "quartz":
        return np.full_like(T, 1050.0)
    if key == "gas":
        return np.full_like(T, 520.0)
    return np.full_like(T, 500.0)


def electrical_conductivity(key: str, T):
    m = MATERIALS[key]
    s = m.sigma_e
    return s(T) if callable(s) else np.full_like(np.asarray(T, float), float(s))
