"""VesselTwin vessel: SiC PVT furnace backed by the ``sic_pvt.reactor`` package (Nucleation_SiC).

Install the package in VesselTwin's environment (``pip install -e /path/to/Nucleation_SiC``), then copy this
file to ``VesselTwin/vessels/sic_pvt.py``. ``core.registry.load_all()`` picks it up; no other edit.

Which furnace: ``SIC_PVT_FURNACE=/path/to/furnace.json`` (any spec made with ``sic-pvt import`` or the studio);
default is the generic 150 mm example shipped with Nucleation_SiC.

Tier 0: Damköhler number of the seed surface (Hertz–Knudsen surface conductance × gap / gas diffusion).
Tier 1: steady furnace at the setpoint (cached per setpoint and pressure), then vapour transport and the
σ-driven BCF + 2D-nucleation chain at the seed for each Monte Carlo sample.
"""

from __future__ import annotations

import math
import os
from functools import lru_cache
from pathlib import Path

from core.dimensionless import classify
from core.params import ParamDef as P
from core.registry import Vessel, register

import sic_pvt
from sic_pvt.reactor import Furnace, load_spec
from sic_pvt.reactor.transport import diffusivity, solve_transport
from sic_pvt.surface_kinetics import SurfaceKineticsParameters, local_kinetics

_PKG_ROOT = Path(sic_pvt.__file__).resolve().parents[2]
FURNACE = os.environ.get("SIC_PVT_FURNACE", str(_PKG_ROOT / "furnaces" / "examples" / "generic_150mm" / "furnace.json"))
BL = 2.51325e-10

DEFS = [
    P("T_set_C", "Control-pyrometer setpoint", "degC", 2100.0, 1800, 2400, 5.0, sigma_rel=False, group="operation", source="recipe"),
    P("P_Pa", "Argon pressure", "Pa", 400.0, 50, 20000, 0.05, group="operation", source="recipe"),
    P("alpha", "Condensation coefficient", "", 0.1, 0.01, 1.0, 0.5, group="model", source="prior; calibrate to boule thickness"),
    P("offcut_deg", "Seed off-cut", "deg", 4.0, 0.5, 8.0, 0.0, group="geometry", source="seed spec"),
    P("terrace_mult", "Terrace width (× single bilayer)", "", 1.0, 1.0, 64.0, 0.0, group="model", source="AFM (step bunching)"),
    P("edge_eV", "Step edge energy", "eV", 0.60, 0.4, 0.9, 0.08, sigma_rel=False, group="model", source="KMC roughening bound (assumed)"),
    P("xs_nm", "Adatom diffusion length", "nm", 20.0, 2.0, 100.0, 0.5, group="model", source="assumed"),
]


@lru_cache(maxsize=32)
def _furnace(T_set_C: float, P_Pa: float):
    F = Furnace(load_spec(FURNACE))
    F.steady(T_set_C, P_Pa)
    return F


def _cached(p):
    return _furnace(round(p["T_set_C"] / 10.0) * 10.0, float(f"{p['P_Pa']:.2g}"))


def tier0(p):
    F = _cached(p)
    fr = solve_transport(F, alpha=p["alpha"]).front["faces"]
    T = fr[0]["T_K"]
    gap = max(f["z_mm"] for f in fr) * 1e-3 - float(F.case.zf[(F.cg.role == "source").any(axis=1).nonzero()[0].max() + 1])
    k_s = p["alpha"] * 8.314 * T / math.sqrt(2 * math.pi * 52.107e-3 * 8.314 * T)       # m/s
    Da = k_s * abs(gap) / float(diffusivity("SiC2", T, p["P_Pa"]))
    r, margin = classify(Da)
    return r, margin, {"Da": Da, "gap_mm": abs(gap) * 1e3, "seed_T_C": T - 273.15}


def solve(p):
    F = _cached(p)
    fr = solve_transport(F, alpha=p["alpha"]).front["faces"]
    kin = SurfaceKineticsParameters(edge_energy_eV=p["edge_eV"], diffusion_length_ref_m=p["xs_nm"] * 1e-9)
    L = BL / math.tan(math.radians(p["offcut_deg"])) * p["terrace_mult"]
    rates = []
    for f in fr:
        lk = local_kinetics([max(f["sigma_v"], 0.0)], [f["T_K"]], [L], kin)
        rates.append(lk.nucleation_rate_m2_s["4H"][0] + lk.nucleation_rate_m2_s["6H"][0] + lk.nucleation_rate_m2_s["3C"][0])
    r_edges = [0.0] + [0.5 * (a["r_mm"] + b["r_mm"]) for a, b in zip(fr[:-1], fr[1:])] + [fr[-1]["r_mm"] + 0.5 * (fr[-1]["r_mm"] - fr[-2]["r_mm"])]
    per_h = sum(rt * math.pi * ((r_edges[k + 1] * 1e-3) ** 2 - (r_edges[k] * 1e-3) ** 2) for k, rt in enumerate(rates)) * 3600
    return {
        "T_K": fr[0]["T_K"],
        "growth_rate_center_mm_h": fr[0]["rate_mm_h"],
        "growth_rate_edge_mm_h": fr[-1]["rate_mm_h"],
        "sigma_v_center": fr[0]["sigma_v"],
        "sigma_v_edge": fr[-1]["sigma_v"],
        "nuclei_per_hour": per_h,
        "generator_kW": F.P / F.eff / 1e3,
    }


register(Vessel(
    "sic_pvt", "SiC PVT furnace (Nucleation_SiC)", DEFS, tier0, solve,
    {"T_K": "K", "growth_rate_center_mm_h": "mm/h", "growth_rate_edge_mm_h": "mm/h", "sigma_v_center": "",
     "sigma_v_edge": "", "nuclei_per_hour": "1/h", "generator_kW": "kW"},
    lambda p: "seed growth front", "tier1:reactor+bcf-cnt",
    ["induction vs Bessel solution", "KMC vs BCF growth rate", "furnace log 1794906604 power"],
))
