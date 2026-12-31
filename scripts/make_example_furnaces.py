#!/usr/bin/env python3
"""Generate the public example furnaces (DXF + furnace.json) in furnaces/examples/.

* generic_150mm   — a generic 150 mm PVT hot zone drawn for this repository (not a real furnace).
* comsol_demo_60mm — the layout of COMSOL's public "SiC Epitaxial Growth" application (60 mm seed,
  4-turn coil), rebuilt from its geometry parameters; our materials and physics, not COMSOL's.

Both go through the same DXF → regions → spec path a user's own drawing takes.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from sic_pvt.reactor.dxf import write_dxf  # noqa: E402


def rect(r0, z0, r1, z1):
    return [(r0, z0, r1, z0), (r1, z0, r1, z1), (r1, z1, r0, z1), (r0, z1, r0, z0)]


def circle(rc, zc, a, n=24):
    pts = [(rc + a * math.cos(2 * math.pi * k / n), zc + a * math.sin(2 * math.pi * k / n)) for k in range(n)]
    return [(*pts[k], *pts[(k + 1) % n]) for k in range(n)]


def region(point, material, role="", label=""):
    return {"point": list(point), "material": material, "role": role, "label": label}


def generic_150():
    S = []
    # crucible: ID 180, wall 12, base 25, height 230 (z 0..230); lid 20 thick sits on top
    S += rect(0, 0, 102, 230)                 # crucible outline
    S += [(0, 25, 90, 25), (90, 25, 90, 210), (90, 210, 0, 210)]   # inner cavity (base 25, lid seat at 210)
    S += [(0, 110, 90, 110)]                  # powder fill line (powder 25..110)
    S += [(0, 205, 76, 205), (76, 205, 76, 210)]    # seed Ø152 × 5 mm under the lid (z 205..210)
    # guide ring (frustum) between seed and powder
    S += [(90, 150, 82, 150), (82, 150, 78, 203), (78, 203, 90, 203)]
    # felt: 45 mm around, 50 below, 55 above with Ø30 sight holes top and bottom
    S += [(15, -80, 147, -80), (147, -80, 147, 285), (147, 285, 15, 285), (15, 285, 15, 230),
          (15, -80, 15, 0)]
    # quartz tube 150..156
    S += rect(150, -80, 156, 320)
    # water-cooled base plate
    S += rect(0, -95, 200, -80)
    # coil: 7 turns, 12 × 30 mm copper section at r 205..217
    for k in range(7):
        z0 = -30 + 42 * k
        S += rect(205, z0, 217, z0 + 30)
    regions = [
        region((60, 12), "graphite", "", "crucible"),
        region((45, 70), "sic_powder", "source", "SiC powder"),
        region((40, 160), "gas", "growth_cavity", "growth cavity"),
        region((40, 207.5), "sic_crystal", "seed", "seed Ø152"),
        region((86, 180), "graphite", "", "guide ring"),
        region((120, 100), "graphite_felt", "", "felt"),
        region((153, 100), "quartz", "", "quartz tube"),
        region((100, -87), "cold", "", "water-cooled base"),
        region((5, -40), "gas", "", "bottom sight tube"),
    ] + [region((211, -15 + 42 * k), "coil", "", f"coil turn {k + 1}") for k in range(7)]
    spec = {
        "schema": "sic_pvt.furnace.v1", "name": "Generic 150 mm PVT hot zone (example)",
        "geometry": {"dxf": "furnace.dxf", "axis_x_mm": 0.0, "tol_mm": 0.05, "drop_frame": True},
        "grid": {"max_cell_mm": [3.5, 4.0]},
        "regions": regions,
        "coil": {"frequency_hz": 10000, "max_power_W": 50000, "efficiency": 0.6, "shift_mm": 0},
        "pyrometers": {"top": {"point": [1, 260], "look": "down", "emissivity_window": 0.72, "wavelength_um": 0.9, "control": True},
                       "bottom": {"point": [1, -20], "look": "up", "emissivity_window": 0.72, "wavelength_um": 0.9}},
        "boundary": {"T_ambient_K": 300, "T_cold_K": 300, "contact_htc": 200, "view_factor_scale": 1.0},
        "thermal": {"felt_k_scale": 0.8, "felt_gas_fraction": 1.8, "cavity_emissivity": 0.8},
        "ageing": {"rate_per_h": 0.0},
        "process": {"offcut_deg": 4.0, "condensation_coefficient": 0.1},
        "recipe": {"Tset": 2100, "tHeat": 5, "tPump": 0.5, "tGrow": 40, "Tset2": 2100, "tGrow2": 0, "tCool": 20, "Pgrow": 400},
    }
    return S, spec


def comsol_demo():
    # COMSOL parameters (mm): r_seed 30, h_seed 5, r_chamber 65, h_chamber 80, t_side 6, t_cap 20, h_melt 50,
    # t_felt 40, coil r 5 at r = 150, z = -20 + 25 k (4 turns), upper rod hole r 10, lower rod hole r 5.
    S = []
    S += rect(0, -20, 71, 100)               # crucible outer
    S += rect(0, 0, 65, 80)                  # chamber
    S += [(0, 50, 65, 50)]                   # powder top
    S += [(0, 75, 30, 75), (30, 75, 30, 80)] # seed under the top cap
    # felt 0..111 × -60..140 minus rod holes (0..10 × 100..140 and 0..5 × -60..-20)
    S += [(10, 140, 111, 140), (111, 140, 111, -60), (111, -60, 5, -60), (5, -60, 5, -20),
          (10, 100, 10, 140)]
    for k in range(4):
        S += circle(150, -20 + 25 * k, 5)
    regions = [
        region((68, 40), "graphite", "", "crucible"),
        region((30, 25), "sic_powder", "source", "SiC powder"),
        region((30, 62), "gas", "growth_cavity", "growth chamber"),
        region((15, 77.5), "sic_crystal", "seed", "seed Ø60"),
        region((90, 40), "graphite_felt", "", "felt"),
    ] + [region((150, -20 + 25 * k), "coil", "", f"coil turn {k + 1}") for k in range(4)]
    spec = {
        "schema": "sic_pvt.furnace.v1", "name": "COMSOL demo layout, 60 mm seed (example)",
        "geometry": {"dxf": "furnace.dxf", "axis_x_mm": 0.0, "tol_mm": 0.05, "drop_frame": True},
        "grid": {"max_cell_mm": [2.5, 2.5]},
        "regions": regions,
        "coil": {"frequency_hz": 16000, "max_power_W": 20000, "efficiency": 0.6, "shift_mm": 0},
        "pyrometers": {"top": {"point": [1, 120], "look": "down", "emissivity_window": 0.72, "wavelength_um": 0.9, "control": True},
                       "bottom": {"point": [1, -40], "look": "up", "emissivity_window": 0.72, "wavelength_um": 0.9}},
        "boundary": {"T_ambient_K": 293.15, "T_cold_K": 293.15, "contact_htc": 200, "view_factor_scale": 1.0},
        "thermal": {"felt_k_scale": 1.0, "cavity_emissivity": 0.8},
        "ageing": {"rate_per_h": 0.0},
        "process": {"offcut_deg": 4.0, "condensation_coefficient": 0.1},
        "recipe": {"Tset": 2050, "tHeat": 3, "tPump": 0.5, "tGrow": 10, "Tset2": 2050, "tGrow2": 0, "tCool": 8, "Pgrow": 500},
        "notes": "Layout only. COMSOL's own model uses H2, a single lumped SiC species and tabulated rates; this uses Ar and the three-species model.",
    }
    return S, spec


def main():
    out_root = ROOT / "furnaces" / "examples"
    for name, fn in (("generic_150mm", generic_150), ("comsol_demo_60mm", comsol_demo)):
        segs, spec = fn()
        d = out_root / name
        d.mkdir(parents=True, exist_ok=True)
        write_dxf(segs, d / "furnace.dxf")
        (d / "furnace.json").write_text(json.dumps(spec, indent=1))
        print("wrote", d)


if __name__ == "__main__":
    main()
