"""Furnace specification: a DXF (or segment list) plus a material/role for each closed region.

A spec is plain JSON, so the studio, the CLI and other tools (VesselTwin) share it::

    {
      "schema": "sic_pvt.furnace.v1",
      "name": "...",
      "geometry": {"dxf": "file.dxf", "axis_x_mm": 0, "tol_mm": 0.05, "drop_frame": true,
                   "segments": [[r0,z0,r1,z1], ...], "extra_segments": []},
      "grid": {"max_cell_mm": [3.6, 4.2]},
      "regions": [{"point": [r, z], "material": "graphite", "role": "", "label": "crucible"}],
      "coil": {"frequency_hz": 10000, "max_power_W": 49500, "efficiency": 0.58, "shift_mm": 0},
      "pyrometers": {"top": {"point": [0, 316.8], "look": "down"}, "bottom": {...}},
      "boundary": {"T_ambient_K": 300, "T_cold_K": 300, "contact_htc": 500, "view_factor_scale": 1},
      "thermal": {...ThermalOptions...},
      "process": {"offcut_deg": 4, "condensation_coefficient": 1, "kinetics": {...}},
      "recipe": {...}
    }

Roles: ``seed`` (growth face), ``source`` (sublimating region), ``growth_cavity`` (gas region where
vapour transport is solved; found automatically if omitted). Regions are matched by an interior
point, so assignments survive a finer grid or a slightly edited drawing.
"""

from __future__ import annotations

import copy
import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .dxf import read_dxf
from .materials import MATERIALS
from .regions import RegionGrid, build_region_grid, drop_frame

SCHEMA = "sic_pvt.furnace.v1"
ROLES = ("", "seed", "source", "growth_cavity")

DEFAULT_SPEC = {
    "schema": SCHEMA,
    "name": "unnamed furnace",
    "geometry": {"axis_x_mm": 0.0, "tol_mm": 0.05, "drop_frame": True, "extra_segments": []},
    "grid": {"max_cell_mm": [3.6, 4.2]},
    "regions": [],
    "coil": {"frequency_hz": 10000.0, "max_power_W": 49500.0, "efficiency": 0.58, "shift_mm": 0.0},
    "pyrometers": {},
    "boundary": {"T_ambient_K": 300.0, "T_cold_K": 300.0, "contact_htc": 500.0, "view_factor_scale": 1.0,
                 "convection_htc_atm": 2.0},
    "thermal": {},
    "process": {"offcut_deg": 4.0, "condensation_coefficient": 0.1, "surface_model": "stoichiometric",
                "wall_condition": "reactive", "wall_sticking": 0.02, "wall_permeance_m_s": 1e-3,
                "diffusivity": "chapman_enskog"},
    "recipe": {},
}


def _merge(base, over):
    out = copy.deepcopy(base)
    for k, v in (over or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def load_spec(path_or_dict, base_dir: str | Path | None = None) -> dict:
    if isinstance(path_or_dict, (str, Path)):
        p = Path(path_or_dict)
        spec = json.loads(p.read_text())
        base_dir = p.parent if base_dir is None else base_dir
    else:
        spec = copy.deepcopy(path_or_dict)
        if base_dir is None and spec.get("_base_dir"):
            base_dir = spec["_base_dir"]
    spec = _merge(DEFAULT_SPEC, spec)
    spec["_base_dir"] = str(base_dir) if base_dir else ""
    return spec


def save_spec(spec: dict, path: str | Path) -> None:
    clean = {k: v for k, v in spec.items() if not k.startswith("_")}
    Path(path).write_text(json.dumps(clean, indent=1))


def spec_segments(spec: dict) -> np.ndarray:
    g = spec["geometry"]
    if g.get("segments"):
        segs = np.asarray(g["segments"], float).reshape(-1, 4)
    elif g.get("dxf_text"):
        segs = np.asarray(read_dxf(g["dxf_text"], axis_x=g.get("axis_x_mm", 0.0)).segments, float)
    elif g.get("dxf"):
        path = Path(g["dxf"])
        if not path.is_absolute() and spec.get("_base_dir"):
            path = Path(spec["_base_dir"]) / path
        segs = np.asarray(read_dxf(path, axis_x=g.get("axis_x_mm", 0.0)).segments, float)
    else:
        raise ValueError("spec.geometry needs 'segments', 'dxf' or 'dxf_text'")
    if g.get("drop_frame", True):
        segs, _ = drop_frame(segs)
    extra = np.asarray(g.get("extra_segments") or [], float).reshape(-1, 4)
    return np.vstack([segs, extra]) if len(extra) else segs


def region_grid_for(spec: dict, max_cell_mm=None) -> RegionGrid:
    """Region grid for a spec. Rows through the growth cavity are refined to ``grid.cavity_max_dz_mm``
    (default 1.5 mm) so that the boule front advances in small steps."""
    g = spec["geometry"]
    mc = max_cell_mm or spec["grid"].get("max_cell_mm", [3.6, 4.2])
    segs = spec_segments(spec)
    grid = build_region_grid(segs, tol_mm=g.get("tol_mm", 0.05), max_cell_mm=tuple(mc))
    h = float(spec["grid"].get("cavity_max_dz_mm", 1.5) or 0)
    zr = cavity_z_range(spec, grid) if h > 0 else None
    if zr and zr[1] - zr[0] > h:
        n = int(np.ceil((zr[1] - zr[0]) / h))
        extra = zr[0] + (zr[1] - zr[0]) * np.arange(1, n) / n
        grid = build_region_grid(segs, tol_mm=g.get("tol_mm", 0.05), max_cell_mm=tuple(mc), extra_z=extra)
    return grid


def cavity_z_range(spec: dict, grid: RegionGrid):
    """z-extent (mm) of the growth cavity named in the spec, or of the gas region touching the seed."""
    mats, roles = {}, {}
    for e in spec.get("regions", []):
        rid = grid.region_at(*e["point"])
        mats[rid] = e.get("material")
        if e.get("role"):
            roles[rid] = e["role"]
    cav = [r for r, ro in roles.items() if ro == "growth_cavity"]
    if not cav:
        nb = _neighbours(grid)
        cav = [n for r, ro in roles.items() if ro == "seed" for n in nb.get(r, ()) if mats.get(n) == "gas"]
    if not cav:
        return None
    boxes = [r["bbox"] for r in grid.info if r["id"] in cav]
    return min(b[1] for b in boxes), max(b[3] for b in boxes)


# ----------------------------------------------------------------------------------- auto guess
_LAYER_WORDS = [("coil", "coil"), ("induct", "coil"), ("felt", "graphite_felt"), ("insul", "graphite_felt"),
                ("powder", "sic_powder"), ("source", "sic_powder"), ("seed", "sic_crystal"), ("crystal", "sic_crystal"),
                ("quartz", "quartz"), ("tac", "tac"), ("porous", "porous_graphite"), ("cavity", "gas"), ("gas", "gas"),
                ("graph", "graphite"), ("crucible", "graphite"), ("water", "cold"), ("flange", "cold")]


def guess_regions(grid: RegionGrid, layer_loops=None) -> list[dict]:
    """First-pass assignment: exterior → ambient, repeated detached rectangles → coil, slivers → neighbour,
    layer names of closed outlines where they carry a hint, everything else → graphite (flagged as a guess)."""
    info = grid.info
    body = [r for r in info if not r["exterior"]]
    out = {r["id"]: {"point": r["point"], "material": "graphite", "role": "", "label": "", "guess": True} for r in info}
    out[grid.exterior].update(material="ambient", guess=False, label="outside")

    # detached regions = only neighbour is the exterior
    nb = _neighbours(grid)
    detached = [r for r in body if nb.get(r["id"], set()) <= {grid.exterior}]
    if len(detached) >= 2:
        areas = np.array([r["area_mm2"] for r in detached])
        med = np.median(areas)
        for r in detached:
            if abs(r["area_mm2"] - med) <= 0.25 * med:
                out[r["id"]].update(material="coil", guess=False, label="coil turn")

    for loop, layer in (layer_loops or []):
        word = next((m for w, m in _LAYER_WORDS if w in layer.lower()), None)
        if not word:
            continue
        cx = float(np.mean([p[0] for p in loop]))
        cz = float(np.mean([p[1] for p in loop]))
        rid = grid.region_at(cx, cz)
        if rid != grid.exterior:
            out[rid].update(material=word, guess=False, label=layer)

    # slivers inherit from their biggest neighbour
    by_id = {r["id"]: r for r in info}
    for r in body:
        if r["area_mm2"] < 2.0 or r["cells"] <= 1:
            cands = [n for n in nb.get(r["id"], ()) if n != grid.exterior and by_id[n]["area_mm2"] >= 2.0]
            if cands:
                best = max(cands, key=lambda n: by_id[n]["area_mm2"])
                out[r["id"]]["inherit"] = best
                out[r["id"]]["label"] = "sliver"
    return [dict(id=k, **v) for k, v in sorted(out.items())]


def _neighbours(grid: RegionGrid) -> dict[int, set]:
    reg = grid.region
    nb: dict[int, set] = {}
    a, b = reg[:, :-1], reg[:, 1:]
    for x, y in ((a, b), (reg[:-1, :], reg[1:, :])):
        m = x != y
        for p, q in zip(x[m].ravel(), y[m].ravel()):
            nb.setdefault(int(p), set()).add(int(q))
            nb.setdefault(int(q), set()).add(int(p))
    return nb


def spec_from_dxf(dxf_path_or_text, name: str | None = None, **geometry) -> tuple[dict, RegionGrid, list[dict]]:
    """New spec from a DXF with guessed assignments (to be reviewed in the studio or by hand)."""
    is_path = isinstance(dxf_path_or_text, Path) or ("\n" not in str(dxf_path_or_text))
    geo = read_dxf(dxf_path_or_text, axis_x=geometry.get("axis_x_mm", 0.0))
    spec = load_spec({"name": name or (Path(dxf_path_or_text).stem if is_path else "imported furnace"),
                      "geometry": {**geometry, "segments": [list(map(float, s)) for s in geo.segments]}})
    grid = region_grid_for(spec)
    guesses = guess_regions(grid, list(zip(geo.closed_loops, geo.loop_layers)))
    spec["regions"] = [{k: g[k] for k in ("point", "material", "role", "label") if k in g} | ({"guess": True} if g.get("guess") else {})
                       for g in guesses if "inherit" not in g]
    return spec, grid, guesses


# ----------------------------------------------------------------------------------- resolved case geometry
@dataclass
class CaseGeometry:
    grid: RegionGrid
    material: np.ndarray            # (NZ, NR) object array of material keys
    role: np.ndarray                # (NZ, NR) role strings
    region_material: dict
    region_role: dict
    problems: list[str] = field(default_factory=list)

    @property
    def active(self) -> np.ndarray:
        kinds = np.vectorize(lambda k: MATERIALS[k].kind)(self.material)
        return ~np.isin(kinds, ["ambient", "coil", "cold"])

    def kind(self) -> np.ndarray:
        return np.vectorize(lambda k: MATERIALS[k].kind)(self.material)


def resolve(spec: dict, grid: RegionGrid | None = None) -> CaseGeometry:
    grid = grid or region_grid_for(spec)
    reg = grid.region
    rm: dict[int, str] = {grid.exterior: "ambient"}
    rr: dict[int, str] = {}
    problems: list[str] = []
    for entry in spec.get("regions", []):
        rid = grid.region_at(*entry["point"])
        mat = entry.get("material", "graphite")
        if mat not in MATERIALS:
            problems.append(f"unknown material '{mat}' at {entry['point']}")
            mat = "graphite"
        if rid == grid.exterior and mat != "ambient":
            problems.append(f"region at {entry['point']} is open to the outside (outline not closed?)")
            continue
        rm[rid] = mat
        if entry.get("role"):
            rr[rid] = entry["role"]
    nb = _neighbours(grid)
    by_id = {r["id"]: r for r in grid.info}
    for r in grid.info:
        if r["id"] not in rm:
            cands = [n for n in nb.get(r["id"], ()) if n in rm and rm[n] not in ("coil", "ambient")] or \
                [n for n in nb.get(r["id"], ()) if n in rm and rm[n] != "coil"]
            if (r["area_mm2"] < 2.0 or r["cells"] <= 2) and cands:
                rm[r["id"]] = rm[max(cands, key=lambda n: by_id[n]["area_mm2"])]
            else:
                rm[r["id"]] = "graphite"
                problems.append(f"region {r['id']} at {r['point']} ({r['area_mm2']:.0f} mm²) has no material; using graphite")
    material = np.vectorize(lambda i: rm[int(i)], otypes=[object])(reg)
    role = np.vectorize(lambda i: rr.get(int(i), ""), otypes=[object])(reg)
    cg = CaseGeometry(grid, material, role, rm, rr, problems)
    if not (role == "seed").any():
        problems.append("no region has role 'seed'")
    if not (role == "source").any():
        problems.append("no region has role 'source'")
    if not (material == "coil").any():
        problems.append("no coil regions (material 'coil')")
    if "growth_cavity" not in rr.values():
        cav = auto_growth_cavity(cg)
        if cav is not None:
            rr[cav] = "growth_cavity"
            cg.role[reg == cav] = "growth_cavity"
        else:
            problems.append("could not find the growth cavity (gas region touching the seed)")
    return cg


def auto_growth_cavity(cg: CaseGeometry):
    grid = cg.grid
    nb = _neighbours(grid)
    seeds = [rid for rid, ro in cg.region_role.items() if ro == "seed"]
    best = None
    for s in seeds:
        for n in nb.get(s, ()):
            if cg.region_material.get(n) == "gas":
                a = next(r["area_mm2"] for r in grid.info if r["id"] == n)
                if best is None or a > best[1]:
                    best = (n, a)
    return best[0] if best else None
