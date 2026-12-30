"""JSON-in / JSON-out functions shared by the CLI, the local studio server and integrations (VesselTwin)."""

from __future__ import annotations

import copy

import numpy as np

from .dxf import read_dxf
from .materials import MATERIALS
from .pipeline import geometry_payload, run_case, steady_case
from .regions import drop_frame
from .spec import guess_regions, load_spec, region_grid_for, resolve


def materials_catalogue() -> list[dict]:
    return [{"key": m.key, "label": m.label, "kind": m.kind, "color": m.color} for m in MATERIALS.values()]


def import_dxf(dxf_text: str, name: str = "imported furnace", axis_x_mm: float = 0.0, max_cell_mm=(3.6, 4.2),
               tol_mm: float = 0.05) -> dict:
    """DXF text → new spec with guessed region assignments + the region grid for display."""
    geo = read_dxf(dxf_text, axis_x=axis_x_mm)
    segs, dropped = drop_frame(geo.segments)
    spec = load_spec({"name": name, "geometry": {"segments": np.round(segs, 6).tolist(), "axis_x_mm": 0.0,
                                                 "tol_mm": tol_mm, "drop_frame": False},
                      "grid": {"max_cell_mm": list(max_cell_mm)}})
    grid = region_grid_for(spec)
    guesses = guess_regions(grid, list(zip(geo.closed_loops, geo.loop_layers)))
    spec["regions"] = [{k: g[k] for k in ("point", "material", "role", "label")} for g in guesses if "inherit" not in g]
    warnings = list(geo.warnings)
    if dropped:
        warnings.append(f"ignored {dropped} drawing-frame/axis lines")
    return {"spec": strip(spec), "regions": grid.info, "guesses": guesses, "grid": grid_payload(grid), "warnings": warnings}


def grid_payload(grid) -> dict:
    return {"rf_mm": np.round(grid.rf, 4).tolist(), "zf_mm": np.round(grid.zf, 4).tolist(),
            "region": grid.region.tolist(), "exterior": grid.exterior}


def check(spec: dict) -> dict:
    """Resolve a spec: problems, region table, material map."""
    s = load_spec(spec)
    cg = resolve(s)
    table = []
    for r in cg.grid.info:
        table.append({**r, "material": cg.region_material.get(r["id"]), "role": cg.region_role.get(r["id"], "")})
    return {"problems": cg.problems, "regions": table, "grid": grid_payload(cg.grid),
            "seed_diameter_mm": _seed_diameter(cg)}


def _seed_diameter(cg) -> float:
    seed = cg.role == "seed"
    if not seed.any():
        return 0.0
    cols = np.nonzero(seed.any(axis=0))[0]
    return float(2 * cg.grid.rf[cols.max() + 1])


def steady(spec: dict, T_set_C: float, pressure_pa: float) -> dict:
    return steady_case(load_spec(spec), T_set_C, pressure_pa)


def run(spec: dict, recipe: dict | None = None, progress=None, **kw) -> dict:
    return run_case(load_spec(spec), recipe, progress=progress, **kw)


def strip(spec: dict) -> dict:
    return {k: copy.deepcopy(v) for k, v in spec.items() if not k.startswith("_")}


__all__ = ["materials_catalogue", "import_dxf", "check", "steady", "run", "geometry_payload"]
