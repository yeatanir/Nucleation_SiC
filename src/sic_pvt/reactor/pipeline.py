"""End-to-end run: furnace spec + recipe → temperatures, vapour transport, boule growth, nucleation risk.

    from sic_pvt.reactor import run_case
    res = run_case("furnaces/examples/generic_150mm/furnace.json")
    res["summary"]

The result is plain JSON (schema ``sic_pvt.reactor_result.v1``) so the studio can display it.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

from ..source_thermodynamics import GraphiteBufferedSiCSource
from ..surface_kinetics import SurfaceKineticsParameters, local_kinetics, surface_kinetics_from_config
from .spec import load_spec, resolve
from .thermal import Furnace, recipe_at, recipe_duration
from .transport import SPECIES, solve_transport

RESULT_SCHEMA = "sic_pvt.reactor_result.v1"
BILAYER_M = 2.51325e-10
POLYTYPES = ("4H", "6H", "3C")


def _round(a, nd=2):
    return np.round(np.asarray(a, float), nd).tolist()


class Boule:
    """Growth front as thickness per seed column; cavity cells below the seed turn into crystal."""

    def __init__(self, furnace: Furnace):
        self.F = furnace
        cg, c = furnace.cg, furnace.case
        seed = (cg.role == "seed")
        self.cols = np.nonzero(seed.any(axis=0))[0]
        self.z_seed = {}
        for i in self.cols:
            js = np.nonzero(seed[:, i])[0]
            self.z_seed[int(i)] = float(c.zf[js.min()])               # bottom face of the seed (m)
        self.th = np.zeros(c.NR)                                       # thickness (m)

    def seed_radius_mm(self) -> float:
        return float(self.F.case.rf[self.cols.max() + 1] * 1e3) if len(self.cols) else 0.0

    def grow(self, rate_m_s: dict, dt: float) -> bool:
        changed = False
        c, cg = self.F.case, self.F.cg
        for i, v in rate_m_s.items():
            if i not in self.z_seed:
                continue
            self.th[i] += max(0.0, v) * dt
            zfront = self.z_seed[i] - self.th[i]
            for j in range(c.NZ - 1, -1, -1):
                if cg.role[j, i] == "growth_cavity" and c.gas[j, i] and c.zc[j] > zfront and c.zc[j] < self.z_seed[i]:
                    cg.material[j, i] = "sic_crystal"
                    cg.role[j, i] = "boule"
                    changed = True
        if changed:
            self.F.geometry_changed()
        return changed


def run_case(spec_or_path, recipe: dict | None = None, *, hours: float | None = None, dt_s: float = 120.0,
             output_every_h: float = 0.25, transport_above_C: float = 1700.0, kinetics: dict | None = None,
             terrace_multiplier: float = 1.0, progress=None, fields_every_h: float = 2.0) -> dict:
    t_wall = time.time()
    spec = load_spec(spec_or_path) if not isinstance(spec_or_path, dict) or "_base_dir" not in spec_or_path else spec_or_path
    if recipe:
        spec["recipe"] = recipe
    cg = resolve(spec)
    F = Furnace(spec, cg)
    src = GraphiteBufferedSiCSource()
    proc = spec.get("process", {})
    kin = surface_kinetics_from_config(kinetics or proc.get("kinetics")) or SurfaceKineticsParameters()
    offcut = float(proc.get("offcut_deg", 4.0))
    terrace_m = BILAYER_M / math.tan(math.radians(max(offcut, 0.05))) * terrace_multiplier
    boule = Boule(F)
    total_h = hours if hours is not None else recipe_duration(F.recipe)
    n_out = max(1, int(round(total_h / output_every_h)))
    series, profiles, snapshots = [], [], []
    hazard = {a: None for a in POLYTYPES}
    r_front = None
    peak_sigma = None
    last_field_t = -1e9

    for k in range(n_out):
        F.advance(output_every_h, dt_max=dt_s)
        rc = recipe_at(F.recipe, F.t)
        row = F.record(rc)
        tr = None
        seed_cells = F.cg.role == "seed"
        seed_T = float(F.T[seed_cells].mean()) if seed_cells.any() else 0.0
        row["seed_T_K"] = seed_T
        if seed_T - 273.15 >= transport_above_C:
            tr = solve_transport(F, src)
        if tr is not None and tr.front["faces"]:
            fr = tr.front["faces"]
            r = np.array([f["r_mm"] for f in fr])
            sig = np.array([f["sigma_v"] for f in fr])
            Ts = np.array([f["T_K"] for f in fr])
            rate = np.array([f["rate_mm_h"] for f in fr])
            lk = local_kinetics(np.maximum(sig, 0.0), Ts, np.full_like(sig, terrace_m), kin, polytypes=POLYTYPES, n_points=21)
            dt_out = output_every_h * 3600.0
            for a in POLYTYPES:
                inc = lk.nucleation_rate_m2_s[a] * dt_out
                hazard[a] = inc if hazard[a] is None or len(hazard[a]) != len(inc) else hazard[a] + inc
            r_front = r
            peak_sigma = sig if peak_sigma is None or len(peak_sigma) != len(sig) else np.maximum(peak_sigma, sig)
            boule.grow({f["i"]: f["rate_mm_h"] / 3.6e6 for f in fr}, dt_out)
            row.update(sigma_v_center=float(sig[0]), sigma_v_edge=float(sig[-1]), sigma_v_max=float(sig.max()),
                       rate_center_mm_h=float(rate[0]), rate_mean_mm_h=float(np.average(rate, weights=[f["area_m2"] for f in fr])),
                       sigma_terrace_max=float(np.max(lk.max_terrace_supersaturation)),
                       thickness_center_mm=float(boule.th[boule.cols.min()] * 1e3) if len(boule.cols) else 0.0,
                       source_flux_mol_s=tr.source_flux_mol_s)
            profiles.append({"t_h": F.t, "r_mm": _round(r, 2), "T_K": _round(Ts, 1), "sigma_v": np.round(sig, 6).tolist(),
                             "rate_mm_h": _round(rate, 4), "sigma_terrace_max": np.round(lk.max_terrace_supersaturation, 8).tolist(),
                             "p_face": {s: _round([f["p_face"][s] for f in fr], 3) for s in SPECIES}})
        if F.t - last_field_t >= fields_every_h - 1e-9 or k == n_out - 1:
            snapshots.append(field_snapshot(F, tr))
            last_field_t = F.t
        series.append(row)
        if progress:
            progress(F.t / total_h, row)

    area = None
    nuclei = {}
    if r_front is not None:
        fr_edges = np.concatenate([[0.0], 0.5 * (r_front[1:] + r_front[:-1]), [boule.seed_radius_mm()]]) * 1e-3
        area = np.pi * (fr_edges[1:] ** 2 - fr_edges[:-1] ** 2)
        nuclei = {a: float(np.sum(hazard[a] * area)) for a in POLYTYPES}
    total = sum(nuclei.values()) if nuclei else 0.0
    summary = {
        "furnace": spec.get("name"), "duration_h": F.t, "seed_diameter_mm": 2 * boule.seed_radius_mm(),
        "offcut_deg": offcut, "terrace_width_nm": terrace_m * 1e9,
        "final_thickness_center_mm": float(boule.th[boule.cols.min()] * 1e3) if len(boule.cols) else 0.0,
        "final_thickness_edge_mm": float(boule.th[boule.cols.max()] * 1e3) if len(boule.cols) else 0.0,
        "peak_sigma_v": float(np.max(peak_sigma)) if peak_sigma is not None else 0.0,
        "expected_2D_nuclei": nuclei, "expected_2D_nuclei_total": total,
        "foreign_polytype_fraction": (nuclei.get("6H", 0) + nuclei.get("3C", 0)) / total if total > 0 else 0.0,
        "P_step_flow_only": float(math.exp(-total)),
        "max_generator_kW": max(r["generator_W"] for r in series) / 1e3,
        "problems": cg.problems, "runtime_s": time.time() - t_wall,
    }
    return {
        "schema": RESULT_SCHEMA, "summary": summary, "series": series, "seed_profiles": profiles,
        "fields": snapshots, "geometry": geometry_payload(F),
        "nucleation": {"r_mm": _round(r_front, 2) if r_front is not None else [],
                       "hazard_per_m2": {a: (np.asarray(hazard[a]).tolist() if hazard[a] is not None else []) for a in POLYTYPES},
                       "peak_sigma_v": np.round(peak_sigma, 6).tolist() if peak_sigma is not None else []},
        "boule": {"r_mm": _round(F.case.rc * 1e3, 2), "thickness_mm": _round(boule.th * 1e3, 3),
                  "seed_columns": boule.cols.tolist()},
    }


def geometry_payload(F: Furnace) -> dict:
    cg = F.cg
    mats = sorted(set(cg.material.ravel()))
    code = {m: k for k, m in enumerate(mats)}
    return {"rf_mm": _round(cg.grid.rf, 4), "zf_mm": _round(cg.grid.zf, 4), "materials": mats,
            "material_index": np.vectorize(code.get)(cg.material).astype(int).tolist(),
            "region": cg.grid.region.tolist(), "roles": {str(k): v for k, v in cg.region_role.items()},
            "region_material": {str(k): v for k, v in cg.region_material.items()}}


def field_snapshot(F: Furnace, tr=None) -> dict:
    T = np.where(F.case.active | F.case.cold, F.T, np.nan)
    snap = {"t_h": F.t, "T_K": np.round(np.nan_to_num(T, nan=0.0), 1).tolist(), "Q_W_m3": None}
    q = F.P * F.ind.weights / F.case.vol
    snap["Q_W_m3"] = np.round(q, 0).tolist()
    if tr is not None:
        snap["p_Pa"] = {s: np.round(np.nan_to_num(tr.p[s], nan=0.0), 3).tolist() for s in SPECIES}
    return snap


def steady_case(spec_or_path, T_set_C: float, pressure_pa: float, hours: float = 30.0) -> dict:
    spec = load_spec(spec_or_path)
    F = Furnace(spec)
    F.steady(T_set_C, pressure_pa, hours=hours, dt=300.0)
    tr = solve_transport(F)
    out = {"power_W": F.P, "generator_W": F.P / F.eff, "pyrometers": {k: F.pyrometer(k) for k in F.case.pyro},
           "fields": field_snapshot(F, tr), "geometry": geometry_payload(F)}
    if tr is not None:
        out["front"] = tr.front["faces"]
        out["deposit_flux_mol_s"] = tr.deposit_flux_mol_s
    return out


def save_result(res: dict, out_dir: str | Path) -> Path:
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "result.json").write_text(json.dumps(res, default=float))
    try:
        import pandas as pd
        pd.DataFrame(res["series"]).to_csv(out / "series.csv", index=False)
        if res["seed_profiles"]:
            last = res["seed_profiles"][-1]
            pd.DataFrame({k: v for k, v in last.items() if k not in ("p_face", "t_h")}).to_csv(out / "seed_profile_final.csv", index=False)
    except ImportError:
        pass
    (out / "summary.json").write_text(json.dumps(res["summary"], indent=1, default=float))
    return out
