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
from .thermal import Furnace, output_times, recipe_at, recipe_duration, recipe_growth_start
from .nucleation_map import NucleationMap
from .poly_deposit import PolyDeposit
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


def front_gradients(F, fr, src):
    """Axial temperature gradient in the solid just behind the front centre (crystal / seed / holder, K/mm, > 0
    when it cools toward the lid) and dσ/dT = d/dT ½ ln(p_Si,eq p_SiC2,eq) at the centre (1/K). A lagging facet
    sits on that crystal isotherm field, so this is the gradient the Brice-type facet lag uses."""
    c, cav = F.case, (F.cg.role == "growth_cavity") & F.case.gas
    f0 = fr[0]
    i = int(f0["i"])
    zf = f0["z_mm"] * 1e-3
    js = [j for j in range(c.NZ) if c.active[j, i] and not cav[j, i] and c.zc[j] > zf and c.zc[j] - zf <= 0.012]
    g = 2.0
    if js:
        j = max(js)
        dz = (c.zc[j] - zf) * 1e3
        if dz > 0:
            g = max((f0["T_K"] - float(F.T[j, i])) / dz, 0.05)
    T0 = f0["T_K"]
    def lp(T):
        p = src.partial_pressure_pa(T)
        return 0.5 * math.log(p["Si"] * p["SiC2"])
    return g, (lp(T0 + 1.0) - lp(T0 - 1.0)) / 2.0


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
    times = output_times(F.recipe, total_h, output_every_h)
    nmap = NucleationMap(kin, offcut, POLYTYPES, n_phi=int(proc.get("n_phi", 36)),
                         tsd_density_cm2=float(proc.get("tsd_density_cm2", 1e3)), edge_window_mm=float(proc.get("edge_window_mm", 10.0)))
    startup = {"sigma_peak_pump": 0.0, "sigma_peak_first_hour": 0.0, "S_edge_peak_startup": 1.0}
    poly = PolyDeposit(F, edge_window_mm=float(proc.get("edge_window_mm", 10.0)))
    z_seed_mm = float(F.case.zf[np.nonzero((F.cg.role == "seed").any(axis=1))[0].min()] * 1e3) if (F.cg.role == "seed").any() else 0.0
    series, profiles, snapshots = [], [], []
    hazard = {a: None for a in POLYTYPES}
    r_front = None
    peak_sigma = None
    chem = {"aC_min": None, "aC_max": None, "aSi_max": None, "h_C_rich": 0.0, "h_Si_rich": 0.0, "Si_wall_mol": 0.0, "Si_leak_mol": 0.0, "Ra_max": 0.0}
    last_field_t = -1e9

    t_prev = 0.0
    for k, t_k in enumerate(times):
        dt_out = (t_k - t_prev) * 3600.0
        F.advance(t_k - t_prev, dt_max=dt_s)
        t_prev = t_k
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
            h_mm = np.array([boule.th[f["i"]] * 1e3 for f in fr])
            gT, dsdT = front_gradients(F, fr, src)
            fst, edge_now, _L, _facet, _lk = nmap.step(F.t, dt_out, rc["stage"], r, h_mm, sig, Ts, boule.seed_radius_mm(),
                                                       tr.front.get("walls", []) + tr.front.get("poly", []), (boule.seed_radius_mm(), fr[-1]["z_mm"]), gT, dsdT)
            row.update(facet_diameter_mm=fst["facet_diameter_mm"], facet_offset_mm=float(np.hypot(*fst["facet_center_mm"])) if fst["facet_area_mm2"] > 0 else 0.0,
                       front_slope_max_deg=fst["max_front_slope_deg"], facet_lag_mm=fst["facet_lag_mm"], sigma_facet=fst["sigma_facet"],
                       grad_T_crystal_K_mm=fst["grad_T_K_mm"], margin_4H=fst["nucleation_margin"].get("4H", 0.0),
                       margin_6H=fst["nucleation_margin"].get("6H", 0.0), margin_3C=fst["nucleation_margin"].get("3C", 0.0), terrace_facet_nm=fst["L_max_nm"],
                       expected_nuclei_map_so_far=float(sum(nmap.H_stage.values())),
                       S_edge_max=edge_now["S_max"] if edge_now else None)
            if rc["stage"] == "Pump-down":
                startup["sigma_peak_pump"] = max(startup["sigma_peak_pump"], float(sig.max()))
            if rc["stage"] in ("Pump-down", "Growth") and F.t <= recipe_growth_start(F.recipe) + 1.0 + 1e-9:
                if rc["stage"] == "Growth":
                    startup["sigma_peak_first_hour"] = max(startup["sigma_peak_first_hour"], float(sig.max()))
                if edge_now:
                    startup["S_edge_peak_startup"] = max(startup["S_edge_peak_startup"], edge_now["S_max"])
            for a in POLYTYPES:
                inc = lk.nucleation_rate_m2_s[a] * dt_out
                hazard[a] = inc if hazard[a] is None or len(hazard[a]) != len(inc) else hazard[a] + inc
            r_front = r
            peak_sigma = sig if peak_sigma is None or len(peak_sigma) != len(sig) else np.maximum(peak_sigma, sig)
            boule.grow({f["i"]: f["rate_mm_h"] / 3.6e6 for f in fr}, dt_out)
            fr_edges_now = np.concatenate([[0.0], 0.5 * (r[1:] + r[:-1]), [boule.seed_radius_mm()]]) * 1e-3
            area_now = np.pi * (fr_edges_now[1:] ** 2 - fr_edges_now[:-1] ** 2)
            row.update(sigma_v_center=float(sig[0]), sigma_v_edge=float(sig[-1]), sigma_v_max=float(sig.max()),
                       rate_center_mm_h=float(rate[0]), rate_edge_mm_h=float(rate[-1]),
                       expected_nuclei_so_far=float(sum(np.sum(hazard[a_] * area_now) for a_ in POLYTYPES)), rate_mean_mm_h=float(np.average(rate, weights=[f["area_m2"] for f in fr])),
                       sigma_terrace_max=float(np.max(lk.max_terrace_supersaturation)),
                       thickness_center_mm=float(boule.th[boule.cols.min()] * 1e3) if len(boule.cols) else 0.0,
                       source_flux_mol_s=tr.source_flux_mol_s)
            aC = np.array([f["a_C"] for f in fr])
            aSi = np.array([f["a_Si"] for f in fr])
            reg = [f["regime"] for f in fr]
            nC, nS = reg.count("C-rich"), reg.count("Si-rich")
            row.update(a_C_center=float(aC[0]), a_C_edge=float(aC[-1]), a_C_max=float(aC.max()), a_Si_max=float(aSi.max()),
                       C_Si_center=float(fr[0]["C_Si_vapour"]), faces_C_rich=nC, faces_Si_rich=nS,
                       Si_wall_uptake_mol_s=tr.balance["Si"]["wall"], Si_leak_mol_s=tr.balance["Si"]["leak"], rayleigh=tr.rayleigh)
            chem["aC_min"] = float(aC.min()) if chem["aC_min"] is None else min(chem["aC_min"], float(aC.min()))
            chem["aC_max"] = float(aC.max()) if chem["aC_max"] is None else max(chem["aC_max"], float(aC.max()))
            chem["aSi_max"] = float(aSi.max()) if chem["aSi_max"] is None else max(chem["aSi_max"], float(aSi.max()))
            chem["h_C_rich"] += dt_out / 3600.0 * (nC > 0)
            chem["h_Si_rich"] += dt_out / 3600.0 * (nS > 0)
            chem["Si_wall_mol"] += tr.balance["Si"]["wall"] * dt_out
            chem["Si_leak_mol"] += tr.balance["Si"]["leak"] * dt_out
            chem["Ra_max"] = max(chem["Ra_max"], tr.rayleigh)
            profiles.append({"t_h": F.t, "r_mm": _round(r, 2), "T_K": _round(Ts, 1), "sigma_v": np.round(sig, 6).tolist(),
                             "rate_mm_h": _round(rate, 4), "sigma_terrace_max": np.round(lk.max_terrace_supersaturation, 8).tolist(),
                             "a_C": np.round(aC, 5).tolist(), "a_Si": np.round(aSi, 5).tolist(), "regime": reg,
                             "C_Si": np.round([f["C_Si_vapour"] for f in fr], 5).tolist(),
                             "p_face": {s: _round([f["p_face"][s] for f in fr], 3) for s in SPECIES}})
        if tr is not None:
            # source bed (graphitization / recrystallization) and polycrystal deposits evolve with the transport rates
            F.bed.update(tr.front["bed"]["si_out"], tr.front["bed"]["c_out"], dt_out)
            fe = (boule.seed_radius_mm(), tr.front["faces"][-1]["z_mm"] if tr.front["faces"] else z_seed_mm)
            poly.step(tr, dt_out, F.t, fe)
            row.update(F.bed.stats())
            row.update(poly.stats())
            row["Si_poly_mol_s"] = tr.balance["Si"].get("poly", 0.0)
            row["Si_source_mol_s"] = tr.balance["Si"]["source"]
            row["Si_crystal_mol_s"] = tr.balance["Si"]["crystal"]
        if F.t - last_field_t >= fields_every_h - 1e-9 or k == len(times) - 1:
            snapshots.append(field_snapshot(F, tr, boule, poly))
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
    nominal_total = sum(nuclei.values()) if nuclei else 0.0
    nm = nmap.result()
    total = sum(nm["expected_nuclei"].values()) if nm["expected_nuclei"] else 0.0
    last_facet = nm["facet_history"][-1] if nm["facet_history"] else {}
    summary = {
        "furnace": spec.get("name"), "duration_h": F.t, "seed_diameter_mm": 2 * boule.seed_radius_mm(),
        "offcut_deg": offcut, "terrace_width_nm": terrace_m * 1e9,
        "final_thickness_center_mm": float(boule.th[boule.cols.min()] * 1e3) if len(boule.cols) else 0.0,
        "final_thickness_edge_mm": float(boule.th[boule.cols.max()] * 1e3) if len(boule.cols) else 0.0,
        "peak_sigma_v": float(np.max(peak_sigma)) if peak_sigma is not None else 0.0,
        "expected_2D_nuclei": nm["expected_nuclei"], "expected_2D_nuclei_total": total,
        "expected_2D_nuclei_nominal_terrace": nuclei, "expected_2D_nuclei_nominal_total": nominal_total,
        "foreign_polytype_fraction": (nm["expected_nuclei"].get("6H", 0) + nm["expected_nuclei"].get("3C", 0)) / total if total > 0 else 0.0,
        "facet_share_of_nuclei": sum(nm["facet_nuclei"].values()) / total if total > 0 else 0.0,
        "nuclei_by_stage": nm["by_stage"], "nucleation_margin_max": nm["margin_max"], "final_facet_diameter_mm": last_facet.get("facet_diameter_mm", 0.0),
        "final_facet_center_mm": last_facet.get("facet_center_mm", [None, None]),
        "edge_S_max": nm["edge"]["S_max"], "edge_expected_nuclei": nm["edge"]["expected_edge_nuclei"],
        "edge_hours_above_onset": nm["edge"]["hours_above_onset"], "edge_onset_S": nm.get("edge_onset_S"),
        "startup": startup,
        **({f"final_{k}": v for k, v in F.bed.stats().items()} if getattr(F, "bed", None) is not None else {}),
        **{f"final_{k}": v for k, v in poly.stats().items()},
        "P_step_flow_only": float(math.exp(-total)),
        "max_generator_kW": max(r["generator_W"] for r in series) / 1e3,
        "front_a_C_range": [chem["aC_min"], chem["aC_max"]], "front_a_Si_max": chem["aSi_max"],
        "hours_with_C_rich_front": chem["h_C_rich"], "hours_with_Si_rich_front": chem["h_Si_rich"],
        "Si_taken_up_by_walls_g": chem["Si_wall_mol"] * 28.0855, "Si_lost_through_walls_g": chem["Si_leak_mol"] * 28.0855,
        "max_rayleigh": chem["Ra_max"], "surface_model": proc.get("surface_model", "stoichiometric"),
        "wall_condition": proc.get("wall_condition", "reactive"),
        "problems": cg.problems, "runtime_s": time.time() - t_wall,
    }
    return {
        "schema": RESULT_SCHEMA, "summary": summary, "series": series, "seed_profiles": profiles,
        "fields": snapshots, "geometry": geometry_payload(F),
        "nucleation": {"r_mm": _round(r_front, 2) if r_front is not None else [],
                       "hazard_per_m2": {a: (np.asarray(hazard[a]).tolist() if hazard[a] is not None else []) for a in POLYTYPES},
                       "peak_sigma_v": np.round(peak_sigma, 6).tolist() if peak_sigma is not None else []},
        "nucleation_map": nm,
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


def field_snapshot(F: Furnace, tr=None, boule=None, poly=None) -> dict:
    T = np.where(F.case.active | F.case.cold, F.T, np.nan)
    snap = {"t_h": F.t, "T_K": np.round(np.nan_to_num(T, nan=0.0), 1).tolist(), "Q_W_m3": None, "power_W": F.P}
    if boule is not None:
        snap["boule_mm"] = np.round(boule.th * 1e3, 4).tolist()
    q = F.P * F.ind.weights / F.case.vol
    snap["Q_W_m3"] = np.round(q, 0).tolist()
    if tr is not None:
        snap["p_Pa"] = {s: np.round(np.nan_to_num(tr.p[s], nan=0.0), 3).tolist() for s in SPECIES}
    if getattr(F, "bed", None) is not None:
        snap["bed"] = F.bed.snapshot()
    if poly is not None:
        snap["poly"] = poly.snapshot()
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
        out["balance"] = tr.balance
        out["rayleigh"] = tr.rayleigh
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
