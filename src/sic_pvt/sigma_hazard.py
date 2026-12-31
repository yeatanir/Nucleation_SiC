"""Wafer-scale nucleation hazard driven by supersaturation (BCF with desorption + classical 2D nucleation).

Used by :func:`sic_pvt.wafer_model.evaluate_wafer_recipe` and
:func:`sic_pvt.cfd_coupling.evaluate_steady_cfd_wafer` when the config carries a
``kinetics`` section. The legacy flux-power-law hazard is still computed and
reported under ``legacy_*`` keys for comparison.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from sic_pvt.surface_kinetics import SurfaceKineticsParameters, local_kinetics

FOREIGN = ("6H", "3C", "15R")


def integrate_sigma_hazard(
    sigma_v_time,
    t_s,
    temperature_k,
    terrace_width_m,
    params: SurfaceKineticsParameters,
    *,
    polytypes=("4H", "6H", "3C"),
    rate_multiplier=None,
    n_points: int = 21,
):
    """Integrate the terrace-averaged 2D nucleation rate over time for every cell.

    sigma_v_time: (n_time, n_cell) vapour supersaturation at the seed.
    rate_multiplier: optional callable (alpha, time_index) -> (n_cell,) factor (Ce/N hooks, edge zone).
    Returns hazards per polytype [m⁻²], final-step LocalKinetics, and the peak σ_s,max over time.

    Cells with identical (σ_v history, T, L, multipliers) are evaluated once: axisymmetric fields on a
    polar mesh otherwise repeat every ring n_azimuthal times.
    """
    sig = np.nan_to_num(np.asarray(sigma_v_time, dtype=float), nan=0.0)
    t = np.asarray(t_s, dtype=float)
    n_time, n_cell = sig.shape
    temp = np.broadcast_to(np.asarray(temperature_k, dtype=float), (n_cell,))
    width = np.broadcast_to(np.asarray(terrace_width_m, dtype=float), (n_cell,))
    mults = {}
    if rate_multiplier is not None:
        for alpha in polytypes:
            mults[alpha] = np.vstack([np.broadcast_to(np.asarray(rate_multiplier(alpha, k), dtype=float), (n_cell,)) for k in range(n_time)])
    key_parts = [sig.T, temp[:, None], width[:, None]] + [m.T for m in mults.values()]
    keys = np.round(np.hstack(key_parts), 12)
    _, first, inverse = np.unique(keys, axis=0, return_index=True, return_inverse=True)
    inverse = inverse.ravel()
    su, tu, wu = sig[:, first], temp[first], width[first]
    rates = {a: np.zeros((n_time, len(first))) for a in polytypes}
    smax_peak = np.full(len(first), -np.inf)
    last = None
    for k in range(n_time):
        for alpha in polytypes:
            mult = mults[alpha][k, first] if mults else 1.0
            lk = local_kinetics(su[k], tu, wu, params, polytypes=(alpha,), n_points=n_points, rate_multiplier=mult)
            rates[alpha][k] = lk.nucleation_rate_m2_s[alpha]
        smax_peak = np.maximum(smax_peak, lk.max_terrace_supersaturation)
        last = lk
    if n_time > 1:
        hazards = {a: np.trapezoid(r, t, axis=0)[inverse] for a, r in rates.items()}
    else:
        hazards = {a: (r[0] * float(t[0]))[inverse] for a, r in rates.items()}
    last_full = type(last)(*[(v[inverse] if isinstance(v, np.ndarray) and v.shape[:1] == (len(first),) else
                              ({kk: vv[inverse] for kk, vv in v.items()} if isinstance(v, dict) else v)) for v in last.__dict__.values()])
    return hazards, last_full, smax_peak[inverse]


def attach_sigma_results(df: pd.DataFrame, summary: dict, *, hazards: dict, last, smax_peak, sigma_v_final, area_m2,
                         params: SurfaceKineticsParameters, sigma_source: str) -> None:
    """Add σ-model columns to df, move legacy summary metrics to ``legacy_*`` and make σ-model metrics primary."""
    for key in [k for k in list(summary) if k.startswith(("expected_", "probability_any", "area_weighted_step_flow", "area_weighted_2D"))]:
        summary[f"legacy_{key}"] = summary.pop(key)
    for key in [c for c in df.columns if c.startswith(("H_", "N_")) or c in ("P_step_flow", "P_2D_nuc", "dominant_polytype")]:
        df.rename(columns={key: f"legacy_{key}"}, inplace=True)

    polytypes = list(hazards)
    h_total = np.sum([hazards[a] for a in polytypes], axis=0)
    expected = h_total * area_m2
    foreign = np.sum([hazards[a] for a in polytypes if a in FOREIGN], axis=0) * area_m2 if any(a in FOREIGN for a in polytypes) else np.zeros_like(expected)
    df["sigma_vapour"] = sigma_v_final
    df["sigma_terrace_max_final"] = last.max_terrace_supersaturation
    df["sigma_terrace_max_peak"] = smax_peak
    df["diffusion_length_nm"] = last.diffusion_length_m * 1e9
    df["capture_efficiency"] = last.capture_efficiency
    df["critical_nucleus_size_final"] = last.critical_nucleus_size
    df["barrier_kT_final"] = last.barrier_kT
    for a in polytypes:
        df[f"H_{a}_m2"] = hazards[a]
        df[f"N_{a}_expected"] = hazards[a] * area_m2
    df["H_total_m2"] = h_total
    df["N_islands_expected"] = expected
    df["P_2D_nuc"] = 1.0 - np.exp(-expected)
    df["P_step_flow"] = np.exp(-expected)
    with np.errstate(invalid="ignore", divide="ignore"):
        df["foreign_fraction_of_nuclei"] = np.where(expected > 0, foreign / expected, 0.0)
    stack = np.vstack([hazards[a] for a in polytypes])
    df["dominant_polytype"] = np.where(stack.max(axis=0) > 0, np.array(polytypes, dtype=object)[np.argmax(stack, axis=0)], "none")

    total_area = float(np.sum(area_m2))
    summary.update({
        "hazard_model": "sigma_bcf_cnt",
        "sigma_source": sigma_source,
        "expected_total_nuclei": float(np.sum(expected)),
        "expected_foreign_nuclei": float(np.sum(foreign)),
        "probability_any_foreign_nucleus": float(1.0 - np.exp(-np.sum(foreign))),
        "area_weighted_step_flow_probability": float(np.sum(area_m2 * np.exp(-expected)) / total_area),
        "area_weighted_2D_probability": float(np.sum(area_m2 * (1.0 - np.exp(-expected))) / total_area),
        "max_vapour_supersaturation": float(np.nanmax(sigma_v_final)),
        "area_weighted_vapour_supersaturation": float(np.nansum(area_m2 * sigma_v_final) / total_area),
        "max_terrace_supersaturation_peak": float(np.nanmax(smax_peak)),
        "edge_energy_eV": params.edge_energy_eV,
        "diffusion_length_ref_nm": params.diffusion_length_ref_m * 1e9,
    })
    for a in polytypes:
        summary[f"expected_{a}_nuclei"] = float(np.sum(hazards[a] * area_m2))
