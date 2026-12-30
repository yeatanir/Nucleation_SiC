#!/usr/bin/env python3
"""Export a nucleation lookup table for coupling into the reactor/growth model.

For a grid of seed temperature T, vapour supersaturation σ_v and terrace width L
(as multiples of the single-bilayer width at the configured off-cut) the table
gives, per polytype, log10 of the terrace-averaged 2D nucleation rate
[nuclei m⁻² s⁻¹], plus σ_s,max/σ_v and the BCF capture efficiency.

The reactor model looks up (T, σ_v, L) at each growth-front node and integrates
rate × area × dt to get expected nuclei and the foreign-polytype fraction.

It also writes an onset table: the σ_v at which 1 nucleus is expected per cm² per
hour, for a sweep of diffusion length and terrace width (the two levers that
decide whether step flow survives).
"""

from __future__ import annotations

import argparse
import json
from dataclasses import asdict, replace
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sic_pvt.config import load_config  # noqa: E402
from sic_pvt.surface_kinetics import SurfaceKineticsParameters, local_kinetics, surface_kinetics_from_config  # noqa: E402

BILAYER_M = 2.51325e-10


def onset_sigma(params, temperature_k, width_m, target_rate_m2_s, polytype="4H"):
    grid = np.logspace(-3, 1.5, 400)
    lk = local_kinetics(grid, temperature_k, np.full_like(grid, width_m), params, polytypes=(polytype,), n_points=21)
    r = lk.nucleation_rate_m2_s[polytype]
    idx = np.nonzero(r >= target_rate_m2_s)[0]
    return float(grid[idx[0]]) if len(idx) else float("inf")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default="configs/kinetics_sigma_default.yaml")
    ap.add_argument("--offcut-deg", type=float, default=4.0)
    ap.add_argument("--output", default="outputs/coupling/nucleation_table.json")
    args = ap.parse_args()

    cfg = load_config(args.config)
    params = surface_kinetics_from_config(cfg.get("kinetics")) or SurfaceKineticsParameters()
    w1 = BILAYER_M / np.tan(np.radians(args.offcut_deg))
    temps = np.arange(2200.0, 2451.0, 25.0)
    sigmas = np.logspace(-2, 1.3, 34)
    mults = np.array([1, 2, 4, 8, 16, 32], dtype=float)
    polytypes = ("4H", "6H", "3C")

    shape = (len(temps), len(sigmas), len(mults))
    log_rate = {a: np.full(shape, -300.0) for a in polytypes}
    smax_ratio = np.zeros(shape)
    eta = np.zeros(shape)
    for i, t in enumerate(temps):
        S, M = np.meshgrid(sigmas, mults, indexing="ij")
        lk = local_kinetics(S.ravel(), t, (M * w1).ravel(), params, polytypes=polytypes, n_points=31)
        for a in polytypes:
            with np.errstate(divide="ignore"):
                log_rate[a][i] = np.maximum(np.log10(lk.nucleation_rate_m2_s[a]), -300.0).reshape(S.shape)
        smax_ratio[i] = (lk.max_terrace_supersaturation / S.ravel()).reshape(S.shape)
        eta[i] = lk.capture_efficiency.reshape(S.shape)

    # onset map: σ_v for 1 nucleus per cm² per hour
    target = 1.0 / (1e-4 * 3600.0)
    onset = []
    for xs_nm in (2.0, 5.0, 10.0, 20.0, 50.0):
        p = replace(params, diffusion_length_ref_m=xs_nm * 1e-9, reference_temperature_k=2319.15)
        row = {"diffusion_length_nm": xs_nm}
        for m in mults:
            row[f"{int(m)}BL"] = onset_sigma(p, 2319.15, m * w1, target)
        onset.append(row)

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)
    meta = asdict(params)
    meta = {k: (None if isinstance(v, float) and not np.isfinite(v) else v) for k, v in meta.items()}
    doc = {
        "schema": "sic_pvt.nucleation_table.v1",
        "units": {"T": "K", "sigma_v": "1 (S_eff - 1)", "terrace_width": "m", "log10_rate": "log10(nuclei m^-2 s^-1)"},
        "axes": {"T_K": temps.tolist(), "sigma_v": sigmas.tolist(), "terrace_multiplier_BL": mults.tolist(),
                 "terrace_width_m": (mults * w1).tolist(), "offcut_deg": args.offcut_deg},
        "index_order": ["T", "sigma_v", "terrace_multiplier"],
        "log10_rate": {a: np.round(v, 3).tolist() for a, v in log_rate.items()},
        "sigma_terrace_max_over_sigma_v": np.round(smax_ratio, 6).tolist(),
        "capture_efficiency": np.round(eta, 6).tolist(),
        "onset_sigma_for_1_per_cm2_per_h_at_2319K": onset,
        "parameters": meta,
        "status": "priors; calibrate edge_energy_eV and diffusion_length against AFM/KMC before using absolute counts",
    }
    out.write_text(json.dumps(doc))
    print(f"wrote {out} ({out.stat().st_size / 1024:.0f} KB)")
    print("onset σ_v (1 nucleus / cm² / h, 2319 K):")
    hdr = "x_s nm | " + " | ".join(f"{int(m)}BL" for m in mults)
    print(hdr)
    for row in onset:
        print(f"{row['diffusion_length_nm']:6.0f} | " + " | ".join(
            ("  —  " if not np.isfinite(row[f'{int(m)}BL']) else f"{row[f'{int(m)}BL']:.3g}") for m in mults))


if __name__ == "__main__":
    main()
