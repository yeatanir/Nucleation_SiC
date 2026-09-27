#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from sic_pvt.plotting import save_flux_multiplier, save_pressure_history
from sic_pvt.recipe import Recipe, recipe_alternatives
from sic_pvt.gas_transport import RegimeAwarePressureTransport


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="configs/reduced_current_recipe.yaml")
    parser.add_argument("--ensemble", type=int, default=1)
    parser.add_argument("--output", default="outputs/current_vs_counterfactuals")
    args = parser.parse_args()

    with Path(args.config).open("r", encoding="utf-8") as handle:
        config = yaml.safe_load(handle)
    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)

    current = Recipe.from_current_yaml(config["recipe"])
    recipes = recipe_alternatives(current)
    save_pressure_history(recipes, out / "pressure_histories.png")
    save_flux_multiplier(recipes, out / "flux_multipliers.png")

    rows = []
    transport = RegimeAwarePressureTransport(
        diffusive_transition_torr=float(config["transport"].get("diffusive_transition_Torr", 20.0))
    )
    for name, recipe in recipes.items():
        t = np.linspace(float(recipe.t_min[0]), float(recipe.t_min[-1]), 1001)
        pressure = recipe.pressure_at(t)
        raw_inverse_multiplier = float(config["transport"]["reference_pressure_Torr"]) / pressure
        diffusive_factor = transport.pressure_factor(pressure)
        resolved = np.isfinite(diffusive_factor)
        diffusive_exposure = float(np.trapezoid(np.nan_to_num(diffusive_factor, nan=0.0), t * 60.0))
        legacy_exposure = float(np.trapezoid(raw_inverse_multiplier, t * 60.0))
        rows.append(
            {
                "recipe": name,
                "duration_min": float(recipe.t_min[-1]),
                "min_pressure_Torr": float(np.min(pressure)),
                "resolved_diffusive_window_min": float(np.trapezoid(resolved.astype(float), t)),
                "max_resolved_diffusive_factor": float(np.nanmax(diffusive_factor)),
                "resolved_diffusive_exposure_s": diffusive_exposure,
                "legacy_full_1_over_P_exposure_s": legacy_exposure,
            }
        )
    summary = pd.DataFrame(rows)
    summary.to_csv(out / "recipe_summary.csv", index=False)

    report = [
        "# Reduced Recipe Comparison",
        "",
        "This Sprint-1 report compares time-dependent pressure histories with the Vallejos-Burgos/Yost/Abrahamson 2026 thermodynamic correction.",
        "The resolved pressure-scaling column applies only below the 20 Torr diffusive-transition guardrail; the full-range `1/P_Ar` exposure is retained as a legacy sensitivity diagnostic.",
        "It reports relative exposure, not calibrated 3C/6H probabilities.",
        "",
        f"Ensemble argument received: {args.ensemble}. Stochastic KMC ensembles are not enabled in Sprint 1.",
        "",
        "## Summary",
        "",
        "```text",
        summary.to_string(index=False),
        "```",
        "",
        "## Caveats",
        "",
        "- Source vapor equilibrium is now graphite-buffered SiC(s)+C(graphite), not a forced congruent SiC vapor.",
        "- Ar pressure does not directly set equilibrium Si/C at fixed temperature; it controls delivery through transport.",
        "- Surface diffusion barriers, step attachment barriers, ES barriers, and polytype line tensions remain uncalibrated.",
        "- The Tairov composition-relaxation diffusivities are not used as terrace adatom diffusivities.",
        "- Furnace stages outside the transcribed ramp remain unverified and should not be used for publication-quality claims.",
    ]
    (out / "recipe_comparison.md").write_text("\n".join(report), encoding="utf-8")
    print(f"Wrote {out / 'recipe_comparison.md'}")


if __name__ == "__main__":
    main()
