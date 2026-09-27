#!/usr/bin/env python3
from __future__ import annotations

import argparse
from copy import deepcopy
from pathlib import Path
import sys

import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from run_wafer_maps import build_model_config, load_config, write_summary_report
from sic_pvt.plotting import save_sensitivity_boxplot
from sic_pvt.recipe import Recipe
from sic_pvt.wafer_model import evaluate_wafer_recipe, wafer_recipe_suite


def sensitivity_cases(base: dict):
    yield "base", base
    variations = {
        "terrace.edge_multiplier_BL": [1.0, 2.0, 4.0, 8.0],
        "surface.surface_diffusivity_m2_s": [3.0e-9, 1.0e-8, 3.0e-8],
        "flux_modifier.radial_edge_gain": [0.0, 0.1, 0.3],
        "temperature_field.edge_delta_C": [-20.0, -10.0, 0.0],
        "nucleation.base_rate_scale": [0.1, 1.0, 10.0],
        "nucleation.buildup_exponent": [1.5, 2.0, 3.0],
        "transport.diffusive_transition_Torr": [10.0, 20.0, 35.0],
    }
    for path, values in variations.items():
        for value in values:
            case = deepcopy(base)
            label = f"{path}={value}"
            if path == "nucleation.base_rate_scale":
                for key in case["nucleation"]["base_rate_m2_s"]:
                    case["nucleation"]["base_rate_m2_s"][key] = float(case["nucleation"]["base_rate_m2_s"][key]) * float(value)
            else:
                section, key = path.split(".", maxsplit=1)
                case[section][key] = value
            yield label, case


def downsample_for_sensitivity(config: dict, n_radial: int, n_azimuthal: int, n_time: int) -> dict:
    case = deepcopy(config)
    case["wafer"]["n_radial"] = n_radial
    case["wafer"]["n_azimuthal"] = n_azimuthal
    case["comparison"]["n_time"] = n_time
    return case


def write_sensitivity_report(df: pd.DataFrame, output: Path) -> None:
    pivot = df.pivot_table(index="case", columns="recipe", values="expected_foreign_nuclei", aggfunc="first")
    lines = [
        "# 165-mm Wafer Sensitivity Report",
        "",
        "This is a one-at-a-time sensitivity sweep around the reduced wafer model. Multiplicative kinetic/spatial factors mostly change absolute hazard, while pressure-threshold and buildup-exponent assumptions change recipe ratios.",
        "",
    ]
    if "instant_drop" in pivot and "current" in pivot:
        ratio = pivot["instant_drop"] / pivot["current"]
        lines.extend(
            [
                "## Instant Drop / Current Foreign-Hazard Ratio",
                "",
                f"min: {ratio.min():.3g}",
                f"median: {ratio.median():.3g}",
                f"max: {ratio.max():.3g}",
                "",
                "Lowest-ratio cases:",
                "",
                "```text",
                ratio.sort_values().head(6).to_string(),
                "```",
                "",
                "Highest-ratio cases:",
                "",
                "```text",
                ratio.sort_values().tail(6).to_string(),
                "```",
                "",
            ]
        )
    lines.extend(
        [
            "## Caveat",
            "",
            "These are not calibrated absolute polytype predictions. Shiramomo 2012/Kakimoto 2011 and C-face barrier acquisition remain required.",
        ]
    )
    (output / "sensitivity_report.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="configs/wafer_165mm_reduced.yaml")
    parser.add_argument("--output", default="outputs/wafer_sensitivity")
    parser.add_argument("--n-radial", type=int, default=30)
    parser.add_argument("--n-azimuthal", type=int, default=72)
    parser.add_argument("--n-time", type=int, default=241)
    args = parser.parse_args()

    config_path = Path(args.config)
    base = load_config(config_path)
    base = downsample_for_sensitivity(base, args.n_radial, args.n_azimuthal, args.n_time)
    current = Recipe.from_current_yaml(base["recipe"])
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)

    rows = []
    for label, case_config in sensitivity_cases(base):
        model = build_model_config(case_config)
        recipes = wafer_recipe_suite(current, hold_min=float(case_config["comparison"].get("hold_min", 150.0)))
        for recipe_name, recipe in recipes.items():
            _, summary = evaluate_wafer_recipe(model, recipe, n_time=int(case_config["comparison"]["n_time"]))
            summary["case"] = label
            summary["recipe"] = recipe_name
            rows.append(summary)

    df = pd.DataFrame(rows)
    df.to_csv(output / "wafer_sensitivity.csv", index=False)
    write_summary_report(df, output, config_path)
    write_sensitivity_report(df, output)
    save_sensitivity_boxplot(
        df,
        output / "expected_foreign_nuclei_sensitivity.png",
        "expected_foreign_nuclei",
        title="Foreign-Nucleus Sensitivity by Recipe",
        ylabel="expected 3C + 6H nuclei",
    )

    pivot = df.pivot_table(index="case", columns="recipe", values="expected_foreign_nuclei", aggfunc="first")
    if "current" in pivot and "instant_drop" in pivot:
        ratio = pivot["instant_drop"] / pivot["current"]
        ratio.to_csv(output / "instant_drop_over_current_foreign_ratio.csv", header=["ratio"])
    print(f"Wrote sensitivity outputs to {output}")


if __name__ == "__main__":
    main()
