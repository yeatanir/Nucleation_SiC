#!/usr/bin/env python3
from __future__ import annotations

import argparse
from copy import deepcopy
from pathlib import Path
import sys

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from run_wafer_maps import build_model_config, load_config, save_map_manifest, save_standard_maps
from sic_pvt.plotting import save_recipe_metric_bars
from sic_pvt.recipe import Recipe
from sic_pvt.wafer_model import evaluate_wafer_recipe


def ce_matrix_cases(base: dict):
    cases = {
        "no_ce_minimal_n2": {
            "ce_coverage": 0.0,
            "n2_activity": 0.0,
            "n2_start_min": 0.0,
            "ce_n_macrostep_gain": 0.0,
        },
        "ceo2_preload_minimal_n2": {
            "ce_coverage": 0.35,
            "n2_activity": 0.0,
            "n2_start_min": 0.0,
            "ce_n_macrostep_gain": 0.0,
        },
        "no_ce_n2_from_start": {
            "ce_coverage": 0.0,
            "n2_activity": 1.0,
            "n2_start_min": 0.0,
            "ce_n_macrostep_gain": 0.0,
        },
        "ceo2_preload_n2_from_start": {
            "ce_coverage": 0.35,
            "n2_activity": 1.0,
            "n2_start_min": 0.0,
            "ce_n_macrostep_gain": 0.0,
        },
        "ceo2_preload_delayed_n2": {
            "ce_coverage": 0.35,
            "n2_activity": 1.0,
            "n2_start_min": 108.0,
            "ce_n_macrostep_gain": 0.0,
        },
        "high_ceo2_high_n2_macrostep_stress": {
            "ce_coverage": 0.75,
            "n2_activity": 1.0,
            "n2_start_min": 0.0,
            "ce_n_macrostep_gain": 4.0,
        },
    }
    for label, settings in cases.items():
        case = deepcopy(base)
        case["surface_chemistry"] = _surface_chemistry_block(settings)
        yield label, case


def _surface_chemistry_block(settings: dict) -> dict:
    return {
        "note": "CeO2 wafer-preload/N2 sensitivity matrix. Values are dimensionless proxies.",
        "ce_preload": {
            "coverage": settings["ce_coverage"],
            "depletion_tau_min": 60.0,
            "radial_edge_gain": 0.0,
            "azimuthal_gain": 0.0,
        },
        "n2": {
            "activity": settings["n2_activity"],
            "start_min": settings["n2_start_min"],
        },
        "effects": {
            "surface_flux_gain_per_ce": 0.25,
            "step_capture_gain_per_ce": 0.5,
            "ce_barrier_shift_eV": {"4H": 0.0, "6H": 0.12, "3C": 0.18},
            "n2_barrier_shift_eV": {"4H": 0.0, "6H": -0.03, "3C": 0.0},
            "ce_n_barrier_shift_eV": {"4H": 0.0, "6H": 0.05, "3C": 0.02},
            "ce_n_macrostep_hazard_gain": settings["ce_n_macrostep_gain"],
        },
    }


def write_report(summary: pd.DataFrame, output: Path, config_path: Path) -> None:
    lines = [
        "# CeO2 Wafer-Preload Matrix",
        "",
        f"Base config: `{config_path}`",
        "",
        "This is a reduced sensitivity model for experiment design. It is not a calibrated Ce thermochemistry or DFT result.",
        "",
        "Interpretation rules:",
        "",
        "- Compare conditions only by relative movement of the reduced hazard metrics.",
        "- `ceo2_preload_minimal_n2` tests whether a surface-active CeO2 layer could suppress foreign 2D nucleation without N2.",
        "- `ceo2_preload_n2_from_start` and `ceo2_preload_delayed_n2` separate Ce from Ce x N timing.",
        "- `high_ceo2_high_n2_macrostep_stress` is deliberately pessimistic: it represents step pinning/bunching risk, not a recommended condition.",
        "",
        "```text",
        summary.to_string(index=False),
        "```",
    ]
    (output / "ce_preload_matrix_summary.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--base-config", default="configs/wafer_165mm_reduced.yaml")
    parser.add_argument("--output", default="outputs/ceo2_preload_matrix")
    parser.add_argument("--n-time", type=int, default=721)
    args = parser.parse_args()

    base_path = Path(args.base_config)
    base = load_config(base_path)
    recipe = Recipe.from_current_yaml(base["recipe"])
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)

    rows = []
    for label, case_config in ce_matrix_cases(base):
        model = build_model_config(case_config)
        df, summary = evaluate_wafer_recipe(model, recipe, n_time=args.n_time)
        summary["condition"] = label
        rows.append(summary)
        case_dir = output / label
        case_dir.mkdir(parents=True, exist_ok=True)
        df.to_csv(case_dir / "wafer_cells.csv", index=False)
        save_standard_maps(df, case_dir)
        save_map_manifest(case_dir)

    summary_df = pd.DataFrame(rows)
    summary_df.to_csv(output / "ce_preload_matrix_summary.csv", index=False)
    plot_df = summary_df.copy()
    plot_df["recipe"] = plot_df["condition"]
    save_recipe_metric_bars(
        plot_df,
        output / "expected_foreign_nuclei_by_condition.png",
        "expected_foreign_nuclei",
        title="Expected Foreign Nuclei by CeO2/N2 Condition",
        ylabel="expected 3C + 6H nuclei",
        log_scale=True,
    )
    save_recipe_metric_bars(
        plot_df,
        output / "step_flow_probability_by_condition.png",
        "area_weighted_step_flow_probability",
        title="Area-Weighted Step-Flow Probability by Condition",
        ylabel="probability",
    )
    write_report(summary_df, output, base_path)
    print(f"Wrote CeO2 preload matrix to {output}")


if __name__ == "__main__":
    main()
