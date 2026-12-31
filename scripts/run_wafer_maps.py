#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
import shutil
import sys

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sic_pvt.recipe import Recipe
from sic_pvt.wafer_model import (
    evaluate_wafer_recipe,
    wafer_recipe_suite,
)
from sic_pvt.config import build_model_config, load_config, _deep_merge  # noqa: F401  (re-exported for other scripts)


def save_standard_maps(df: pd.DataFrame, output_dir: Path) -> None:
    from sic_pvt.plotting import save_polytype_map, save_wafer_scatter_map

    output_dir.mkdir(parents=True, exist_ok=True)
    save_wafer_scatter_map(df, "T_seed_K", output_dir / "temperature_map.png", title="Seed Temperature (K)")
    save_wafer_scatter_map(df, "J_C_atom_final_proxy", output_dir / "carbon_flux_map.png", title="Final Carbon-Carrier Flux Proxy")
    save_wafer_scatter_map(df, "J_SiC2_final_proxy", output_dir / "SiC2_flux_map.png", title="Final SiC2 Flux Proxy")
    save_wafer_scatter_map(df, "flux_modifier", output_dir / "flux_modifier_map.png", title="Configured Flux Modifier")
    save_wafer_scatter_map(df, "terrace_width_nm", output_dir / "terrace_width_map.png", title="Terrace Width (nm)")
    save_wafer_scatter_map(df, "terrace_multiplier_BL", output_dir / "terrace_multiplier_map.png", title="Terrace Width Multiplier (BL)")
    save_wafer_scatter_map(df, "BCF_n_center_final_proxy", output_dir / "bcf_buildup_map.png", title="Final BCF Center Buildup Proxy", log_scale=True)
    save_wafer_scatter_map(df, "edge_zone", output_dir / "edge_zone_map.png", title="Configured Seed Edge Zone")
    if "Ce_preload_coverage_initial" in df and df["Ce_preload_coverage_initial"].max() > 0:
        save_wafer_scatter_map(
            df,
            "Ce_preload_coverage_initial",
            output_dir / "ce_preload_coverage_initial.png",
            title="Initial CeO2 Preload Coverage Proxy",
        )
        save_wafer_scatter_map(
            df,
            "Ce_preload_coverage_final_proxy",
            output_dir / "ce_preload_coverage_final_proxy.png",
            title="Final CeO2 Preload Coverage Proxy",
        )
        save_wafer_scatter_map(
            df,
            "step_capture_multiplier_final_proxy",
            output_dir / "step_capture_multiplier_final_proxy.png",
            title="Final Step-Capture Multiplier Proxy",
        )
    save_wafer_scatter_map(df, "P_step_flow", output_dir / "step_flow_probability.png", title="Probability of No 2D Nucleus")
    save_wafer_scatter_map(df, "H_total_m2", output_dir / "nucleation_hazard_total.png", title="Integrated 2D Hazard per m2", log_scale=True)
    save_wafer_scatter_map(df, "H_4H_m2", output_dir / "nucleation_hazard_4H.png", title="Integrated 4H Hazard per m2", log_scale=True)
    save_wafer_scatter_map(df, "H_6H_m2", output_dir / "nucleation_hazard_6H.png", title="Integrated 6H Hazard per m2", log_scale=True)
    save_wafer_scatter_map(df, "H_3C_m2", output_dir / "nucleation_hazard_3C.png", title="Integrated 3C Hazard per m2", log_scale=True)
    save_polytype_map(df, output_dir / "predicted_polytype_map.png")


def save_map_manifest(output_dir: Path) -> None:
    lines = [
        "# Wafer Map Manifest",
        "",
        "These maps are reduced-model diagnostics. If several maps look spatially similar, that is a model result from the current assumptions:",
        "",
        "- flux has only the configured smooth radial modifier;",
        "- terrace width has only the configured smooth radial bunching field;",
        "- polytype hazards currently share the same spatial BCF driver and differ only by uncalibrated weights;",
        "- the high-pressure regime above 20 Torr is intentionally unresolved.",
        "",
        "Driver maps included for sanity checking:",
        "",
        "- `temperature_map.png`",
        "- `flux_modifier_map.png`",
        "- `terrace_multiplier_map.png`",
        "- `bcf_buildup_map.png`",
        "- `edge_zone_map.png`",
        "- `ce_preload_coverage_initial.png` if a CeO2 preload is configured",
        "",
        "Do not interpret visual similarity as validation. Use the recipe summary and sensitivity outputs to judge robustness.",
    ]
    (output_dir / "README.md").write_text("\n".join(lines), encoding="utf-8")


def write_summary_report(summary: pd.DataFrame, output_dir: Path, config_path: Path) -> None:
    lines = [
        "# 165-mm Reduced Wafer Recipe Comparison",
        "",
        f"Config: `{config_path}`",
        "",
        "This is a reduced virtual-wafer calculation. Absolute polytype probabilities are sensitivity outputs until Shiramomo/Kakimoto thermodynamics and C-face kinetic barriers are calibrated.",
        "",
        "`linear_pressure_delayed` is a linear-in-pressure ramp over the full 144 min. It can look artificially low-risk because it delays entry into the resolved low-pressure growth window; it should not be interpreted as a superior growth recipe without comparing growth exposure.",
        "",
        "```text",
        summary.to_string(index=False),
        "```",
        "",
        "Key guardrails:",
        "",
        "- Source vapor is graphite-buffered SiC(s)+C(graphite), loaded from the parameter registry.",
        "- The pressure factor is resolved only below the 20 Torr diffusive-transition guardrail.",
        "- The high-pressure 600 -> 20 Torr regime remains a transport-model gap, not an inverse-pressure extrapolation.",
        "- Tairov composition-relaxation diffusivities are not used as terrace surface diffusivities.",
        "- Similar-looking wafer maps are expected when all fields are configured as smooth radial scalars; see each map directory README.",
    ]
    (output_dir / "wafer_recipe_summary.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    from sic_pvt.plotting import save_recipe_metric_bars

    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="configs/wafer_165mm_reduced.yaml")
    parser.add_argument("--output", default="outputs/recipe_comparison_165mm")
    parser.add_argument("--wafer-maps-output", default="outputs/wafer_maps")
    args = parser.parse_args()

    config_path = Path(args.config)
    config = load_config(config_path)
    model = build_model_config(config)
    current = Recipe.from_current_yaml(config["recipe"])
    recipes = wafer_recipe_suite(current, hold_min=float(config["comparison"].get("hold_min", 150.0)))
    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)

    rows = []
    current_df = None
    for name, recipe in recipes.items():
        recipe_dir = output / name
        recipe_dir.mkdir(parents=True, exist_ok=True)
        df, summary = evaluate_wafer_recipe(model, recipe, n_time=int(config["comparison"].get("n_time", 721)))
        df.to_csv(recipe_dir / "wafer_cells.csv", index=False)
        save_standard_maps(df, recipe_dir)
        save_map_manifest(recipe_dir)
        rows.append(summary)
        if name == "current":
            current_df = df

    summary_df = pd.DataFrame(rows)
    summary_df.to_csv(output / "wafer_recipe_summary.csv", index=False)
    save_recipe_metric_bars(
        summary_df,
        output / "expected_foreign_nuclei_by_recipe.png",
        "expected_foreign_nuclei",
        title="Expected Foreign Nuclei by Recipe",
        ylabel="expected 3C + 6H nuclei",
        log_scale=True,
    )
    save_recipe_metric_bars(
        summary_df,
        output / "resolved_diffusive_window_by_recipe.png",
        "resolved_diffusive_window_min",
        title="Resolved Diffusive-Window Duration by Recipe",
        ylabel="minutes below 20 Torr",
    )
    save_recipe_metric_bars(
        summary_df,
        output / "time_to_20_torr_by_recipe.png",
        "time_to_20_torr_min",
        title="Time to Enter Resolved Diffusive Window",
        ylabel="minutes until P <= 20 Torr",
    )
    save_recipe_metric_bars(
        summary_df,
        output / "resolved_growth_exposure_by_recipe.png",
        "resolved_growth_exposure_proxy",
        title="Resolved Growth-Exposure Proxy by Recipe",
        ylabel="integral carbon-limited source flux proxy dt",
        log_scale=True,
    )
    write_summary_report(summary_df, output, config_path)

    wafer_maps_output = Path(args.wafer_maps_output)
    if current_df is not None:
        save_standard_maps(current_df, wafer_maps_output)
        save_map_manifest(wafer_maps_output)
        shutil.copy2(output / "wafer_recipe_summary.csv", wafer_maps_output / "wafer_recipe_summary.csv")
    print(f"Wrote wafer comparison to {output}")
    print(f"Wrote current wafer maps to {wafer_maps_output}")


if __name__ == "__main__":
    main()
