#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
import shutil
import sys

import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sic_pvt.provenance import ParameterRegistry
from sic_pvt.recipe import Recipe
from sic_pvt.source_thermodynamics import GraphiteBufferedSiCSource
from sic_pvt.units import celsius_to_kelvin
from sic_pvt.vicinal_geometry import VicinalSurface
from sic_pvt.wafer import GaussianSpot, RadialTemperatureField, SpatialFluxModifier, TerraceField, WaferMesh
from sic_pvt.wafer_model import (
    PolytypeHazardParameters,
    SurfaceChemistryParameters,
    WaferModelConfig,
    evaluate_wafer_recipe,
    wafer_recipe_suite,
)
from sic_pvt.gas_transport import RegimeAwarePressureTransport


def build_model_config(config: dict) -> WaferModelConfig:
    registry = ParameterRegistry.from_yaml(config["parameter_registry"])
    registry.require(
        [
            "geometry.bilayer_height_4H",
            "geometry.nominal_offcut",
            "source_thermodynamics_vallejos_2026.table_temperature",
            "source_thermodynamics_vallejos_2026.table_total_pressure",
            "source_thermodynamics_vallejos_2026.table_mole_fraction_Si_percent",
            "source_thermodynamics_vallejos_2026.table_mole_fraction_SiC2_percent",
            "source_thermodynamics_vallejos_2026.table_mole_fraction_Si2C_percent",
            "source_thermodynamics_vallejos_2026.table_Si_over_C_atomic",
        ],
        allow_placeholders=config.get("allow_placeholders", False),
    )
    surface = VicinalSurface(
        bilayer_height_m=registry.value("geometry.bilayer_height_4H"),
        offcut_rad=registry.value("geometry.nominal_offcut"),
    )
    base_width = float(surface.terrace_width_m(1.0))
    surface_config = config["surface"]
    return WaferModelConfig(
        mesh=WaferMesh.circular(
            diameter_m=float(config["wafer"]["diameter_mm"]) * 1.0e-3,
            n_radial=int(config["wafer"]["n_radial"]),
            n_azimuthal=int(config["wafer"]["n_azimuthal"]),
        ),
        temperature_field=RadialTemperatureField(
            center_temperature_k=celsius_to_kelvin(config["temperature_field"]["center_temperature_C"]),
            edge_delta_k=float(config["temperature_field"]["edge_delta_C"]),
            azimuthal_delta_k=float(config["temperature_field"].get("azimuthal_delta_C", 0.0)),
            azimuthal_phase_rad=_deg_to_rad(config["temperature_field"].get("azimuthal_phase_deg", 0.0)),
            spots=_gaussian_spots(config["temperature_field"].get("spots", []), amplitude_key="delta_C"),
        ),
        flux_modifier=SpatialFluxModifier(
            radial_edge_gain=float(config["flux_modifier"].get("radial_edge_gain", 0.0)),
            azimuthal_gain=float(config["flux_modifier"].get("azimuthal_gain", 0.0)),
            azimuthal_phase_rad=_deg_to_rad(config["flux_modifier"].get("azimuthal_phase_deg", 0.0)),
            spots=_gaussian_spots(config["flux_modifier"].get("spots", []), amplitude_key="gain"),
        ),
        terrace_field=TerraceField(
            base_width_m=base_width,
            center_multiplier=float(config["terrace"]["center_multiplier_BL"]),
            edge_multiplier=float(config["terrace"]["edge_multiplier_BL"]),
            azimuthal_multiplier=float(config["terrace"].get("azimuthal_multiplier_BL", 0.0)),
            azimuthal_phase_rad=_deg_to_rad(config["terrace"].get("azimuthal_phase_deg", 0.0)),
            spots=_gaussian_spots(config["terrace"].get("spots", []), amplitude_key="multiplier_delta_BL"),
        ),
        source=GraphiteBufferedSiCSource.from_registry(registry),
        source_temperature_k=float(config["source_thermodynamics"]["source_temperature_K"]),
        transport=RegimeAwarePressureTransport(float(config["transport"]["diffusive_transition_Torr"])),
        surface_diffusivity_m2_s=float(surface_config["surface_diffusivity_m2_s"]),
        hazard=PolytypeHazardParameters(
            base_rate_m2_s={k: float(v) for k, v in config["nucleation"]["base_rate_m2_s"].items()},
            buildup_exponent=float(config["nucleation"]["buildup_exponent"]),
            temperature_activation_k=float(config["nucleation"].get("temperature_activation_K", 0.0)),
            edge_zone_width_m=float(config["nucleation"].get("edge_zone_width_mm", 0.0)) * 1.0e-3,
            edge_hazard_multiplier=float(config["nucleation"].get("edge_hazard_multiplier", 1.0)),
        ),
        surface_chemistry=_surface_chemistry(config.get("surface_chemistry", {})),
        surface_diffusivity_activation_eV=float(surface_config.get("surface_diffusivity_activation_eV", 0.0)),
        surface_diffusivity_reference_temperature_k=(
            celsius_to_kelvin(surface_config["surface_diffusivity_reference_temperature_C"])
            if "surface_diffusivity_reference_temperature_C" in surface_config
            else None
        ),
    )


def _deg_to_rad(degrees: float) -> float:
    return float(degrees) * 3.141592653589793 / 180.0


def _gaussian_spots(spots: list[dict], *, amplitude_key: str) -> tuple[GaussianSpot, ...]:
    parsed = []
    for spot in spots:
        parsed.append(
            GaussianSpot(
                amplitude=float(spot[amplitude_key]),
                x_center_m=float(spot["x_mm"]) * 1.0e-3,
                y_center_m=float(spot["y_mm"]) * 1.0e-3,
                sigma_m=float(spot["sigma_mm"]) * 1.0e-3,
            )
        )
    return tuple(parsed)


def _surface_chemistry(config: dict) -> SurfaceChemistryParameters:
    ce = config.get("ce_preload", {})
    n2 = config.get("n2", {})
    effect = config.get("effects", {})
    coverage_field = None
    if ce:
        coverage_field = SpatialFluxModifier(
            radial_edge_gain=float(ce.get("radial_edge_gain", 0.0)),
            azimuthal_gain=float(ce.get("azimuthal_gain", 0.0)),
            azimuthal_phase_rad=_deg_to_rad(ce.get("azimuthal_phase_deg", 0.0)),
            spots=_gaussian_spots(ce.get("spots", []), amplitude_key="coverage_gain"),
        )
    return SurfaceChemistryParameters(
        ce_preload_coverage=float(ce.get("coverage", 0.0)),
        ce_coverage_field=coverage_field,
        ce_depletion_tau_min=float(ce.get("depletion_tau_min", 0.0)),
        n2_activity=float(n2.get("activity", 0.0)),
        n2_start_min=float(n2.get("start_min", 0.0)),
        surface_flux_gain_per_ce=float(effect.get("surface_flux_gain_per_ce", 0.0)),
        step_capture_gain_per_ce=float(effect.get("step_capture_gain_per_ce", 0.0)),
        ce_barrier_shift_eV={k: float(v) for k, v in effect.get("ce_barrier_shift_eV", {}).items()},
        n2_barrier_shift_eV={k: float(v) for k, v in effect.get("n2_barrier_shift_eV", {}).items()},
        ce_n_barrier_shift_eV={k: float(v) for k, v in effect.get("ce_n_barrier_shift_eV", {}).items()},
        ce_n_macrostep_hazard_gain=float(effect.get("ce_n_macrostep_hazard_gain", 0.0)),
    )


def load_config(path: Path) -> dict:
    with path.open("r", encoding="utf-8") as handle:
        config = yaml.safe_load(handle)
    if "extends" not in config:
        return config
    parent = load_config(path.parent / config["extends"])
    return _deep_merge(parent, {k: v for k, v in config.items() if k != "extends"})


def _deep_merge(parent: dict, child: dict) -> dict:
    merged = dict(parent)
    for key, value in child.items():
        if isinstance(value, dict) and isinstance(merged.get(key), dict):
            merged[key] = _deep_merge(merged[key], value)
        else:
            merged[key] = value
    return merged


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
