#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
import sys

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from sic_pvt.cfd_coupling import RadialFluxProfile, RadialTemperatureProfiles, evaluate_steady_cfd_wafer
from sic_pvt.recipe import Recipe

from run_wafer_maps import build_model_config, load_config


def save_cfd_maps(df: pd.DataFrame, output_dir: Path) -> None:
    from sic_pvt.plotting import save_polytype_map, save_wafer_scatter_map

    output_dir.mkdir(parents=True, exist_ok=True)
    save_wafer_scatter_map(df, "T_seed_K", output_dir / "temperature_map.png", title="CFD-Coupled Seed Temperature (K)")
    save_wafer_scatter_map(
        df,
        "delta_T_from_center_K",
        output_dir / "delta_T_from_center_map.png",
        title="Digitized Delta T from Seed Center (K)",
        cmap="coolwarm",
    )
    save_wafer_scatter_map(
        df,
        "J_C_atom_CFD",
        output_dir / "carbon_flux_map.png",
        title="CFD Carbon Atom Flux (mol/m2/s)",
    )
    save_wafer_scatter_map(
        df,
        "SiC_arriving_CFD",
        output_dir / "arrival_Si_C_ratio_map.png",
        title="CFD Arriving Si/C Atom Ratio",
        cmap="magma",
    )
    save_wafer_scatter_map(
        df,
        "growth_rate_um_h_proxy",
        output_dir / "growth_rate_um_h_proxy_map.png",
        title="Carbon-Limited Growth Rate Proxy (um/h)",
    )
    save_wafer_scatter_map(
        df,
        "surface_diffusivity_m2_s",
        output_dir / "surface_diffusivity_map.png",
        title="Arrhenius Surface Diffusivity Field (m2/s)",
        log_scale=True,
    )
    save_wafer_scatter_map(df, "terrace_width_nm", output_dir / "terrace_width_map.png", title="Terrace Width (nm)")
    save_wafer_scatter_map(
        df,
        "BCF_n_center_final_proxy",
        output_dir / "bcf_buildup_map.png",
        title="CFD-Coupled BCF Center Buildup Proxy",
        log_scale=True,
    )
    save_wafer_scatter_map(
        df,
        "H_total_m2",
        output_dir / "nucleation_hazard_total.png",
        title="CFD-Coupled Integrated 2D Hazard per m2",
        log_scale=True,
    )
    save_wafer_scatter_map(df, "P_step_flow", output_dir / "step_flow_probability.png", title="Probability of No 2D Nucleus")
    save_polytype_map(df, output_dir / "predicted_polytype_map.png")


def write_report(summary: pd.DataFrame, output_dir: Path, config_path: Path, exposure_min: float) -> None:
    lines = [
        "# CFD-Coupled Steady Radial Wafer Run",
        "",
        f"Config: `{config_path}`",
        f"Exposure: `{exposure_min:.3f} min`",
        "",
        "Inputs:",
        "",
        "- radial species flux: `data/cfd_flux_radial_steady_from_excel.csv`",
        "- digitized temperature profiles: `data/seed_temperature_profiles_digitized.csv`",
        "",
        "Important caveats:",
        "",
        "- The CFD flux is treated as steady in time.",
        "- The temperature curves are digitized from a low-resolution embedded raster plot.",
        "- Absolute nucleation counts are reduced-model sensitivity outputs until the 2D nucleation prefactors and C-face kinetics are calibrated.",
        "- The flux table includes minor clusters (`Si2C2`, `Si3C2`, `Si2C3`) in elemental Si/C and carbon-limited growth calculations.",
        "- Surface diffusivity uses the config activation energy if provided; the coupled config uses a 0.96 eV C-face Si-adatom prior.",
        "",
        "```text",
        summary.to_string(index=False),
        "```",
    ]
    (output_dir / "README.md").write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="configs/wafer_165mm_cfd_coupled.yaml")
    parser.add_argument("--flux-csv", default="data/cfd_flux_radial_steady_from_excel.csv")
    parser.add_argument("--temperature-csv", default="data/seed_temperature_profiles_digitized.csv")
    parser.add_argument("--profile", action="append", help="Temperature profile to run; repeat for multiple profiles.")
    parser.add_argument("--output", default="outputs/cfd_coupled_steady_flux")
    parser.add_argument("--exposure-min", type=float, default=None)
    parser.add_argument("--n-time", type=int, default=241)
    parser.add_argument("--exclude-clusters", action="store_true")
    parser.add_argument("--skip-maps", action="store_true")
    args = parser.parse_args()

    config_path = Path(args.config)
    config = load_config(config_path)
    model = build_model_config(config)
    current = Recipe.from_current_yaml(config["recipe"])
    exposure_min = (
        float(args.exposure_min)
        if args.exposure_min is not None
        else float(current.t_min[-1] + config.get("comparison", {}).get("hold_min", 0.0))
    )

    flux_profile = RadialFluxProfile.from_csv(args.flux_csv)
    temperature_profiles = RadialTemperatureProfiles.from_csv(args.temperature_csv)
    profile_names = args.profile if args.profile else list(temperature_profiles.names)

    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    rows = []
    for profile_name in profile_names:
        profile_dir = output / profile_name.replace("+", "plus")
        profile_dir.mkdir(parents=True, exist_ok=True)
        df, summary = evaluate_steady_cfd_wafer(
            model,
            flux_profile,
            temperature_profiles,
            profile_name=profile_name,
            exposure_min=exposure_min,
            include_clusters=not args.exclude_clusters,
            n_time=args.n_time,
        )
        df.to_csv(profile_dir / "wafer_cells.csv", index=False)
        if not args.skip_maps:
            save_cfd_maps(df, profile_dir)
        rows.append(summary)

    summary_df = pd.DataFrame(rows)
    summary_df.to_csv(output / "cfd_coupled_summary.csv", index=False)
    write_report(summary_df, output, config_path, exposure_min)
    print(f"Wrote CFD-coupled wafer run to {output}")


if __name__ == "__main__":
    main()
