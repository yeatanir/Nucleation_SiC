#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from sic_pvt.bcf import perfect_sink_center_buildup
from sic_pvt.composition_relaxation import CompositionRelaxationParameters
from sic_pvt.gas_transport import InversePressureTransport, RegimeAwarePressureTransport, elemental_fluxes
from sic_pvt.provenance import ParameterRegistry
from sic_pvt.recipe import Recipe, recipe_alternatives
from sic_pvt.source_thermodynamics import GraphiteBufferedSiCSource
from sic_pvt.units import to_si
from sic_pvt.vicinal_geometry import VicinalSurface


def load_config(path: Path) -> dict:
    with path.open("r", encoding="utf-8") as handle:
        config = yaml.safe_load(handle)
    if "extends" in config:
        parent = load_config(path.parent / config["extends"])
        parent.update({k: v for k, v in config.items() if k != "extends"})
        return parent
    return config


def run(config_path: Path, output_csv: Path) -> pd.DataFrame:
    config = load_config(config_path)
    registry = ParameterRegistry.from_yaml(config["parameter_registry"])
    recipe = Recipe.from_current_yaml(config["recipe"])
    variant = config.get("recipe_variant", "current")
    recipe = recipe_alternatives(recipe)[variant]

    registry.require(
        [
            "composition_relaxation_tairov.D_C",
            "composition_relaxation_tairov.D_Si",
            "composition_relaxation_tairov.delta",
            "geometry.bilayer_height_4H",
            "geometry.nominal_offcut",
        ],
        allow_placeholders=config.get("allow_placeholders", False),
    )

    comp = CompositionRelaxationParameters(
        D_comp_C_m2_s=registry.value("composition_relaxation_tairov.D_C"),
        D_comp_Si_m2_s=registry.value("composition_relaxation_tairov.D_Si"),
        delta_comp_m=registry.value("composition_relaxation_tairov.delta"),
    )
    surface = VicinalSurface(
        bilayer_height_m=registry.value("geometry.bilayer_height_4H"),
        offcut_rad=registry.value("geometry.nominal_offcut"),
        offcut_azimuth=registry.value("geometry.offcut_azimuth", allow_placeholder=True, si=False),
    )
    terrace_m = float(surface.terrace_width_m(1))
    if config["transport"].get("pressure_model") == "graphite_buffered_two_regime":
        thermo = GraphiteBufferedSiCSource.from_registry(registry)
        source_temperature_k = float(config["source_thermodynamics"]["source_temperature_K"])
        source_partial = thermo.partial_pressure_pa(source_temperature_k)
        transport = RegimeAwarePressureTransport(
            diffusive_transition_torr=float(config["transport"]["diffusive_transition_Torr"])
        )
        species_flux = transport.species_fluxes(recipe.pressure_torr, source_partial)
        multiplier = transport.pressure_factor(recipe.pressure_torr)
        gas_si_c_source = thermo.si_c_ratio(source_temperature_k)
    else:
        transport = InversePressureTransport(
            reference_pressure_torr=config["transport"]["reference_pressure_Torr"],
            reference_flux=config["transport"]["reference_flux_m2_s"],
        )
        species_flux = transport.species_fluxes(recipe.pressure_torr)
        multiplier = config["transport"]["reference_pressure_Torr"] / recipe.pressure_torr
        gas_si_c_source = np.nan
    elem = elemental_fluxes(species_flux)
    growth_velocity_mps = 1.0e-6 / 3600.0 * multiplier
    bcf_buildup = perfect_sink_center_buildup(
        terrace_m,
        elem["J_Si_elem"],
        config["surface"]["surface_diffusivity_m2_s"],
    )

    df = pd.DataFrame(
        {
            "t_min": recipe.t_min,
            "pressure_Torr": recipe.pressure_torr,
            "transport_multiplier": multiplier,
            "J_Si_elem": elem["J_Si_elem"],
            "J_C_elem": elem["J_C_elem"],
            "SiC_ratio_gas": elem["SiC_ratio_gas"],
            "SiC_ratio_source_eq": gas_si_c_source,
            "terrace_1BL_m": terrace_m,
            "bcf_center_buildup_relative": bcf_buildup,
            "chi_C": comp.chi("C", growth_velocity_mps),
            "chi_Si": comp.chi("Si", growth_velocity_mps),
        }
    )
    output_csv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output_csv, index=False)
    return df


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--config", default="configs/reduced_current_recipe.yaml")
    parser.add_argument("--output", default="outputs/reduced_current.csv")
    args = parser.parse_args()
    df = run(Path(args.config), Path(args.output))
    print(f"Wrote {args.output} ({len(df)} rows)")


if __name__ == "__main__":
    main()
