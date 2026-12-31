"""Build model configurations from YAML dictionaries.

Moved from ``scripts/run_wafer_maps.py`` so that tests, scripts and the reactor
coupling share one loader. New optional sections:

``geometry`` (all optional; any seed size and reactor geometry)::

    geometry:
      seed_diameter_mm: 150.0          # overrides wafer.diameter_mm
      offcut_deg: 4.0                  # overrides the registry nominal off-cut
      gap_length_mm: 67.0              # source surface → seed, used by the no-CFD transport closure
      profile_radius_mapping: absolute # or "normalized" to transfer a CFD radial shape to another seed size
      profile_reference_radius_mm: 82.5

``kinetics`` enables the supersaturation (BCF + 2D nucleation) hazard; see
:func:`sic_pvt.surface_kinetics.surface_kinetics_from_config` for keys.
"""

from __future__ import annotations

import math
from pathlib import Path

import yaml

from .gas_transport import RegimeAwarePressureTransport
from .provenance import ParameterRegistry
from .source_thermodynamics import GraphiteBufferedSiCSource
from .surface_kinetics import surface_kinetics_from_config
from .units import celsius_to_kelvin
from .vicinal_geometry import VicinalSurface
from .wafer import GaussianSpot, RadialTemperatureField, SpatialFluxModifier, TerraceField, WaferMesh
from .wafer_model import PolytypeHazardParameters, SurfaceChemistryParameters, WaferModelConfig


def _resolve(path_like, base: Path | None):
    p = Path(path_like)
    if p.is_absolute() or base is None or p.exists():
        return p
    for cand in (base / p, base.parent / p):
        if cand.exists():
            return cand
    return p


def build_model_config(config: dict, base_dir: Path | None = None) -> WaferModelConfig:
    registry = ParameterRegistry.from_yaml(_resolve(config["parameter_registry"], base_dir))
    geometry = config.get("geometry", {}) or {}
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
    offcut_rad = (math.radians(float(geometry["offcut_deg"])) if "offcut_deg" in geometry
                  else registry.value("geometry.nominal_offcut"))
    surface = VicinalSurface(
        bilayer_height_m=registry.value("geometry.bilayer_height_4H"),
        offcut_rad=offcut_rad,
    )
    diameter_mm = float(geometry.get("seed_diameter_mm", config["wafer"]["diameter_mm"]))
    base_width = float(surface.terrace_width_m(1.0))
    surface_config = config["surface"]
    return WaferModelConfig(
        mesh=WaferMesh.circular(
            diameter_m=diameter_mm * 1.0e-3,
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
        kinetics=surface_kinetics_from_config(config.get("kinetics")),
        gap_length_m=float(geometry.get("gap_length_mm", 100.0)) * 1.0e-3,
        profile_radius_mapping=str(geometry.get("profile_radius_mapping", "absolute")),
        profile_reference_radius_m=(float(geometry["profile_reference_radius_mm"]) * 1.0e-3
                                    if "profile_reference_radius_mm" in geometry else None),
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


def load_config(path) -> dict:
    """Load a YAML config, resolving ``extends:`` chains (child keys override parent keys, deep-merged)."""
    path = Path(path)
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
