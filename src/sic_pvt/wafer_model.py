"""Reduced 165-mm wafer-scale BCF/nucleation model."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from .bcf import perfect_sink_center_buildup
from .gas_transport import RegimeAwarePressureTransport, carbon_limited_sic_flux, elemental_fluxes
from .recipe import Recipe, exponential_recipe, linear_drop_recipe, log_linear_drop_recipe
from .source_thermodynamics import GraphiteBufferedSiCSource
from .wafer import RadialTemperatureField, SpatialFluxModifier, TerraceField, WaferMesh
from .surface_kinetics import SurfaceKineticsParameters, transport_limited_supersaturation
from .sigma_hazard import attach_sigma_results, integrate_sigma_hazard


@dataclass(frozen=True)
class PolytypeHazardParameters:
    base_rate_m2_s: dict[str, float]
    buildup_exponent: float = 2.0
    temperature_activation_k: float = 0.0
    edge_zone_width_m: float = 0.0
    edge_hazard_multiplier: float = 1.0


@dataclass(frozen=True)
class SurfaceChemistryParameters:
    """Phenomenological CeO2/N2 surface modifiers for reduced wafer screens.

    Coverage/activity values are dimensionless sensitivity variables, not
    measured surface concentrations. Positive barrier shifts raise the
    corresponding 2D nucleation barrier and lower its rate.
    """

    ce_preload_coverage: float = 0.0
    ce_coverage_field: SpatialFluxModifier | None = None
    ce_depletion_tau_min: float = 0.0
    n2_activity: float = 0.0
    n2_start_min: float = 0.0
    surface_flux_gain_per_ce: float = 0.0
    step_capture_gain_per_ce: float = 0.0
    ce_barrier_shift_eV: dict[str, float] | None = None
    n2_barrier_shift_eV: dict[str, float] | None = None
    ce_n_barrier_shift_eV: dict[str, float] | None = None
    ce_n_macrostep_hazard_gain: float = 0.0


@dataclass(frozen=True)
class WaferModelConfig:
    mesh: WaferMesh
    temperature_field: RadialTemperatureField
    flux_modifier: SpatialFluxModifier
    terrace_field: TerraceField
    source: GraphiteBufferedSiCSource
    source_temperature_k: float
    transport: RegimeAwarePressureTransport
    surface_diffusivity_m2_s: float
    hazard: PolytypeHazardParameters
    surface_chemistry: SurfaceChemistryParameters = SurfaceChemistryParameters()
    reference_pressure_torr: float = 2.0
    surface_diffusivity_activation_eV: float = 0.0
    surface_diffusivity_reference_temperature_k: float | None = None
    # supersaturation-driven hazard (preferred); None keeps the legacy flux-power-law hazard only
    kinetics: SurfaceKineticsParameters | None = None
    # reactor geometry used by the reduced transport closure (no CFD): source-surface-to-seed distance
    gap_length_m: float = 0.10
    # how radial CFD/temperature profiles map onto this seed: "absolute" (same mm) or "normalized" (r/R)
    profile_radius_mapping: str = "absolute"
    profile_reference_radius_m: float | None = None


def append_hold(recipe: Recipe, hold_min: float, name: str) -> Recipe:
    if hold_min <= 0:
        return recipe
    dt = recipe.t_min[1] - recipe.t_min[0] if len(recipe.t_min) > 1 else 1.0
    n_hold = max(2, int(round(hold_min / dt)) + 1)
    hold_t = np.linspace(recipe.t_min[-1] + dt, recipe.t_min[-1] + hold_min, n_hold)
    t = np.concatenate([recipe.t_min, hold_t])
    p = np.concatenate([recipe.pressure_torr, np.full_like(hold_t, recipe.pressure_torr[-1])])
    temp = None
    if recipe.temperature_c is not None:
        temp = np.concatenate([recipe.temperature_c, np.full_like(hold_t, recipe.temperature_c[-1])])
    return Recipe(name, t, p, temp, recipe.warnings)


def wafer_recipe_suite(current: Recipe, *, hold_min: float = 150.0) -> dict[str, Recipe]:
    start = float(current.pressure_torr[0])
    end = float(current.pressure_torr[-1])
    duration = float(current.t_min[-1])
    temp = float(current.temperature_c[0]) if current.temperature_c is not None else 2046.0
    return {
        "instant_drop": linear_drop_recipe("instant_drop", start, end, 3.0, duration, temperature_c=temp),
        "linear_pressure_delayed": linear_drop_recipe(
            "linear_pressure_delayed", start, end, duration, duration, temperature_c=temp
        ),
        "log_linear_pressure": log_linear_drop_recipe("log_linear_pressure", start, end, duration, temperature_c=temp),
        "fast_exponential_tau5": exponential_recipe("fast_exponential_tau5", start, end, duration, 5.0, temperature_c=temp),
        "current": current,
        "slow_exponential_tau60": exponential_recipe("slow_exponential_tau60", start, end, duration, 60.0, temperature_c=temp),
        "no_2torr_hold": Recipe(
            "no_2torr_hold",
            current.t_min.copy(),
            current.pressure_torr.copy(),
            None if current.temperature_c is None else current.temperature_c.copy(),
            current.warnings,
        ),
        "current_with_2torr_hold": append_hold(current, hold_min, "current_with_2torr_hold"),
    }


def evaluate_wafer_recipe(config: WaferModelConfig, recipe: Recipe, *, n_time: int = 721) -> tuple[pd.DataFrame, dict]:
    mesh = config.mesh
    t_min = np.linspace(float(recipe.t_min[0]), float(recipe.t_min[-1]), n_time)
    pressure_torr = recipe.pressure_at(t_min)
    pressure_factor = config.transport.pressure_factor(pressure_torr)
    resolved = np.isfinite(pressure_factor)

    source_partial = config.source.partial_pressure_pa(config.source_temperature_k)
    source_flux = config.transport.species_fluxes(pressure_torr, source_partial)
    source_elem = elemental_fluxes(source_flux)
    source_sic_flux = carbon_limited_sic_flux(source_elem)
    resolved_sic_flux_time = np.nan_to_num(source_sic_flux, nan=0.0)

    reference_factor = config.transport.pressure_factor([config.reference_pressure_torr])[0]
    reference_flux = source_partial["SiC2"] * reference_factor
    reference_buildup = perfect_sink_center_buildup(
        config.terrace_field.base_width_m,
        reference_flux,
        config.surface_diffusivity_m2_s,
    )

    temperature_k = config.temperature_field.evaluate(mesh)
    flux_modifier = config.flux_modifier.evaluate(mesh)
    terrace_width_m = config.terrace_field.width_m(mesh)
    terrace_multiplier_bl = terrace_width_m / config.terrace_field.base_width_m
    step_density_m_inv = 1.0 / terrace_width_m
    surface_diffusivity = surface_diffusivity_for_temperature(
        config.surface_diffusivity_m2_s,
        temperature_k,
        reference_temperature_k=config.surface_diffusivity_reference_temperature_k,
        activation_eV=config.surface_diffusivity_activation_eV,
    )
    area_m2 = mesh.area_m2
    edge_zone = np.zeros_like(area_m2, dtype=bool)
    if config.hazard.edge_zone_width_m > 0.0:
        edge_zone = mesh.r_outer_m >= mesh.radius_m - config.hazard.edge_zone_width_m
    edge_multiplier = np.where(edge_zone, config.hazard.edge_hazard_multiplier, 1.0)
    ce_initial = _ce_initial_coverage(config.surface_chemistry, mesh)
    ce_time = _ce_time_factor(config.surface_chemistry, t_min)
    n2_time = _n2_time_factor(config.surface_chemistry, t_min)
    ce_final = ce_initial * ce_time[-1]
    n2_final = np.full_like(area_m2, n2_time[-1])
    surface_flux_multiplier_final = 1.0 + config.surface_chemistry.surface_flux_gain_per_ce * ce_final
    step_capture_multiplier_final = 1.0 + config.surface_chemistry.step_capture_gain_per_ce * ce_final

    last_sic_flux = np.nan_to_num(source_sic_flux[-1], nan=0.0) * flux_modifier * surface_flux_multiplier_final
    last_buildup = perfect_sink_center_buildup(terrace_width_m, last_sic_flux, surface_diffusivity)
    last_buildup = np.divide(
        last_buildup,
        step_capture_multiplier_final,
        out=np.zeros_like(last_buildup),
        where=step_capture_multiplier_final > 0.0,
    )
    last_species = {
        species: np.nan_to_num(values[-1], nan=0.0) * flux_modifier * surface_flux_multiplier_final
        for species, values in source_flux.items()
    }
    last_elem = elemental_fluxes(last_species)

    h_by_polytype = {}
    bcf_integrand_by_time = []
    temp_factor = {
        alpha: _temperature_factor(temperature_k, float(np.nanmean(temperature_k)), config.hazard.temperature_activation_k)
        for alpha in config.hazard.base_rate_m2_s
    }

    for alpha, base_rate in config.hazard.base_rate_m2_s.items():
        rate_time_area = []
        for idx, sic_flux_t in enumerate(source_sic_flux):
            ce = ce_initial * ce_time[idx]
            n2 = n2_time[idx]
            surface_flux_multiplier = 1.0 + config.surface_chemistry.surface_flux_gain_per_ce * ce
            step_capture_multiplier = 1.0 + config.surface_chemistry.step_capture_gain_per_ce * ce
            local_flux = np.nan_to_num(sic_flux_t, nan=0.0) * flux_modifier * surface_flux_multiplier
            buildup = perfect_sink_center_buildup(terrace_width_m, local_flux, surface_diffusivity)
            buildup = np.divide(buildup, step_capture_multiplier, out=np.zeros_like(buildup), where=step_capture_multiplier > 0.0)
            normalized = np.divide(buildup, reference_buildup, out=np.zeros_like(buildup), where=reference_buildup > 0.0)
            chemistry_factor = _chemistry_rate_factor(
                alpha,
                temperature_k,
                ce,
                n2,
                terrace_multiplier_bl,
                config.surface_chemistry,
            )
            rate = (
                float(base_rate)
                * normalized**config.hazard.buildup_exponent
                * temp_factor[alpha]
                * edge_multiplier
                * chemistry_factor
            )
            rate_time_area.append(rate)
            if alpha == "4H":
                bcf_integrand_by_time.append(buildup)
        h_by_polytype[alpha] = np.trapezoid(np.array(rate_time_area), t_min * 60.0, axis=0)

    h_total = np.sum(np.array(list(h_by_polytype.values())), axis=0)
    expected_nuclei = h_total * area_m2
    p_2d = 1.0 - np.exp(-expected_nuclei)
    p_step = np.exp(-expected_nuclei)
    foreign_hazard_cell = (h_by_polytype.get("3C", 0.0) + h_by_polytype.get("6H", 0.0)) * area_m2

    polytypes = list(config.hazard.base_rate_m2_s)
    h_stack = np.vstack([h_by_polytype[a] for a in polytypes])
    dominant_polytype = np.array(polytypes, dtype=object)[np.argmax(h_stack, axis=0)]

    df = pd.DataFrame(
        {
            "x_mm": mesh.x_m * 1.0e3,
            "y_mm": mesh.y_m * 1.0e3,
            "r_mm": mesh.r_center_m * 1.0e3,
            "phi_rad": mesh.phi_center_rad,
            "area_m2": area_m2,
            "T_seed_K": temperature_k,
            "J_Si_final_proxy": last_species["Si"],
            "J_SiC2_final_proxy": last_species["SiC2"],
            "J_Si2C_final_proxy": last_species["Si2C"],
            "J_C_atom_final_proxy": last_elem["J_C_elem"],
            "SiC_arriving_final": last_elem["SiC_ratio_gas"],
            "flux_modifier": flux_modifier,
            "terrace_width_nm": terrace_width_m * 1.0e9,
            "terrace_multiplier_BL": terrace_multiplier_bl,
            "step_height_BL": terrace_multiplier_bl,
            "step_density_m_inv": step_density_m_inv,
            "edge_zone": edge_zone,
            "edge_hazard_multiplier": edge_multiplier,
            "Ce_preload_coverage_initial": ce_initial,
            "Ce_preload_coverage_final_proxy": ce_final,
            "N2_activity_final_proxy": n2_final,
            "surface_flux_multiplier_final_proxy": surface_flux_multiplier_final,
            "step_capture_multiplier_final_proxy": step_capture_multiplier_final,
            "BCF_n_center_final_proxy": last_buildup,
            "H_total_m2": h_total,
            "P_step_flow": p_step,
            "P_2D_nuc": p_2d,
            "N_islands_expected": expected_nuclei,
            "dominant_polytype": dominant_polytype,
        }
    )
    for alpha, hazard in h_by_polytype.items():
        df[f"H_{alpha}_m2"] = hazard
        df[f"N_{alpha}_expected"] = hazard * area_m2
        df[f"chemistry_rate_multiplier_{alpha}_final_proxy"] = _chemistry_rate_factor(
            alpha,
            temperature_k,
            ce_final,
            n2_time[-1],
            terrace_multiplier_bl,
            config.surface_chemistry,
        )

    summary = {
        "recipe": recipe.name,
        "wafer_area_cm2": mesh.total_area_m2 * 1.0e4,
        "resolved_diffusive_window_min": float(np.trapezoid(resolved.astype(float), t_min)),
        "time_to_20_torr_min": _time_to_pressure(t_min, pressure_torr, config.transport.diffusive_transition_torr),
        "resolved_growth_exposure_proxy": float(np.trapezoid(resolved_sic_flux_time, t_min * 60.0)),
        "area_weighted_step_flow_probability": float(np.sum(area_m2 * p_step) / mesh.total_area_m2),
        "area_weighted_2D_probability": float(np.sum(area_m2 * p_2d) / mesh.total_area_m2),
        "expected_total_nuclei": float(np.sum(expected_nuclei)),
        "expected_foreign_nuclei": float(np.sum(foreign_hazard_cell)),
        "probability_any_foreign_nucleus": float(1.0 - np.exp(-np.sum(foreign_hazard_cell))),
        "total_step_length_km": mesh.total_step_length_m(terrace_width_m) / 1000.0,
        "mean_terrace_width_nm": float(np.average(terrace_width_m * 1.0e9, weights=area_m2)),
        "p95_terrace_width_nm": float(np.quantile(terrace_width_m * 1.0e9, 0.95)),
        "max_terrace_width_nm": float(np.max(terrace_width_m * 1.0e9)),
        "edge_zone_area_fraction": float(np.sum(area_m2[edge_zone]) / mesh.total_area_m2),
        "max_to_mean_hazard_ratio": float(np.max(h_total) / np.average(h_total, weights=area_m2)) if np.any(h_total) else 0.0,
        "mean_Ce_preload_coverage_initial": float(np.average(ce_initial, weights=area_m2)),
        "mean_Ce_preload_coverage_final_proxy": float(np.average(ce_final, weights=area_m2)),
        "N2_activity_final_proxy": float(n2_time[-1]),
        "mean_surface_flux_multiplier_final_proxy": float(np.average(surface_flux_multiplier_final, weights=area_m2)),
        "mean_step_capture_multiplier_final_proxy": float(np.average(step_capture_multiplier_final, weights=area_m2)),
    }
    for alpha in polytypes:
        summary[f"expected_{alpha}_nuclei"] = float(np.sum(df[f"N_{alpha}_expected"]))

    if config.kinetics is not None:
        pressure_pa = np.asarray(pressure_torr, dtype=float) * 133.322368
        sigma_t = np.empty((len(t_min), len(area_m2)))
        for k in range(len(t_min)):
            s_k = transport_limited_supersaturation(
                config.source, config.source_temperature_k, temperature_k, pressure_pa[k], config.gap_length_m,
                condensation_coefficient=config.kinetics.condensation_coefficient,
            )
            ce = ce_initial * ce_time[k]
            s_k = s_k * flux_modifier * (1.0 + config.surface_chemistry.surface_flux_gain_per_ce * ce)
            sigma_t[k] = np.where(resolved[k], s_k, 0.0)   # unresolved (convective) window contributes nothing

        def _mult(alpha, k):
            return edge_multiplier * _chemistry_rate_factor(alpha, temperature_k, ce_initial * ce_time[k], n2_time[k],
                                                            terrace_multiplier_bl, config.surface_chemistry)

        hazards, last, smax_peak = integrate_sigma_hazard(
            sigma_t, t_min * 60.0, temperature_k, terrace_width_m, config.kinetics,
            polytypes=tuple(polytypes), rate_multiplier=_mult,
        )
        attach_sigma_results(df, summary, hazards=hazards, last=last, smax_peak=smax_peak, sigma_v_final=sigma_t[-1],
                             area_m2=area_m2, params=config.kinetics, sigma_source="transport_limited_closure")
        summary["gap_length_mm"] = config.gap_length_m * 1e3
    else:
        summary["hazard_model"] = "legacy_flux_power_law"
    summary["seed_diameter_mm"] = mesh.diameter_m * 1e3
    return df, summary


def _temperature_factor(temperature_k: np.ndarray, reference_temperature_k: float, activation_k: float) -> np.ndarray:
    if activation_k == 0.0:
        return np.ones_like(temperature_k)
    return np.exp(-activation_k * (1.0 / temperature_k - 1.0 / reference_temperature_k))


def surface_diffusivity_for_temperature(
    reference_diffusivity_m2_s: float,
    temperature_k: np.ndarray,
    *,
    reference_temperature_k: float | None = None,
    activation_eV: float = 0.0,
) -> np.ndarray:
    """Arrhenius-scaled surface diffusivity field.

    The reference diffusivity remains the calibrated/sensitivity value at
    `reference_temperature_k`. A zero activation energy preserves the previous
    reduced-model behavior exactly.
    """

    temperature = np.asarray(temperature_k, dtype=float)
    if activation_eV == 0.0:
        return np.full_like(temperature, float(reference_diffusivity_m2_s), dtype=float)
    if np.any(temperature <= 0.0):
        raise ValueError("surface temperature must be positive in kelvin")
    reference_temperature = float(reference_temperature_k) if reference_temperature_k is not None else float(np.nanmean(temperature))
    k_b_eV = 8.617333262145e-5
    return float(reference_diffusivity_m2_s) * np.exp(
        -float(activation_eV) / k_b_eV * (1.0 / temperature - 1.0 / reference_temperature)
    )


def _ce_initial_coverage(surface_chemistry: SurfaceChemistryParameters, mesh: WaferMesh) -> np.ndarray:
    if surface_chemistry.ce_preload_coverage <= 0.0:
        return np.zeros_like(mesh.area_m2)
    if surface_chemistry.ce_coverage_field is None:
        field = np.ones_like(mesh.area_m2)
    else:
        field = surface_chemistry.ce_coverage_field.evaluate(mesh)
    return np.clip(float(surface_chemistry.ce_preload_coverage) * field, 0.0, 1.0)


def _ce_time_factor(surface_chemistry: SurfaceChemistryParameters, t_min: np.ndarray) -> np.ndarray:
    if surface_chemistry.ce_preload_coverage <= 0.0:
        return np.zeros_like(t_min, dtype=float)
    if surface_chemistry.ce_depletion_tau_min <= 0.0:
        return np.ones_like(t_min, dtype=float)
    return np.exp(-(t_min - float(t_min[0])) / float(surface_chemistry.ce_depletion_tau_min))


def _n2_time_factor(surface_chemistry: SurfaceChemistryParameters, t_min: np.ndarray) -> np.ndarray:
    activity = float(surface_chemistry.n2_activity)
    if activity <= 0.0:
        return np.zeros_like(t_min, dtype=float)
    return np.where(t_min >= float(surface_chemistry.n2_start_min), activity, 0.0)


def _polytype_shift(polytype: str, shifts: dict[str, float] | None) -> float:
    if shifts is None:
        return 0.0
    return float(shifts.get(polytype, shifts.get("default", 0.0)))


def _chemistry_rate_factor(
    polytype: str,
    temperature_k: np.ndarray,
    ce_coverage: np.ndarray,
    n2_activity: float,
    terrace_multiplier_bl: np.ndarray,
    surface_chemistry: SurfaceChemistryParameters,
) -> np.ndarray:
    kbt_eV = 8.617333262145e-5 * temperature_k
    barrier_shift = (
        _polytype_shift(polytype, surface_chemistry.ce_barrier_shift_eV) * ce_coverage
        + _polytype_shift(polytype, surface_chemistry.n2_barrier_shift_eV) * float(n2_activity)
        + _polytype_shift(polytype, surface_chemistry.ce_n_barrier_shift_eV) * ce_coverage * float(n2_activity)
    )
    factor = np.exp(-barrier_shift / kbt_eV)
    if surface_chemistry.ce_n_macrostep_hazard_gain > 0.0:
        macrostep_driver = np.clip(terrace_multiplier_bl - 1.0, 0.0, None)
        factor = factor * (1.0 + surface_chemistry.ce_n_macrostep_hazard_gain * ce_coverage * float(n2_activity) * macrostep_driver)
    return factor


def _time_to_pressure(t_min: np.ndarray, pressure_torr: np.ndarray, threshold_torr: float) -> float:
    below = np.where(pressure_torr <= threshold_torr)[0]
    if len(below) == 0:
        return float("nan")
    idx = int(below[0])
    if idx == 0:
        return float(t_min[0])
    t0, t1 = t_min[idx - 1], t_min[idx]
    p0, p1 = pressure_torr[idx - 1], pressure_torr[idx]
    return float(t0 + (threshold_torr - p0) * (t1 - t0) / (p1 - p0))
