"""Coupling helpers for seed-surface CFD fields."""

from __future__ import annotations

from dataclasses import dataclass
import csv
from pathlib import Path

import numpy as np
import pandas as pd

from .bcf import perfect_sink_center_buildup
from .wafer import WaferMesh
from .sigma_hazard import attach_sigma_results, integrate_sigma_hazard
from .surface_kinetics import supersaturation_from_net_carbon_flux
from .wafer_model import (
    WaferModelConfig,
    _ce_initial_coverage,
    _ce_time_factor,
    _chemistry_rate_factor,
    _n2_time_factor,
    _temperature_factor,
    surface_diffusivity_for_temperature,
)


SPECIES_STOICHIOMETRY = {
    "Si": {"Si": 1, "C": 0},
    "Si2C": {"Si": 2, "C": 1},
    "SiC2": {"Si": 1, "C": 2},
    "Si2C2": {"Si": 2, "C": 2},
    "Si3C2": {"Si": 3, "C": 2},
    "Si2C3": {"Si": 2, "C": 3},
}

MOLECULAR_FLUX_COLUMNS = {
    "Si": "J_Si_mol_m2_s",
    "Si2C": "J_Si2C_mol_m2_s",
    "SiC2": "J_SiC2_mol_m2_s",
    "Si2C2": "J_Si2C2_mol_m2_s",
    "Si3C2": "J_Si3C2_mol_m2_s",
    "Si2C3": "J_Si2C3_mol_m2_s",
}

# 4H/6H-SiC density is close to 3.21 g/cm3; this is a growth-rate proxy,
# not a calibrated density model.
SIC_MOLAR_VOLUME_M3_MOL = 40.096e-3 / 3210.0


@dataclass(frozen=True)
class RadialFluxProfile:
    r_mm: np.ndarray
    species_flux_mol_m2_s: dict[str, np.ndarray]

    @classmethod
    def from_csv(cls, path: str | Path) -> "RadialFluxProfile":
        rows: list[dict[str, str]] = []
        with Path(path).open("r", encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle):
                rows.append(row)
        if not rows:
            raise ValueError(f"no rows in radial flux file: {path}")
        r_mm = np.array([float(row["r_mm"]) for row in rows], dtype=float)
        order = np.argsort(r_mm)
        r_mm = r_mm[order]
        species_flux = {}
        for species, column in MOLECULAR_FLUX_COLUMNS.items():
            if column in rows[0]:
                values = np.array([float(row[column]) for row in rows], dtype=float)[order]
                species_flux[species] = values
        if not species_flux:
            raise ValueError(f"no molecular flux columns found in {path}")
        return cls(r_mm=r_mm, species_flux_mol_m2_s=species_flux)

    @property
    def species(self) -> tuple[str, ...]:
        return tuple(self.species_flux_mol_m2_s)

    def interpolate_species(self, r_mm) -> dict[str, np.ndarray]:
        radius = np.asarray(r_mm, dtype=float)
        clipped = np.clip(radius, float(self.r_mm.min()), float(self.r_mm.max()))
        return {
            species: np.interp(clipped, self.r_mm, values)
            for species, values in self.species_flux_mol_m2_s.items()
        }

    def species_on_mesh(self, mesh: WaferMesh, *, mapping: str = "absolute", reference_radius_m: float | None = None) -> dict[str, np.ndarray]:
        return self.interpolate_species(map_profile_radius_mm(mesh, float(self.r_mm.max()), mapping, reference_radius_m))

    def elemental_on_mesh(self, mesh: WaferMesh, *, include_clusters: bool = True, mapping: str = "absolute",
                          reference_radius_m: float | None = None) -> dict[str, np.ndarray]:
        species_flux = self.species_on_mesh(mesh, mapping=mapping, reference_radius_m=reference_radius_m)
        if not include_clusters:
            species_flux = {k: v for k, v in species_flux.items() if k in {"Si", "Si2C", "SiC2"}}
        si = np.zeros_like(mesh.area_m2, dtype=float)
        c = np.zeros_like(mesh.area_m2, dtype=float)
        for species, flux in species_flux.items():
            stoich = SPECIES_STOICHIOMETRY[species]
            si = si + stoich["Si"] * flux
            c = c + stoich["C"] * flux
        ratio = np.divide(si, c, out=np.full_like(si, np.nan), where=c != 0.0)
        return {"J_Si_elem": si, "J_C_elem": c, "SiC_ratio_gas": ratio}


@dataclass(frozen=True)
class RadialTemperatureProfiles:
    profiles: dict[str, tuple[np.ndarray, np.ndarray]]

    @classmethod
    def from_csv(cls, path: str | Path) -> "RadialTemperatureProfiles":
        grouped: dict[str, list[tuple[float, float]]] = {}
        with Path(path).open("r", encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle):
                grouped.setdefault(row["profile"], []).append((float(row["r_mm"]), float(row["delta_T_K"])))
        profiles = {}
        for name, values in grouped.items():
            array = np.array(values, dtype=float)
            order = np.argsort(array[:, 0])
            profiles[name] = (array[order, 0], array[order, 1])
        if not profiles:
            raise ValueError(f"no profiles in radial temperature file: {path}")
        return cls(profiles=profiles)

    @property
    def names(self) -> tuple[str, ...]:
        return tuple(self.profiles)

    def delta_on_mesh(self, profile: str, mesh: WaferMesh, *, mapping: str = "absolute", reference_radius_m: float | None = None) -> np.ndarray:
        r_mm, delta_k = self.profiles[profile]
        radius = np.clip(map_profile_radius_mm(mesh, float(r_mm.max()), mapping, reference_radius_m), float(r_mm.min()), float(r_mm.max()))
        return np.interp(radius, r_mm, delta_k)

    def temperature_on_mesh(self, profile: str, mesh: WaferMesh, center_temperature_k: float, *, mapping: str = "absolute",
                            reference_radius_m: float | None = None) -> np.ndarray:
        return float(center_temperature_k) + self.delta_on_mesh(profile, mesh, mapping=mapping, reference_radius_m=reference_radius_m)


def map_profile_radius_mm(mesh: WaferMesh, profile_max_radius_mm: float, mapping: str = "absolute",
                          reference_radius_m: float | None = None) -> np.ndarray:
    """Radius (mm) at which to read a radial profile for each mesh cell.

    "absolute": profile radius = cell radius (profile and seed share the same reactor geometry).
    "normalized": profile radius = (r / R_seed) · R_profile, where R_profile is ``reference_radius_m``
    (the seed radius the profile was computed for) or, if absent, the profile's largest radius. Use this
    only to transfer a *shape* to a different seed size; it is not a substitute for re-running the CFD.
    """
    r_mm = mesh.r_center_m * 1.0e3
    if mapping == "absolute":
        return r_mm
    if mapping == "normalized":
        ref_mm = (reference_radius_m * 1.0e3) if reference_radius_m else profile_max_radius_mm
        return r_mm / (mesh.radius_m * 1.0e3) * ref_mm
    raise ValueError(f"unknown profile radius mapping {mapping!r}")


def evaluate_steady_cfd_wafer(
    config: WaferModelConfig,
    flux_profile: RadialFluxProfile,
    temperature_profiles: RadialTemperatureProfiles,
    *,
    profile_name: str,
    exposure_min: float,
    include_clusters: bool = True,
    n_time: int = 121,
) -> tuple[pd.DataFrame, dict]:
    """Evaluate reduced BCF/nucleation metrics from steady radial CFD fields."""

    mesh = config.mesh
    mapping = dict(mapping=config.profile_radius_mapping, reference_radius_m=config.profile_reference_radius_m)
    temperature_k = temperature_profiles.temperature_on_mesh(
        profile_name,
        mesh,
        config.temperature_field.center_temperature_k,
        **mapping,
    )
    species_flux = flux_profile.species_on_mesh(mesh, **mapping)
    elemental = flux_profile.elemental_on_mesh(mesh, include_clusters=include_clusters, **mapping)
    r_read = map_profile_radius_mm(mesh, float(flux_profile.r_mm.max()), **mapping)
    profile_extrapolated_fraction = float(np.sum(mesh.area_m2[r_read > float(flux_profile.r_mm.max()) + 1e-9]) / mesh.total_area_m2)
    sic_flux = np.minimum(elemental["J_Si_elem"], elemental["J_C_elem"])
    growth_rate_um_h = sic_flux * SIC_MOLAR_VOLUME_M3_MOL * 3600.0 * 1.0e6

    terrace_width_m = config.terrace_field.width_m(mesh)
    terrace_multiplier_bl = terrace_width_m / config.terrace_field.base_width_m
    step_density_m_inv = 1.0 / terrace_width_m
    area_m2 = mesh.area_m2
    surface_diffusivity = surface_diffusivity_for_temperature(
        config.surface_diffusivity_m2_s,
        temperature_k,
        reference_temperature_k=config.surface_diffusivity_reference_temperature_k
        or config.temperature_field.center_temperature_k,
        activation_eV=config.surface_diffusivity_activation_eV,
    )

    reference_flux = _area_weighted_average(sic_flux, area_m2)
    reference_buildup = perfect_sink_center_buildup(
        config.terrace_field.base_width_m,
        reference_flux,
        config.surface_diffusivity_m2_s,
    )

    edge_zone = np.zeros_like(area_m2, dtype=bool)
    if config.hazard.edge_zone_width_m > 0.0:
        edge_zone = mesh.r_outer_m >= mesh.radius_m - config.hazard.edge_zone_width_m
    edge_multiplier = np.where(edge_zone, config.hazard.edge_hazard_multiplier, 1.0)

    t_min = np.linspace(0.0, float(exposure_min), n_time)
    ce_initial = _ce_initial_coverage(config.surface_chemistry, mesh)
    ce_time = _ce_time_factor(config.surface_chemistry, t_min)
    n2_time = _n2_time_factor(config.surface_chemistry, t_min)

    last_buildup = perfect_sink_center_buildup(terrace_width_m, sic_flux, surface_diffusivity)
    normalized = np.divide(last_buildup, reference_buildup, out=np.zeros_like(last_buildup), where=reference_buildup > 0.0)
    temp_factor = {
        alpha: _temperature_factor(temperature_k, float(np.nanmean(temperature_k)), config.hazard.temperature_activation_k)
        for alpha in config.hazard.base_rate_m2_s
    }

    h_by_polytype = {}
    for alpha, base_rate in config.hazard.base_rate_m2_s.items():
        rate_time_area = []
        for idx, _t in enumerate(t_min):
            ce = ce_initial * ce_time[idx]
            n2 = n2_time[idx]
            surface_flux_multiplier = 1.0 + config.surface_chemistry.surface_flux_gain_per_ce * ce
            step_capture_multiplier = 1.0 + config.surface_chemistry.step_capture_gain_per_ce * ce
            local_buildup = perfect_sink_center_buildup(
                terrace_width_m,
                sic_flux * surface_flux_multiplier,
                surface_diffusivity,
            )
            local_buildup = np.divide(
                local_buildup,
                step_capture_multiplier,
                out=np.zeros_like(local_buildup),
                where=step_capture_multiplier > 0.0,
            )
            local_normalized = np.divide(
                local_buildup,
                reference_buildup,
                out=np.zeros_like(local_buildup),
                where=reference_buildup > 0.0,
            )
            chemistry_factor = _chemistry_rate_factor(
                alpha,
                temperature_k,
                ce,
                n2,
                terrace_multiplier_bl,
                config.surface_chemistry,
            )
            rate_time_area.append(
                float(base_rate)
                * local_normalized**config.hazard.buildup_exponent
                * temp_factor[alpha]
                * edge_multiplier
                * chemistry_factor
            )
        h_by_polytype[alpha] = np.trapezoid(np.array(rate_time_area), t_min * 60.0, axis=0)

    h_total = np.sum(np.array(list(h_by_polytype.values())), axis=0)
    expected_nuclei = h_total * area_m2
    p_2d = 1.0 - np.exp(-expected_nuclei)
    p_step = np.exp(-expected_nuclei)
    foreign_hazard_cell = (h_by_polytype.get("3C", 0.0) + h_by_polytype.get("6H", 0.0)) * area_m2
    polytypes = list(config.hazard.base_rate_m2_s)
    h_stack = np.vstack([h_by_polytype[a] for a in polytypes])
    dominant_polytype = np.array(polytypes, dtype=object)[np.argmax(h_stack, axis=0)]

    df_data = {
        "x_mm": mesh.x_m * 1.0e3,
        "y_mm": mesh.y_m * 1.0e3,
        "r_mm": mesh.r_center_m * 1.0e3,
        "phi_rad": mesh.phi_center_rad,
        "area_m2": area_m2,
        "temperature_profile": profile_name,
        "T_seed_K": temperature_k,
        "delta_T_from_center_K": temperature_k - config.temperature_field.center_temperature_k,
        "J_Si_atom_CFD": elemental["J_Si_elem"],
        "J_C_atom_CFD": elemental["J_C_elem"],
        "SiC_arriving_CFD": elemental["SiC_ratio_gas"],
        "J_SiC_units_C_limited_CFD": sic_flux,
        "growth_rate_um_h_proxy": growth_rate_um_h,
        "surface_diffusivity_m2_s": surface_diffusivity,
        "terrace_width_nm": terrace_width_m * 1.0e9,
        "terrace_multiplier_BL": terrace_multiplier_bl,
        "step_height_BL": terrace_multiplier_bl,
        "step_density_m_inv": step_density_m_inv,
        "edge_zone": edge_zone,
        "edge_hazard_multiplier": edge_multiplier,
        "BCF_n_center_final_proxy": last_buildup,
        "H_total_m2": h_total,
        "P_step_flow": p_step,
        "P_2D_nuc": p_2d,
        "N_islands_expected": expected_nuclei,
        "dominant_polytype": dominant_polytype,
    }
    for species, values in species_flux.items():
        df_data[f"J_{species}_CFD"] = values
    df = pd.DataFrame(df_data)
    for alpha, hazard in h_by_polytype.items():
        df[f"H_{alpha}_m2"] = hazard
        df[f"N_{alpha}_expected"] = hazard * area_m2

    summary = {
        "temperature_profile": profile_name,
        "exposure_min": float(exposure_min),
        "include_clusters": bool(include_clusters),
        "wafer_area_cm2": mesh.total_area_m2 * 1.0e4,
        "center_temperature_K": config.temperature_field.center_temperature_k,
        "min_delta_T_K": float(np.nanmin(df["delta_T_from_center_K"])),
        "max_delta_T_K": float(np.nanmax(df["delta_T_from_center_K"])),
        "area_weighted_delta_T_K": _area_weighted_average(df["delta_T_from_center_K"], area_m2),
        "min_growth_rate_um_h_proxy": float(np.nanmin(growth_rate_um_h)),
        "area_weighted_growth_rate_um_h_proxy": _area_weighted_average(growth_rate_um_h, area_m2),
        "max_growth_rate_um_h_proxy": float(np.nanmax(growth_rate_um_h)),
        "area_weighted_Si_C_arriving": _area_weighted_average(elemental["SiC_ratio_gas"], area_m2),
        "area_weighted_C_limited_flux_mol_m2_s": _area_weighted_average(sic_flux, area_m2),
        "area_weighted_step_flow_probability": float(np.sum(area_m2 * p_step) / mesh.total_area_m2),
        "area_weighted_2D_probability": float(np.sum(area_m2 * p_2d) / mesh.total_area_m2),
        "expected_total_nuclei": float(np.sum(expected_nuclei)),
        "expected_foreign_nuclei": float(np.sum(foreign_hazard_cell)),
        "probability_any_foreign_nucleus": float(1.0 - np.exp(-np.sum(foreign_hazard_cell))),
        "mean_terrace_width_nm": _area_weighted_average(terrace_width_m * 1.0e9, area_m2),
        "p95_terrace_width_nm": float(np.quantile(terrace_width_m * 1.0e9, 0.95)),
        "max_terrace_width_nm": float(np.max(terrace_width_m * 1.0e9)),
        "max_to_mean_hazard_ratio": float(np.max(h_total) / _area_weighted_average(h_total, area_m2)) if np.any(h_total) else 0.0,
        "reference_flux_mol_m2_s": float(reference_flux),
    }
    for alpha in polytypes:
        summary[f"expected_{alpha}_nuclei"] = float(np.sum(df[f"N_{alpha}_expected"]))
    summary["seed_diameter_mm"] = mesh.diameter_m * 1e3
    summary["profile_radius_mapping"] = config.profile_radius_mapping
    summary["profile_extrapolated_area_fraction"] = profile_extrapolated_fraction
    if config.kinetics is not None:
        sigma_v = supersaturation_from_net_carbon_flux(elemental["J_C_elem"], temperature_k, config.source,
                                                       config.kinetics.condensation_coefficient)
        polytypes = tuple(config.hazard.base_rate_m2_s)
        sigma_t = np.empty((len(t_min), len(area_m2)))
        for k in range(len(t_min)):
            ce = ce_initial * ce_time[k]
            sigma_t[k] = sigma_v * (1.0 + config.surface_chemistry.surface_flux_gain_per_ce * ce)

        def _mult(alpha, k):
            return edge_multiplier * _chemistry_rate_factor(alpha, temperature_k, ce_initial * ce_time[k], n2_time[k],
                                                            terrace_multiplier_bl, config.surface_chemistry)

        hazards, last, smax_peak = integrate_sigma_hazard(sigma_t, t_min * 60.0, temperature_k, terrace_width_m,
                                                          config.kinetics, polytypes=polytypes, rate_multiplier=_mult)
        attach_sigma_results(df, summary, hazards=hazards, last=last, smax_peak=smax_peak, sigma_v_final=sigma_t[-1],
                             area_m2=area_m2, params=config.kinetics, sigma_source="hertz_knudsen_inversion_of_cfd_carbon_flux")
        summary["condensation_coefficient"] = config.kinetics.condensation_coefficient
    else:
        summary["hazard_model"] = "legacy_flux_power_law"
    return df, summary


def _area_weighted_average(values, area_m2: np.ndarray) -> float:
    array = np.asarray(values, dtype=float)
    return float(np.sum(array * area_m2) / np.sum(area_m2))
