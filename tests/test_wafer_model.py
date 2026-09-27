import numpy as np

from sic_pvt.gas_transport import RegimeAwarePressureTransport
from sic_pvt.recipe import Recipe
from sic_pvt.source_thermodynamics import GraphiteBufferedSiCSource
from sic_pvt.wafer import GaussianSpot, RadialTemperatureField, SpatialFluxModifier, TerraceField, WaferMesh
from sic_pvt.wafer_model import (
    PolytypeHazardParameters,
    SurfaceChemistryParameters,
    WaferModelConfig,
    evaluate_wafer_recipe,
    wafer_recipe_suite,
)


def _small_model(edge_multiplier=1.0):
    base_width = 3.595e-9
    return WaferModelConfig(
        mesh=WaferMesh.circular(diameter_m=0.165, n_radial=4, n_azimuthal=8),
        temperature_field=RadialTemperatureField(center_temperature_k=2319.15, edge_delta_k=0.0),
        flux_modifier=SpatialFluxModifier(),
        terrace_field=TerraceField(base_width_m=base_width, center_multiplier=edge_multiplier, edge_multiplier=edge_multiplier),
        source=GraphiteBufferedSiCSource(),
        source_temperature_k=2473.0,
        transport=RegimeAwarePressureTransport(diffusive_transition_torr=20.0),
        surface_diffusivity_m2_s=1.0e-8,
        hazard=PolytypeHazardParameters({"4H": 1.0e-8, "6H": 2.0e-9, "3C": 5.0e-10}),
    )


def test_wider_terraces_increase_wafer_hazard():
    recipe = Recipe("low_pressure", np.array([0.0, 10.0]), np.array([2.0, 2.0]))
    _, summary_1bl = evaluate_wafer_recipe(_small_model(1.0), recipe, n_time=5)
    _, summary_4bl = evaluate_wafer_recipe(_small_model(4.0), recipe, n_time=5)
    assert summary_4bl["expected_total_nuclei"] > summary_1bl["expected_total_nuclei"]


def test_wafer_recipe_suite_contains_requested_variants():
    current = Recipe("current", np.array([0.0, 144.0]), np.array([600.0, 2.0]))
    suite = wafer_recipe_suite(current)
    assert {
        "instant_drop",
        "linear_pressure_delayed",
        "log_linear_pressure",
        "fast_exponential_tau5",
        "current",
        "slow_exponential_tau60",
        "no_2torr_hold",
        "current_with_2torr_hold",
    } == set(suite)


def test_gaussian_spot_creates_local_spatial_variation():
    mesh = WaferMesh.circular(diameter_m=0.165, n_radial=8, n_azimuthal=16)
    field = SpatialFluxModifier(spots=(GaussianSpot(amplitude=0.5, x_center_m=0.02, y_center_m=0.0, sigma_m=0.01),))
    values = field.evaluate(mesh)
    assert values.max() > 1.3
    assert values.min() < 1.001


def test_edge_zone_multiplier_increases_edge_hazard():
    recipe = Recipe("low_pressure", np.array([0.0, 10.0]), np.array([2.0, 2.0]))
    baseline = _small_model(1.0)
    edge_model = WaferModelConfig(
        mesh=baseline.mesh,
        temperature_field=baseline.temperature_field,
        flux_modifier=baseline.flux_modifier,
        terrace_field=baseline.terrace_field,
        source=baseline.source,
        source_temperature_k=baseline.source_temperature_k,
        transport=baseline.transport,
        surface_diffusivity_m2_s=baseline.surface_diffusivity_m2_s,
        hazard=PolytypeHazardParameters(
            {"4H": 1.0e-8, "6H": 2.0e-9, "3C": 5.0e-10},
            edge_zone_width_m=0.03,
            edge_hazard_multiplier=10.0,
        ),
    )
    df, edge_summary = evaluate_wafer_recipe(edge_model, recipe, n_time=5)
    _, baseline_summary = evaluate_wafer_recipe(baseline, recipe, n_time=5)
    assert df["edge_zone"].any()
    assert edge_summary["expected_total_nuclei"] > baseline_summary["expected_total_nuclei"]


def test_ce_barrier_shift_reduces_foreign_hazard():
    recipe = Recipe("low_pressure", np.array([0.0, 10.0]), np.array([2.0, 2.0]))
    baseline = _small_model(1.0)
    ce_model = WaferModelConfig(
        mesh=baseline.mesh,
        temperature_field=baseline.temperature_field,
        flux_modifier=baseline.flux_modifier,
        terrace_field=baseline.terrace_field,
        source=baseline.source,
        source_temperature_k=baseline.source_temperature_k,
        transport=baseline.transport,
        surface_diffusivity_m2_s=baseline.surface_diffusivity_m2_s,
        hazard=baseline.hazard,
        surface_chemistry=SurfaceChemistryParameters(
            ce_preload_coverage=1.0,
            ce_barrier_shift_eV={"6H": 0.25, "3C": 0.25},
        ),
    )
    df, ce_summary = evaluate_wafer_recipe(ce_model, recipe, n_time=5)
    _, baseline_summary = evaluate_wafer_recipe(baseline, recipe, n_time=5)
    assert df["Ce_preload_coverage_initial"].min() == 1.0
    assert ce_summary["expected_foreign_nuclei"] < baseline_summary["expected_foreign_nuclei"]


def test_ce_n_macrostep_penalty_increases_bunched_hazard():
    recipe = Recipe("low_pressure", np.array([0.0, 10.0]), np.array([2.0, 2.0]))
    baseline = _small_model(4.0)
    ce_n_model = WaferModelConfig(
        mesh=baseline.mesh,
        temperature_field=baseline.temperature_field,
        flux_modifier=baseline.flux_modifier,
        terrace_field=baseline.terrace_field,
        source=baseline.source,
        source_temperature_k=baseline.source_temperature_k,
        transport=baseline.transport,
        surface_diffusivity_m2_s=baseline.surface_diffusivity_m2_s,
        hazard=baseline.hazard,
        surface_chemistry=SurfaceChemistryParameters(
            ce_preload_coverage=1.0,
            n2_activity=1.0,
            ce_n_macrostep_hazard_gain=2.0,
        ),
    )
    _, ce_n_summary = evaluate_wafer_recipe(ce_n_model, recipe, n_time=5)
    _, baseline_summary = evaluate_wafer_recipe(baseline, recipe, n_time=5)
    assert ce_n_summary["expected_total_nuclei"] > baseline_summary["expected_total_nuclei"]
