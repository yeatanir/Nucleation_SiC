from pathlib import Path

import numpy as np

from sic_pvt.bcf import perfect_sink_center_buildup
from sic_pvt.cfd_coupling import RadialFluxProfile, RadialTemperatureProfiles, evaluate_steady_cfd_wafer
from sic_pvt.recipe import Recipe
from sic_pvt.wafer_model import evaluate_wafer_recipe, surface_diffusivity_for_temperature

from test_wafer_model import _small_model


ROOT = Path(__file__).resolve().parents[1]


def test_radial_flux_profile_includes_cluster_stoichiometry():
    profile = RadialFluxProfile.from_csv(ROOT / "data" / "cfd_flux_radial_steady_from_excel.csv")
    model = _small_model(1.0)
    elemental_all = profile.elemental_on_mesh(model.mesh, include_clusters=True)
    elemental_core = profile.elemental_on_mesh(model.mesh, include_clusters=False)
    assert np.all(elemental_all["J_C_elem"] >= elemental_core["J_C_elem"])
    assert np.all(elemental_all["J_Si_elem"] >= elemental_core["J_Si_elem"])
    assert np.nanmean(elemental_all["SiC_ratio_gas"]) > 1.0


def test_temperature_profiles_are_relative_to_center():
    profiles = RadialTemperatureProfiles.from_csv(ROOT / "data" / "seed_temperature_profiles_digitized.csv")
    model = _small_model(1.0)
    temp = profiles.temperature_on_mesh("P+29", model.mesh, 2319.15)
    assert temp.max() > 2319.15 + 10.0
    assert temp.min() >= 2319.15


def test_surface_diffusivity_arrhenius_field_changes_with_temperature():
    temperature = np.array([2300.0, 2320.0])
    diffusivity = surface_diffusivity_for_temperature(1.0e-8, temperature, reference_temperature_k=2310.0, activation_eV=0.96)
    assert diffusivity[1] > diffusivity[0]


def test_perfect_sink_buildup_accepts_local_diffusivity_array():
    buildup = perfect_sink_center_buildup(np.array([1.0, 1.0]), np.array([1.0, 1.0]), np.array([1.0, 2.0]))
    assert np.allclose(buildup, [0.125, 0.0625])


def test_steady_cfd_wafer_evaluator_runs():
    model = _small_model(2.0)
    flux = RadialFluxProfile.from_csv(ROOT / "data" / "cfd_flux_radial_steady_from_excel.csv")
    temps = RadialTemperatureProfiles.from_csv(ROOT / "data" / "seed_temperature_profiles_digitized.csv")
    df, summary = evaluate_steady_cfd_wafer(model, flux, temps, profile_name="F+29", exposure_min=10.0, n_time=5)
    assert len(df) == len(model.mesh.area_m2)
    assert summary["expected_total_nuclei"] > 0.0
    assert summary["area_weighted_growth_rate_um_h_proxy"] > 0.0


def test_existing_wafer_evaluator_still_runs_with_default_diffusivity():
    model = _small_model(1.0)
    recipe = Recipe("low_pressure", np.array([0.0, 10.0]), np.array([2.0, 2.0]))
    _df, summary = evaluate_wafer_recipe(model, recipe, n_time=5)
    assert summary["expected_total_nuclei"] > 0.0
