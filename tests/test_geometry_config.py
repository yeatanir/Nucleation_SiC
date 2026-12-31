"""Seed size and reactor geometry come from config; profiles map onto any seed."""

from pathlib import Path

import numpy as np

from sic_pvt.cfd_coupling import RadialFluxProfile, RadialTemperatureProfiles, evaluate_steady_cfd_wafer, map_profile_radius_mm
from sic_pvt.config import build_model_config, load_config
from sic_pvt.wafer import WaferMesh

ROOT = Path(__file__).resolve().parents[1]


def _cfg(name, **over):
    c = load_config(ROOT / "configs" / name)
    c["wafer"]["n_radial"], c["wafer"]["n_azimuthal"] = 24, 4
    for k, v in over.items():
        c.setdefault("geometry", {})[k] = v
    return build_model_config(c, base_dir=ROOT)


def test_seed_diameter_and_offcut_come_from_geometry_section():
    m = _cfg("wafer_165mm_cfd_sigma.yaml", seed_diameter_mm=150.0, offcut_deg=8.0)
    assert abs(m.mesh.diameter_m - 0.150) < 1e-12
    assert abs(m.terrace_field.base_width_m - 2.51325e-10 / np.tan(np.radians(8.0))) < 1e-15
    assert m.kinetics is not None


def test_normalized_profile_mapping_scales_radius():
    mesh = WaferMesh.circular(diameter_m=0.144, n_radial=4, n_azimuthal=2)
    r_abs = map_profile_radius_mm(mesh, 82.5, "absolute")
    r_norm = map_profile_radius_mm(mesh, 82.5, "normalized", 0.0825)
    assert np.allclose(r_norm, r_abs * 82.5 / 72.0)


def test_sigma_cfd_evaluation_runs_for_two_seed_sizes_and_reports_geometry():
    flux = RadialFluxProfile.from_csv(ROOT / "data" / "cfd_flux_radial_steady_from_excel.csv")
    temps = RadialTemperatureProfiles.from_csv(ROOT / "data" / "seed_temperature_profiles_digitized.csv")
    out = {}
    for name in ("wafer_165mm_cfd_sigma.yaml", "wafer_144mm_dxf_sigma.yaml"):
        m = _cfg(name)
        df, s = evaluate_steady_cfd_wafer(m, flux, temps, profile_name="F+29", exposure_min=10.0, n_time=3)
        assert s["hazard_model"] == "sigma_bcf_cnt"
        assert {"sigma_vapour", "sigma_terrace_max_final", "foreign_fraction_of_nuclei"} <= set(df.columns)
        assert "legacy_expected_total_nuclei" in s
        out[name] = s
    assert abs(out["wafer_144mm_dxf_sigma.yaml"]["seed_diameter_mm"] - 144.0) < 1e-9
    assert out["wafer_165mm_cfd_sigma.yaml"]["profile_extrapolated_area_fraction"] == 0.0


def test_absolute_mapping_flags_extrapolation_for_larger_seed():
    flux = RadialFluxProfile.from_csv(ROOT / "data" / "cfd_flux_radial_steady_from_excel.csv")
    temps = RadialTemperatureProfiles.from_csv(ROOT / "data" / "seed_temperature_profiles_digitized.csv")
    m = _cfg("wafer_165mm_cfd_sigma.yaml", seed_diameter_mm=200.0)
    _df, s = evaluate_steady_cfd_wafer(m, flux, temps, profile_name="F+29", exposure_min=10.0, n_time=3)
    assert s["profile_extrapolated_area_fraction"] > 0.2
