"""Analytic-limit checks for the supersaturation-based surface kinetics."""

import numpy as np
import pytest

from sic_pvt.source_thermodynamics import GraphiteBufferedSiCSource
from sic_pvt.surface_kinetics import (
    SurfaceKineticsParameters,
    capture_efficiency,
    critical_nucleus,
    hertz_knudsen_carbon_scale,
    local_kinetics,
    max_terrace_supersaturation,
    nucleation_rate_m2_s,
    supersaturation_from_net_carbon_flux,
    supersaturation_from_partial_pressures,
    terrace_supersaturation_profile,
    transport_limited_supersaturation,
)

SRC = GraphiteBufferedSiCSource()
L1 = 3.595e-9


def test_vant_hoff_interpolation_reproduces_table_and_is_smooth_in_inverse_T():
    p = SRC.partial_pressure_pa(2473.0)
    assert abs(p["Si"] - 136.2 * 0.7067) / p["Si"] < 1e-6
    # ln p is linear in 1/T between table rows
    t = np.array([2200.0, 2300.0, 2473.0])
    lnp = np.log(SRC.partial_pressure_pa(t)["SiC2"])
    slope1 = (lnp[1] - lnp[0]) / (1 / t[1] - 1 / t[0])
    slope2 = (lnp[2] - lnp[1]) / (1 / t[2] - 1 / t[1])
    assert abs(slope1 - slope2) / abs(slope1) < 1e-9


def test_carbon_supersaturation_is_one_at_equal_temperature():
    assert abs(SRC.carbon_supersaturation(2400.0, 2400.0) - 1.0) < 1e-12
    assert SRC.carbon_supersaturation(2450.0, 2400.0) > 1.0


def test_hertz_knudsen_inversion_round_trip():
    t = 2350.0
    p_eq = SRC.partial_pressure_pa(t)
    sigma = 0.07
    flux = sigma * hertz_knudsen_carbon_scale(t, p_eq, 0.5)
    assert abs(supersaturation_from_net_carbon_flux(flux, t, SRC, 0.5) - sigma) < 1e-12
    local = {k: v * (1 + sigma) for k, v in p_eq.items()}
    assert abs(supersaturation_from_partial_pressures(local, t, SRC) - sigma) < 1e-12


def test_transport_closure_bounded_by_open_system_value_and_rises_at_low_pressure():
    s_hi = transport_limited_supersaturation(SRC, 2473.0, 2400.0, 2000.0, 0.1)
    s_lo = transport_limited_supersaturation(SRC, 2473.0, 2400.0, 200.0, 0.1)
    s_open = SRC.carbon_supersaturation(2473.0, 2400.0) - 1.0
    assert 0.0 < s_hi < s_lo < s_open


def test_bcf_perfect_sink_no_desorption_limit_recovers_L2_over_8xs2():
    for xs in (50e-9, 1e-6):
        smax = max_terrace_supersaturation(1.0, L1, xs)
        assert abs(smax - L1**2 / (8 * xs**2)) / smax < 0.01


def test_bcf_wide_terrace_sees_full_vapour_supersaturation():
    assert abs(max_terrace_supersaturation(0.3, 500e-9, 5e-9) - 0.3) < 1e-4


def test_bcf_capture_efficiency_matches_tanh_form():
    xs = 4e-9
    for L in (2e-9, 8e-9, 30e-9):
        lam = L / (2 * xs)
        assert abs(capture_efficiency(L, xs) - np.tanh(lam) / lam) < 2e-3


def test_schwoebel_barrier_raises_terrace_supersaturation_and_moves_peak_to_descending_edge():
    xs = 20e-9
    sym = max_terrace_supersaturation(1.0, 4 * L1, xs)
    es = max_terrace_supersaturation(1.0, 4 * L1, xs, 0.0, np.inf)
    assert es > 3.0 * sym   # → 4× in the L ≪ x_s limit (L²/2x_s² vs L²/8x_s²)
    u, prof = terrace_supersaturation_profile(1.0, 4 * L1, xs, 0.0, np.inf)
    assert np.argmax(prof) == 0  # reflecting descending edge at x = 0


def test_finite_kinetic_length_raises_supersaturation_toward_vapour_value():
    xs = 20e-9
    s0 = max_terrace_supersaturation(1.0, L1, xs)
    s1 = max_terrace_supersaturation(1.0, L1, xs, 5e-9, 5e-9)
    assert s1 > s0


def test_nucleation_rate_monotonic_and_zero_without_driving_force():
    p = SurfaceKineticsParameters()
    t = 2319.15
    r = nucleation_rate_m2_s(np.array([0.0, 0.5, 2.0, 6.0]), t, p)
    assert r[0] == 0.0 and np.all(np.diff(r) >= 0.0) and r[-1] > 0.0


def test_polytype_excess_suppresses_foreign_nuclei():
    p = SurfaceKineticsParameters()
    t = 2319.15
    r4 = nucleation_rate_m2_s(0.5, t, p, "4H")
    r6 = nucleation_rate_m2_s(0.5, t, p, "6H")
    r3 = nucleation_rate_m2_s(0.5, t, p, "3C")
    assert r4 > r6 > r3 > 0.0


def test_critical_nucleus_scales_as_inverse_square_of_driving_force():
    p = SurfaceKineticsParameters(edge_free_energy_model="bare")
    n1, _ = critical_nucleus(np.exp(0.2) - 1, 2300.0, p)
    n2, _ = critical_nucleus(np.exp(0.4) - 1, 2300.0, p)
    assert abs(n1 / n2 - 4.0) < 1e-9


def test_tsk_step_free_energy_is_below_bare_value_at_growth_temperature():
    p = SurfaceKineticsParameters(edge_energy_eV=0.5)
    assert p.step_free_energy_at(2319.15) < 0.8 * p.step_free_energy_j_m
    assert abs(p.step_free_energy_at(300.0) / p.step_free_energy_j_m - 1.0) < 1e-4


def test_local_kinetics_wider_terraces_increase_nucleation():
    p = SurfaceKineticsParameters(diffusion_length_ref_m=5e-9, edge_energy_eV=0.4)
    lk = local_kinetics(np.array([3.0, 3.0]), 2319.15, np.array([L1, 8 * L1]), p)
    assert lk.nucleation_rate_m2_s["4H"][1] > lk.nucleation_rate_m2_s["4H"][0]
    assert lk.max_terrace_supersaturation[1] > lk.max_terrace_supersaturation[0]


@pytest.mark.parametrize("sigma", [0.05, 0.5])
def test_steady_vicinal_growth_is_nucleation_free_for_default_priors(sigma):
    """With x_s ≫ L (1 BL, 4°), the terrace centre sees only ~L²/8x_s² of σ_v: step flow is safe."""
    lk = local_kinetics(np.array([sigma]), 2319.15, np.array([L1]), SurfaceKineticsParameters())
    assert lk.nucleation_rate_m2_s["4H"][0] < 1e-30
