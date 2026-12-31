"""Wafer-resolved nucleation physics: vicinal angle, Brice-type facet, spiral spacing, seed-edge guardrail."""
import math

import numpy as np

from sic_pvt.reactor.nucleation_map import (EDGE_ONSET_J, EDGE_ONSET_S, EDGE_ONSET_T, BILAYER_M, bcf_sigma1,
                                            edge_rate_m2_s, facet_supersaturation, front_slope, spiral_spacing_m,
                                            terrace_map)
from sic_pvt.surface_kinetics import SurfaceKineticsParameters

KIN = SurfaceKineticsParameters()
R = np.linspace(1.0, 75.0, 40)


def test_flat_front_has_uniform_offcut_terraces_and_no_facet_without_growth():
    L, tl, facet, dA, sig_map, st = terrace_map(R, np.zeros_like(R), np.zeros_like(R), np.full_like(R, 2500.0), 4.0, KIN)
    assert np.allclose(tl, math.tan(math.radians(4.0)))
    assert np.allclose(L, BILAYER_M / math.tan(math.radians(4.0)))     # 3.59 nm
    assert not facet.any() and st["facet_area_mm2"] == 0.0


def test_convex_front_opens_an_offcentre_facet_on_the_upstep_side():
    h = 14.0 * (1 - (R / 76.0) ** 2)                                   # parabolic dome, 14 mm at the centre
    sig = np.full_like(R, 0.05)
    L, tl, facet, dA, sig_map, st = terrace_map(R, h, sig, np.full_like(R, 2500.0), 4.0, KIN, grad_T_K_mm=2.0, dsigma_dT=0.011)
    assert facet.any()
    cx, cy = st["facet_center_mm"]
    assert cx < 0 and abs(cy) < 1e-6                                    # φ = 180°: slope cancels the off-cut
    # the tangent point of the dome: |dh/dr| = tan 4° at r = tan4° · 76² / 28
    assert abs(abs(cx) - math.tan(math.radians(4)) * 76 ** 2 / 28) < 25
    assert np.all(sig_map[facet] > 0.05)                               # facet runs at σ_f > σ_v
    assert L[facet].min() > 10 * L[~facet].max() / 10                  # spiral-spaced terraces are wide


def test_facet_lag_follows_brice_scaling():
    """δ = Δσ_f / (dσ/dT · G_T): doubling the crystal gradient halves the lag and shrinks the facet."""
    h = 14.0 * (1 - (R / 76.0) ** 2)
    args = (R, h, np.full_like(R, 0.05), np.full_like(R, 2500.0), 4.0, KIN)
    a = terrace_map(*args, grad_T_K_mm=1.0, dsigma_dT=0.011)[-1]
    b = terrace_map(*args, grad_T_K_mm=2.0, dsigma_dT=0.011)[-1]
    assert abs(a["facet_lag_mm"] / b["facet_lag_mm"] - 2.0) < 1e-9
    assert b["facet_diameter_mm"] < a["facet_diameter_mm"]


def test_bcf_spiral_and_facet_supersaturation():
    s1 = float(bcf_sigma1(2500.0, KIN))
    assert 0.05 < s1 < 1.0
    sf = float(facet_supersaturation(0.05, 2500.0, KIN))
    assert abs(sf - math.sqrt(0.05 * s1)) < 1e-12 and sf > 0.05
    lam = float(spiral_spacing_m(0.1, 2500.0, KIN))
    beta = KIN.step_free_energy_at(2500.0)
    assert abs(lam - 19 * beta * KIN.omega_2d_m2 / (1.380649e-23 * 2500.0 * math.log(1.1))) < 1e-18
    assert np.isinf(spiral_spacing_m(0.0, 2500.0, KIN))


def test_front_slope_matches_numpy_gradient_and_parabola():
    h = 14.0 * (1 - (R / 76.0) ** 2)
    s = front_slope(R, h)
    assert np.allclose(s[1:-1], -2 * 14.0 * R[1:-1] / 76.0 ** 2, rtol=1e-9)


def test_edge_guardrail_reproduces_yang_onset_by_construction():
    J = float(edge_rate_m2_s(EDGE_ONSET_S, EDGE_ONSET_T))
    assert abs(J / EDGE_ONSET_J - 1.0) < 1e-9
    assert edge_rate_m2_s(1.0, 2700.0) == 0.0
    assert edge_rate_m2_s(1.2, 2700.0) < 1e-20 < edge_rate_m2_s(1.6, 2700.0)
