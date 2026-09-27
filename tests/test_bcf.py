import numpy as np

from sic_pvt.bcf import perfect_sink_center_buildup, perfect_sink_profile


def test_perfect_sink_center_matches_formula():
    L = 4.0e-9
    F = 2.0e12
    D = 1.0e-8
    x = np.array([0.0, L / 2.0, L])
    profile = perfect_sink_profile(x, L, F, D)
    assert profile[1] == perfect_sink_center_buildup(L, F, D)
    assert profile[0] == 0.0
    assert profile[2] == 0.0


def test_bcf_buildup_scales_as_l_squared():
    F = 1.0
    D = 2.0
    base = perfect_sink_center_buildup(1.0, F, D)
    doubled = perfect_sink_center_buildup(2.0, F, D)
    assert doubled / base == 4.0
