import numpy as np

from sic_pvt.nucleation_2d import integrated_hazard, probability_from_hazard
from sic_pvt.polytype_2d import (
    delta_mu_from_effective_supersaturation,
    fissel_effective_supersaturation,
    softmax_polytype_probabilities,
)


def test_constant_intensity_hazard_matches_poisson():
    t = np.linspace(0.0, 10.0, 101)
    rate = np.full_like(t, 2.0)
    area = np.full_like(t, 0.5)
    H = integrated_hazard(t, rate, area)
    assert abs(H - 10.0) < 1e-12
    assert abs(probability_from_hazard(H) - (1.0 - np.exp(-10.0))) < 1e-12


def test_fissel_effective_supersaturation_carbon_carrier_formula():
    assert fissel_effective_supersaturation(1.0, 2.0, 1.0, 1.0) == 5.0 / 3.0


def test_polytype_softmax_prefers_lower_barrier():
    probs = softmax_polytype_probabilities({"4H": 10.0, "6H": 15.0, "3C": 20.0})
    assert probs["4H"] > probs["6H"] > probs["3C"]
    assert abs(sum(probs.values()) - 1.0) < 1e-12


def test_delta_mu_increases_with_supersaturation():
    dm = delta_mu_from_effective_supersaturation(2300.0, [1.1, 2.0])
    assert dm[1] > dm[0] > 0.0
