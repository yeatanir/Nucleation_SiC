import numpy as np

from sic_pvt.constants import K_B_EV
from sic_pvt.kmc.rates import detailed_balance_reverse_rate


def test_forward_reverse_rate_ratio_matches_boltzmann():
    T = 1800.0
    forward = 3.0
    delta_g = 0.2
    reverse = detailed_balance_reverse_rate(forward, delta_g, T)
    assert abs(forward / reverse - np.exp(-delta_g / (K_B_EV * T))) < 1e-15
