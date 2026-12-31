"""Validation of the solid-on-solid vicinal KMC against continuum limits."""

import numpy as np
import pytest

from sic_pvt.kmc.sos_vicinal import HAVE_NUMBA, SOSParameters, VicinalSOSKMC, bcf_growth_rate_BL_s, _correct_next, SEQ4H, DEPTH

pytestmark = pytest.mark.skipif(not HAVE_NUMBA, reason="KMC validation runs need numba (pip install numba)")
T = 2319.15


def _model(sigma_runs_ml=2.0, eb=0.5, xs=2.0e-9, rows=8, ly=16, seed=3):
    p = SOSParameters.from_continuum(T, xs, eb)
    return p, VicinalSOSKMC(p, terrace_rows=rows, n_steps=4, ly=ly, seed=seed)


def test_parameter_mapping_reproduces_continuum_diffusion_length():
    p = SOSParameters.from_continuum(T, 7.5e-9, 0.6)
    assert abs(p.diffusion_length_m() - 7.5e-9) / 7.5e-9 < 1e-12


def test_4h_rule_continues_the_abcb_sequence():
    let = np.zeros((1, DEPTH), dtype=np.int64)
    for h in range(DEPTH):
        let[0, h] = SEQ4H[h % 4]
    for h in range(3, 12):
        assert _correct_next(let, 0, h) == SEQ4H[(h + 1) % 4]


def test_no_net_growth_at_equilibrium_flux():
    p, m = _model()
    feq = p.equilibrium_flux_per_site()
    r = m.run(3.0 / feq, supersaturation=0.0)
    assert abs(r.net_growth_BL) < 0.25
    assert r.desorbed > 0 and r.adsorbed > 0


def test_mass_balance_is_exact():
    p, m = _model()
    feq = p.equilibrium_flux_per_site()
    r = m.run(1.0 / feq, supersaturation=1.0)
    assert abs((r.adsorbed - r.desorbed) - np.sum(m.h - m.h0)) == 0


@pytest.mark.parametrize("sigma", [0.5, 2.0])
def test_growth_rate_matches_bcf_with_desorption(sigma):
    p, m = _model(rows=12, ly=32, seed=7)
    feq = p.equilibrium_flux_per_site()
    r = m.run(10.0 / feq / (1 + sigma), supersaturation=sigma)
    bcf = bcf_growth_rate_BL_s(p, sigma, m.terrace_width_m)
    assert abs(r.growth_rate_BL_s / bcf - 1.0) < 0.15


def test_terrace_islands_appear_at_high_supersaturation_but_not_at_equilibrium():
    p = SOSParameters.from_continuum(T, 4e-9, 0.5)
    low = VicinalSOSKMC(p, terrace_rows=40, n_steps=4, ly=32, seed=5)
    high = VicinalSOSKMC(p, terrace_rows=40, n_steps=4, ly=32, seed=5)
    feq = p.equilibrium_flux_per_site()
    # count clusters of ≥ 8 units: smaller ones are thermal fluctuations at E_b = 2.5 kT
    nlow = max(low.run(0.15 / feq, supersaturation=0.0, min_island=8).islands for _ in range(4))
    nhigh = max(high.run(0.15 / feq / 9, supersaturation=8.0, min_island=8).islands for _ in range(4))
    assert nlow == 0
    assert nhigh >= 1
