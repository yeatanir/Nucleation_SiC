"""Our thermodynamics against Ramadan et al., J. Cryst. Growth 693 (2026) 128724 (Fig. 7a, Eq. 15, Eq. 31)."""
import numpy as np

from sic_pvt.reactor.benchmarks import SRC, a_si_1d, epp, kaldis
from sic_pvt.reactor.transport import diffusivity

# paper Fig. 7a (COMSOL / 1-D, diffusion only, Ts = 2500 K, read from the figure)
FIG7A = {20: 0.27, 40: 0.30, 60: 0.34, 80: 0.40, 100: 0.45}


def test_seed_si_activity_matches_paper_fig7a():
    for dT, ref in FIG7A.items():
        a, _ = a_si_1d(2500.0, 2500.0 + dT)
        assert abs(a - ref) < 0.07, (dT, a, ref)
    vals = [a_si_1d(2500.0, 2500.0 + d)[0] for d in FIG7A]
    assert np.all(np.diff(vals) > 0)                     # C-rich at small ΔT, toward Si-rich at large ΔT
    slope = (vals[-1] - vals[0]) / 80.0
    assert 0.0015 < slope < 0.0035                       # paper: ≈ 0.0024 per K


def test_stefan_flow_raises_activity():
    for dT in (40, 80):
        assert a_si_1d(2500.0, 2500.0 + dT, P=700.0)[0] > a_si_1d(2500.0, 2500.0 + dT)[0]


def test_diffusivity_and_epp_orders_of_magnitude():
    d = kaldis(2500.0, 700.0)
    assert abs(d - 0.0385) < 1e-3
    assert np.isclose(diffusivity("SiC2", 2500.0, 700.0, "kaldis"), d)
    for s in ("Si", "Si2C", "SiC2"):
        assert 1.0 < diffusivity(s, 2500.0, 700.0) / d < 3.0
    p = SRC.partial_pressure_pa(2500.0)
    assert p["SiC2"] < epp(2500.0) < p["Si"]             # EPP sits between our SiC2 and Si pressures
