"""Surface-to-surface radiation in the growth cavity."""

import math

import numpy as np

from sic_pvt.reactor import Furnace, load_spec
from sic_pvt.reactor.radiation import build_enclosure, enclosure_faces, view_factors

GENERIC = "furnaces/examples/generic_150mm/furnace.json"


def _cylinder(a, L, nr=20, nz=28):
    rf = np.concatenate([np.linspace(0, a, nr + 1), [a + 0.01]])
    zf = np.concatenate([[-0.01], np.linspace(0, L, nz + 1), [L + 0.01]])
    cav = np.zeros((len(zf) - 1, len(rf) - 1), bool)
    cav[1:-1, :-1] = True
    mat = np.full(cav.shape, "graphite", object)
    return rf, zf, cav, mat, np.ones(cav.shape, bool)


def test_view_factors_match_coaxial_disks():
    for a, L in ((0.05, 0.07), (0.075, 0.03)):
        rf, zf, cav, mat, act = _cylinder(a, L)
        faces = enclosure_faces(cav, rf, zf, mat, act)
        F, lost = view_factors(cav, rf, zf, faces)
        A = np.array([f["area"] for f in faces])
        bot = np.array([f["d"] == 3 for f in faces])
        top = np.array([f["d"] == 2 for f in faces])
        mc = (A[bot, None] * F[bot][:, top]).sum() / A[bot].sum()
        R = a / L
        S = 2 + 1 / R ** 2
        assert lost == 0.0
        assert abs(mc - 0.5 * (S - math.sqrt(S * S - 4))) < 0.01
        assert np.allclose(F.sum(1), 1.0)                     # closed enclosure


def test_enclosure_reciprocity_and_exchange():
    rf, zf, cav, mat, act = _cylinder(0.05, 0.07)
    enc = build_enclosure(cav, rf, zf, mat, act)
    A = np.array([f["area"] for f in enc.faces])
    assert np.allclose(A[:, None] * enc.F, (A[:, None] * enc.F).T, rtol=1e-9, atol=1e-15)
    assert np.allclose(enc.S, enc.S.T) and (enc.S >= 0).all()
    # black enclosure: S_ij = A_i F_ij
    mat_b = np.full(cav.shape, "gas", object)                # neighbour treated as black
    act_b = np.zeros(cav.shape, bool)
    encb = build_enclosure(cav, rf, zf, mat_b, act_b)
    Ab = np.array([f["area"] for f in encb.faces])
    off = ~np.eye(len(Ab), dtype=bool)
    AF = Ab[:, None] * encb.F
    assert np.allclose(encb.S[off], 0.5 * (AF + AF.T)[off], rtol=1e-6, atol=1e-15)


def test_s2s_furnace_energy_balance_and_cavity_gas_conduction_only():
    spec = load_spec(GENERIC)
    F = Furnace(spec)
    assert F.case.enclosure is not None and F.case.enclosure.lost_fraction < 1e-3
    kr, kz, _ = F._props()
    from sic_pvt.reactor.materials import k_argon
    cav = F.case.s2s_cav
    assert np.allclose(kr[cav], k_argon(F.T[cav]))           # no effective radiative conductivity in the cavity
    F.steady(2100, 400)
    F.step(None)
    assert abs(F.boundary_losses() - F.P) / F.P < 0.02
    spec2 = load_spec(GENERIC)
    spec2["thermal"]["cavity_radiation"] = "effective"
    F2 = Furnace(spec2)
    assert F2.case.enclosure is None
