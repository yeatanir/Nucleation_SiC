"""Reacting source bed (graphitization / recrystallization), porous plate and polycrystal deposits."""
import copy

import numpy as np

from sic_pvt.reactor import Furnace, load_spec
from sic_pvt.reactor.poly_deposit import PolyDeposit
from sic_pvt.reactor.source_bed import M_C, M_SIC, SourceBed
from sic_pvt.reactor.transport import solve_transport

GENERIC = "furnaces/examples/generic_150mm/furnace.json"


def _bed():
    F = Furnace(load_spec(GENERIC))
    return F, SourceBed(F)


def test_bed_starts_as_powder_and_conserves_atoms():
    F, b = _bed()
    f_sic, f_res, eps = b.fractions()
    assert np.allclose(eps[b.src], 0.65) and np.allclose(f_res[b.src], 0.0)
    si0 = (b.N_SiC + b.N_Si)[b.mask].sum()
    c0 = (b.N_SiC + b.N_C)[b.mask].sum()
    rng = np.random.default_rng(0)
    u = rng.normal(0, 1, b.mask.shape)
    si_out = np.where(b.mask, 3e-5 * u * b.N_SiC / 3600.0, 0.0)            # within each cell's inventory
    c_out = np.where(b.mask, 0.3 * si_out, 0.0)
    b.update(si_out, c_out, 3600.0)
    assert np.isclose((b.N_SiC + b.N_Si)[b.mask].sum(), si0 - si_out[b.mask].sum() * 3600.0, rtol=1e-12)
    assert np.isclose((b.N_SiC + b.N_C)[b.mask].sum(), c0 - c_out[b.mask].sum() * 3600.0, rtol=1e-12)
    assert (b.N_SiC >= 0).all() and (b.N_C >= 0).all() and (b.N_Si >= 0).all()


def test_si_rich_loss_graphitizes_and_condensation_recrystallizes():
    F, b = _bed()
    j, i = np.argwhere(b.src)[0]
    j2, i2 = np.argwhere(b.src)[-1]
    si_out = np.zeros(b.mask.shape)
    c_out = np.zeros(b.mask.shape)
    n, n2 = b.N_SiC[j, i], b.N_SiC[j2, i2]
    si_out[j, i], c_out[j, i] = 0.5 * n / 3600.0, 0.1 * n / 3600.0        # Si-rich vapour leaves: carbon stays behind
    si_out[j2, i2], c_out[j2, i2] = -0.3 * n / 3600.0, -0.3 * n / 3600.0  # stoichiometric condensation
    b.update(si_out, c_out, 3600.0)
    g = b.graphitized()
    assert g[j, i] > 0.3 and np.isclose(b.N_C[j, i], 0.4 * n)               # 0.5 n SiC gone, 0.4 n carbon left
    assert np.isclose(b.N_SiC[j2, i2], n2 + 0.3 * n) and b.fractions()[2][j2, i2] < 0.65
    st = b.stats()
    assert np.isclose(st["source_recryst_g"], 0.3 * n * M_SIC * 1e3) and st["source_carbon_g"] > 0


def test_pores_close_at_the_recrystallization_limit():
    F, b = _bed()
    k = tuple(np.argwhere(b.src)[0])
    b.N_SiC[k] *= (1 - 0.35) / (1 - 0.65)                                # densified to ε = 0.35
    a_sub, a_dep = b.exchange_area()
    assert a_sub[k] == 0.0 and a_dep[k] == 0.0


def test_porous_plate_is_inserted_above_the_source():
    spec = load_spec(GENERIC)
    spec["process"]["porous_plate"] = {"gap_mm": 10, "thickness_mm": 3, "porosity": 0.4}
    F = Furnace(spec)
    plate = F.cg.role == "plate"
    assert plate.any()
    src_top = F.case.zf[np.nonzero((F.cg.role == "source").any(axis=1))[0].max() + 1]
    zc = F.case.zc[np.nonzero(plate.any(axis=1))[0]]
    assert (zc > src_top + 0.010 - 1e-9).all() and (zc < src_top + 0.013 + 1e-9).all()
    b = SourceBed(F)
    assert np.allclose(b.fractions()[2][b.plate], 0.4) and (b.N_SiC[b.plate] == 0).all()


def test_transport_budget_closes_with_the_bed_and_feeds_its_inventory():
    F = Furnace(load_spec(GENERIC))
    F.steady(2100, 667, hours=30, dt=300)
    tr = solve_transport(F)
    for el in ("Si", "C"):
        b = tr.balance[el]
        assert np.isclose(b["source"], b["crystal"] + b["poly"] + b["wall"] + b["leak"], rtol=2e-3, atol=1e-12), (el, b)
    si0 = (F.bed.N_SiC + F.bed.N_Si)[F.bed.mask].sum()
    F.bed.update(tr.front["bed"]["si_out"], tr.front["bed"]["c_out"], 600.0)
    si1 = (F.bed.N_SiC + F.bed.N_Si)[F.bed.mask].sum()
    assert np.isclose(si0 - si1, tr.balance["Si"]["source"] * 600.0, rtol=1e-9)


def test_polycrystal_fills_a_cell_once_its_faces_hold_its_volume():
    F = Furnace(load_spec(GENERIC))
    P = PolyDeposit(F)
    c, cg = F.case, F.cg
    cav = (cg.role == "growth_cavity") & c.gas
    j, i = np.argwhere(cav)[len(np.argwhere(cav)) // 2]
    A = 2 * np.pi * c.rf[i] * c.dz[j]
    need = c.vol[j, i] / A                                               # film thickness that fills the cell
    rows = [{"key": (j, i - 1, 1), "gas": (j, i), "T_K": 2500.0, "J_Si": 0.0, "J_C": 0.0, "area_m2": A, "a_C": 0.5,
             "rate_m_s": 0.6 * need / 3600.0, "sigma": 0.01, "r_mm": c.rf[i] * 1e3, "z_mm": c.zc[j] * 1e3}]
    F._poly_nucleated.add((j, i - 1, 1))

    class TR:
        front = {"walls": [], "poly": rows}

    assert not P.step(TR, 3600.0, 1.0, (0.0, 0.0))
    assert np.isclose(P.stats()["poly_mass_g"], 0.6 * c.vol[j, i] * 3210e3)
    assert P.step(TR, 3600.0, 2.0, (0.0, 0.0))
    assert cg.role[j, i] == "poly" and cg.material[j, i] == "sic_poly"
    assert np.isclose(P.stats()["poly_mass_g"], c.vol[j, i] * 3210e3)    # filled cell, films reset
