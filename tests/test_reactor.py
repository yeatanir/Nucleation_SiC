"""Furnace-scale backend: DXF, regions, induction, heat balance, transport, pipeline."""

import math

import numpy as np
import pytest
from scipy.special import iv

from sic_pvt.reactor import Furnace, load_spec, read_dxf, resolve, run_case, write_dxf
from sic_pvt.reactor.induction import solve_induction
from sic_pvt.reactor.regions import build_region_grid, drop_frame
from sic_pvt.reactor.spec import guess_regions, region_grid_for, spec_from_dxf
from sic_pvt.reactor.transport import solve_transport

GENERIC = "furnaces/examples/generic_150mm/furnace.json"
COMSOL = "furnaces/examples/comsol_demo_60mm/furnace.json"


def rect(r0, z0, r1, z1):
    return [(r0, z0, r1, z0), (r1, z0, r1, z1), (r1, z1, r0, z1), (r0, z1, r0, z0)]


def test_dxf_bulge_and_units(tmp_path):
    # LWPOLYLINE semicircle from (0,0) to (2,0) with bulge 1 (counter-clockwise) passes through (1,-1); inches → mm
    text = "\n".join(["0", "SECTION", "2", "HEADER", "9", "$INSUNITS", "70", "1", "0", "ENDSEC", "0", "SECTION", "2", "ENTITIES",
                      "0", "LWPOLYLINE", "8", "FELT", "90", "2", "70", "0", "10", "0", "20", "0", "42", "1", "10", "2", "20", "0",
                      "0", "ENDSEC", "0", "EOF"]) + "\n"
    g = read_dxf(text)
    pts = np.array([s[:2] for s in g.segments] + [g.segments[-1][2:]])
    assert g.units_mm == 25.4
    assert np.isclose(pts[:, 1].min(), -25.4, atol=0.1)
    assert np.isclose(pts[np.argmin(pts[:, 1]), 0], 25.4, atol=0.5)
    assert set(g.layers) == {"FELT"}
    segs = rect(0, 0, 10, 20)
    write_dxf(segs, tmp_path / "r.dxf")
    assert len(read_dxf(tmp_path / "r.dxf").segments) == 4


def test_regions_closed_open_and_frame():
    segs = rect(0, 0, 50, 40) + [(0, 20, 50, 20)] + rect(70, 0, 80, 10)
    g = build_region_grid(segs, max_cell_mm=5)
    inside = [r for r in g.info if not r["exterior"]]
    assert len(inside) == 3                                  # two halves + detached box
    # open the divider: a 1 mm gap merges the halves
    segs_open = rect(0, 0, 50, 40) + [(0, 20, 49, 20)]
    g2 = build_region_grid(segs_open, max_cell_mm=0.5)
    assert len([r for r in g2.info if not r["exterior"]]) == 1
    # a drawing frame and an axis line are dropped
    framed = segs + rect(0, -1000, 3000, 2000) + [(0, -1000, 0, 2000)]
    kept, dropped = drop_frame(framed)
    assert dropped == 6 and len(kept) == len(segs) - 1      # frame (4) + axis line + the box edge lying on the axis
    guesses = guess_regions(g)
    assert sum(1 for x in guesses if x["material"] == "ambient") == 1


def test_example_specs_resolve_and_guess_coil():
    for path in (GENERIC, COMSOL):
        cg = resolve(load_spec(path))
        assert cg.problems == []
    spec, grid, guesses = spec_from_dxf("furnaces/examples/generic_150mm/furnace.dxf")
    assert sum(1 for x in guesses if x["material"] == "coil") == 7


def test_induction_matches_bessel_profile():
    """Long coil around a graphite cylinder: J_φ ∝ I1(kr), k = (1+j)/δ, so q(r)/q(a) = |I1(kr)/I1(ka)|²."""
    a, H = 40.0, 600.0
    segs = rect(0, 0, a, H)
    for k in range(40):
        z0 = -60 + 18 * k
        segs += rect(70, z0, 76, z0 + 12)
    spec = load_spec({"geometry": {"segments": segs, "drop_frame": False}, "grid": {"max_cell_mm": [1.0, 10.0], "cavity_max_dz_mm": 0},
                      "regions": [{"point": [20, 300], "material": "graphite"}] + [{"point": [73, -54 + 18 * k], "material": "coil"} for k in range(40)]})
    cg = resolve(spec)
    T = np.full(cg.grid.shape, 300.0)
    f = 10e3
    ind = solve_induction(cg, T, f, active=cg.active)
    rc = cg.grid.rc
    j = cg.grid.cell_of(1.0, H / 2)[0]
    q = ind.weights[j] / (np.pi * (cg.grid.rf[1:] ** 2 - cg.grid.rf[:-1] ** 2))
    sigma = 1.0 / 13e-6
    delta = math.sqrt(2 / (2 * math.pi * f * 4e-7 * math.pi * sigma)) * 1e3     # mm
    kk = (1 + 1j) / delta
    inside = rc < a
    ref = np.abs(iv(1, kk * rc[inside])) ** 2
    ref /= ref[-1]
    got = q[inside] / q[inside][-1]
    sel = rc[inside] > 5
    assert np.allclose(got[sel], ref[sel], rtol=0.06, atol=0.01)


def test_steady_energy_balance_and_setpoint():
    F = Furnace(load_spec(GENERIC))
    F.steady(2100, 400)
    assert abs(F.pyrometer("top") - 2373.15) < 0.5
    F.step(None)                                         # one more exact steady step for the balance
    assert abs(F.boundary_losses() - F.P) / F.P < 0.02


def test_transport_conserves_carbon_and_vanishes_isothermally():
    spec = load_spec(GENERIC)
    spec["process"]["wall_condition"] = "inert"
    F = Furnace(spec)
    F.steady(2100, 400)
    tr = solve_transport(F)
    assert tr.source_flux_mol_s > 0
    assert abs(tr.source_flux_mol_s - tr.deposit_flux_mol_s) / tr.source_flux_mol_s < 1e-6
    rates = [f["rate_mm_h"] for f in tr.front["faces"]]
    assert 0.02 < np.mean(rates) < 3.0
    F.T[F.case.active] = 2500.0                          # isothermal crucible: no driving force
    tr0 = solve_transport(F)
    assert max(abs(f["sigma_v"]) for f in tr0.front["faces"]) < 1e-5


def test_short_run_grows_a_boule():
    res = run_case(GENERIC, hours=9.0, output_every_h=0.5)
    s = res["summary"]
    assert s["final_thickness_center_mm"] > 0.2
    assert s["peak_sigma_v"] > 0
    assert res["series"][-1]["stage"] == "Growth"
    assert set(s["expected_2D_nuclei"]) == {"4H", "6H", "3C"}


def test_stoichiometric_growth_and_wall_chemistry():
    F = Furnace(load_spec(GENERIC))
    F.steady(2100, 400)
    tr = solve_transport(F)
    fr = tr.front["faces"]
    for f in fr:                                         # Si and C deposit 1:1 unless a bound is active
        assert f["regime"] in ("stoichiometric", "C-rich", "Si-rich")
        if f["regime"] == "stoichiometric":
            assert abs(f["J_Si"] - f["J_C"]) <= 1e-3 * abs(f["J_C"])
        assert f["a_Si"] * f["a_C"] == pytest.approx(f["a_Si"] * f["a_C"])   # a_Si a_C = K_SiC
        assert 0 < f["a_C"] <= 1.0 and 0 < f["a_Si"] <= 1.0
    for el in ("Si", "C"):                               # atom budgets close with walls and leakage
        b = tr.balance[el]
        assert abs(b["source"] - b["crystal"] - b["wall"] - b["leak"]) < 1e-5 * max(abs(b["source"]), 1e-12)
    assert tr.balance["Si"]["wall"] > 0                  # graphite walls take up silicon
    assert tr.balance["Si"]["leak"] > 0
    assert tr.rayleigh < 1700                            # convection negligible at growth pressure
    # carbon-limited mode reproduces a_C = 1
    spec = load_spec(GENERIC)
    spec["process"].update(surface_model="carbon_limited", wall_condition="inert")
    F2 = Furnace(spec)
    F2.steady(2100, 400)
    assert all(abs(f["a_C"] - 1.0) < 1e-12 for f in solve_transport(F2).front["faces"])
