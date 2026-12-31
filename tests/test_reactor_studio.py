"""The browser engine (studio/src/engine) must agree with the Python backend."""

import json
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from sic_pvt.reactor import Furnace, load_spec
from sic_pvt.reactor.spec import region_grid_for
from sic_pvt.reactor.transport import solve_transport

ROOT = Path(__file__).resolve().parents[1]
NODE = shutil.which("node")


@pytest.mark.skipif(NODE is None, reason="node not installed")
@pytest.mark.parametrize("path", ["furnaces/examples/generic_150mm/furnace.json", "furnaces/examples/comsol_demo_60mm/furnace.json"])
def test_browser_engine_matches_python(path):
    out = subprocess.run([NODE, str(ROOT / "tests/js/parity.js"), str(ROOT / path)], capture_output=True, text=True, timeout=600, check=True)
    js = json.loads(out.stdout)
    spec = load_spec(ROOT / path)
    grid = region_grid_for(spec)
    assert (js["NR"], js["NZ"], js["regions"]) == (grid.shape[1], grid.shape[0], len(grid.info))
    F = Furnace(spec)
    F.steady(spec["recipe"].get("Tset", 2050), spec["recipe"].get("Pgrow", 267))
    tr = solve_transport(F)
    fr = tr.front["faces"]
    assert np.isclose(js["load_W"], F.P, rtol=1e-6)
    assert np.isclose(js["top_K"], F.pyrometer("top"), atol=1e-4)
    assert np.allclose(js["front_T"], [f["T_K"] for f in fr], atol=1e-4)
    assert np.allclose(js["front_sigma"], [f["sigma_v"] for f in fr], rtol=1e-5, atol=1e-9)
    assert np.allclose(js["front_rate"], [f["rate_mm_h"] for f in fr], rtol=1e-5, atol=1e-9)
    assert np.allclose(js["front_aC"], [f["a_C"] for f in fr], rtol=1e-6)
    assert np.isclose(js["si_wall"], tr.balance["Si"]["wall"], rtol=1e-5)


def test_studio_build_is_self_contained(tmp_path):
    import importlib.util
    spec = importlib.util.spec_from_file_location("build_studio", ROOT / "scripts/build_studio.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    out = mod.build(False, tmp_path / "s.html")
    html = out.read_text()
    assert "%%" not in html
    assert "furnaces/private" not in html and "Untitled" not in html
    assert html.count("SiCEngine") >= 2
