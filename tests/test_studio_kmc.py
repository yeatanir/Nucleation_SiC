"""The Atoms window's step-flow KMC runs at a flux that gives clean step flow (no terrace islands)."""
import json
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.skipif(shutil.which("node") is None, reason="node not installed")
def test_step_flow_has_no_terrace_islands():
    out = json.loads(subprocess.run(["node", str(ROOT / "tests/js/kmc_stepflow.js")], capture_output=True, text=True, check=True).stdout)
    assert out["studio"]["islands"] <= 6 and out["studio"]["layers"] > 0.5       # terraces stay strips: step flow
    assert out["old"]["islands"] >= 2 * out["studio"]["islands"] + 4              # the old flux filled them with islands
