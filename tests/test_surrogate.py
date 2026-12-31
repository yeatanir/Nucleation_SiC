"""GP surrogate, sensitivity sweep and Metropolis calibration (Taucher et al. 2024 workflow)."""
from pathlib import Path

import numpy as np
import pytest

from sic_pvt.reactor.surrogate import (TAUCHER_CALIBRATED, TAUCHER_INPUTS, TAUCHER_SLOPE_STEP, TAUCHER_TABLE2, TAUCHER_TABLE3,
                                       GaussianProcess, calibrate, latin_hypercube, sensitivity, taucher_calibration, taucher_models)

ROOT = Path(__file__).resolve().parents[1]
TOP = ROOT / "data/private/taucher2024/top_pyrometer_training_data.txt"
BOT = ROOT / "data/private/taucher2024/bottom_pyrometer_training_data.txt"


def _toy(X):
    # a smooth "furnace": T rises with power P, falls with insulation conductivity C, weak interaction
    P, z, C = X[:, 0], X[:, 1], X[:, 2]
    return 1500 + 60 * P + 2.0 * z - 300 * C + 4 * P * (C - 1)


def test_gp_reproduces_a_smooth_function_and_its_slopes():
    rng = np.random.default_rng(0)
    lo, hi = np.array([5.0, -30.0, 0.9]), np.array([11.0, 35.0, 1.5])
    X = lo + latin_hypercube(80, 3, rng) * (hi - lo)
    gp = GaussianProcess(["P", "z", "C"], lo, hi).fit(X, _toy(X), restarts=2)
    Xt = lo + rng.random((200, 3)) * (hi - lo)
    assert np.sqrt(np.mean((gp.predict(Xt) - _toy(Xt)) ** 2)) < 0.5
    mu, sd = gp.predict(Xt[:5], return_std=True)
    assert np.all(sd < 2.0)
    s = sensitivity(gp, n_lhs=300, n_values=20)
    assert abs(s["P"][0] - (60 + 4 * (1.2 - 1))) < 0.5       # mean of 60 + 4(C − 1) over C ∈ [0.9, 1.5]
    assert abs(s["z"][0] - 2.0) < 0.1 and abs(s["C"][0] - (-300 + 4 * 8)) < 2


def test_metropolis_recovers_a_known_parameter():
    rng = np.random.default_rng(1)
    lo, hi = np.array([5.0, -30.0, 0.9]), np.array([11.0, 35.0, 1.5])
    X = lo + latin_hypercube(80, 3, rng) * (hi - lo)
    gp = GaussianProcess(["P", "z", "C"], lo, hi).fit(X, _toy(X), restarts=1)
    truth = 1.31
    data = [{"P": P, "z": z, "T": float(_toy(np.array([[P, z, truth]]))[0])} for P, z in [(6, -20), (7, 0), (8, 15), (9, 30), (10, -10)]]
    post = calibrate({"T": gp}, data, ["P", "z"], ["C"], {"C": (0.9, 1.5)}, n_iter=20_000, burn=2_000, sigma_C=1.0)
    assert abs(post.mean["C"] - truth) < 0.01 and post.std["C"] < 0.01


@pytest.mark.skipif(not (TOP.exists() and BOT.exists()), reason="Taucher ESI training data not present (data/private/taucher2024)")
def test_reproduces_taucher_tables_2_and_3():
    M = taucher_models(TOP, BOT, restarts=2)
    ell = M["T_top"].length_scales
    assert abs(ell["P"] - 1.72) < 0.15 and abs(ell["C_lambda_ins"] - 3.15) < 0.3       # Table 2 length scales
    S = sensitivity(M["T_top"], n_lhs=600, n_values=20, steps=TAUCHER_SLOPE_STEP)
    for n in ("P", "z", "f", "eps_c", "gamma_ins", "C_gamma_c", "C_lambda_ins", "C_lambda_c"):
        assert abs(S[n][0] - TAUCHER_TABLE2[n]) <= 0.05 * abs(TAUCHER_TABLE2[n]) + 0.05, (n, S[n], TAUCHER_TABLE2[n])
    post = taucher_calibration(M, n_iter=60_000)
    for n in TAUCHER_CALIBRATED:
        m, s = TAUCHER_TABLE3[n]
        assert abs(post.mean[n] - m) < 1.5 * s, (n, post.mean[n], m)
    assert post.mae_C < 11.0                                                              # paper: 9.75 °C
