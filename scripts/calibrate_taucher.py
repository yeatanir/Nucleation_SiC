"""Reproduce Taucher et al. 2024 (CrystEngComm 26, 6322): GP surrogate, sensitivity (Table 2) and MCMC calibration (Table 3).

Usage:  python scripts/calibrate_taucher.py DIR [--iter 300000]
DIR holds the two ESI files of the paper (top and bottom pyrometer training data, 150 COMSOL samples each), e.g.
data/private/taucher2024/top_pyrometer_training_data.txt and bottom_pyrometer_training_data.txt. They are not
redistributed with this repository.
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from sic_pvt.reactor.surrogate import (TAUCHER_CALIBRATED, TAUCHER_INPUTS, TAUCHER_SLOPE_STEP, TAUCHER_TABLE2,  # noqa: E402
                                       TAUCHER_TABLE3, TAUCHER_TABLE5, sensitivity, taucher_calibration, taucher_models)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dir")
    ap.add_argument("--iter", type=int, default=300_000)
    a = ap.parse_args()
    d = Path(a.dir)
    top = next(d.glob("*top*")), next(d.glob("*bottom*"))
    t = time.time()
    M = taucher_models(*top)
    print(f"GP fits ({time.time() - t:.1f} s); length scales (normalised inputs):")
    for n in TAUCHER_INPUTS:
        print(f"  {n:13s} top {M['T_top'].length_scales[n]:10.3g}   bottom {M['T_bottom'].length_scales[n]:10.3g}")
    S = sensitivity(M["T_top"], n_lhs=2000, n_values=50, steps=TAUCHER_SLOPE_STEP)
    print("\nTable 2, mean slope ± std (per unit step; paper value):")
    for n in TAUCHER_INPUTS:
        print(f"  {n:13s} {S[n][0]:9.3f} ± {S[n][1]:7.3f}   ({TAUCHER_TABLE2[n]})")
    t = time.time()
    post = taucher_calibration(M, n_iter=a.iter)
    print(f"\nTable 3, posterior mean ± std ({a.iter} Metropolis steps, {time.time() - t:.0f} s, acceptance {post.accept:.2f}):")
    for n in TAUCHER_CALIBRATED:
        m, s = TAUCHER_TABLE3[n]
        print(f"  {n:13s} {post.mean[n]:9.4g} ± {post.std[n]:8.3g}   (paper {m} ± {s})")
    print(f"  mean absolute error on the calibration run: {post.mae_C:.2f} °C (paper 9.75 °C)")
    res = []
    for P, z, Tt, Tb in TAUCHER_TABLE5:
        x = {"P": P, "z": z, "f": 7.0, "eps_SiC": 0.875, "eps_steel": 0.2, **post.mean}
        X = np.array([[x[n] for n in TAUCHER_INPUTS]])
        res += [M["T_top"].predict(X)[0] - Tt, M["T_bottom"].predict(X)[0] - Tb]
    print(f"  test run (Table 5): mean |error| {np.mean(np.abs(res)):.1f} °C, max {np.max(np.abs(res)):.1f} °C")


if __name__ == "__main__":
    main()
