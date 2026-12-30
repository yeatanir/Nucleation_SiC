#!/usr/bin/env python3
"""Run the transparent vicinal KMC reference model for one CFD cell."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from sic_pvt.kmc.coupling import evaluate_cfd_cell


def main() -> None:
    parser = argparse.ArgumentParser()
    # defaults: CFD seed-centre net fluxes (data/cfd_flux_radial_steady_from_excel.csv), molecules m^-2 s^-1
    parser.add_argument("--temperature-K", type=float, default=2319.15)
    parser.add_argument("--terrace-width-nm", type=float, default=3.595)
    parser.add_argument("--duration-s", type=float, default=2.0e-6)
    parser.add_argument("--ensemble", type=int, default=2)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--J-Si", type=float, default=2.41e21)
    parser.add_argument("--J-Si2C", type=float, default=1.20e21)
    parser.add_argument("--J-SiC2", type=float, default=1.48e21)
    args = parser.parse_args()
    result = evaluate_cfd_cell(
        temperature_k=args.temperature_K,
        terrace_width_m=args.terrace_width_nm * 1.0e-9,
        species_flux_m2_s={"Si": args.J_Si, "Si2C": args.J_Si2C, "SiC2": args.J_SiC2},
        duration_s=args.duration_s,
        ensemble=args.ensemble,
        seed=args.seed,
    )
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
