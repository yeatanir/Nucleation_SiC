#!/usr/bin/env python3
"""Generate SiC ReaxFF starting geometries for edge-nucleation screens."""

from __future__ import annotations

import argparse
from pathlib import Path

from sic_pvt.reaxff_starting_geometries import (
    DEFAULT_CASES,
    LARGE_THIN_TERRACE_CASES,
    generate_campaign,
)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--cif",
        type=Path,
        default=Path("dft/SiC.cif"),
        help="Input 4H-SiC CIF path.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("reaxff/edge_nucleation_geometries/starting_geometries"),
        help="Output campaign folder.",
    )
    parser.add_argument(
        "--preset",
        choices=("edge-campaign", "large-thin-terrace"),
        default="edge-campaign",
        help="Geometry set to generate.",
    )
    parser.add_argument("--nx", type=int, default=None, help="Supercell repeats along orthogonal A.")
    parser.add_argument("--ny", type=int, default=None, help="Supercell repeats along orthogonal B.")
    parser.add_argument("--nz", type=int, default=None, help="Supercell repeats along C.")
    args = parser.parse_args()

    if args.preset == "large-thin-terrace":
        cases = LARGE_THIN_TERRACE_CASES
        nx = args.nx or 48
        ny = args.ny or 28
        nz = args.nz or 1
    else:
        cases = DEFAULT_CASES
        nx = args.nx or 12
        ny = args.ny or 6
        nz = args.nz or 3

    rows = generate_campaign(args.output, args.cif, cases=cases, nx=nx, ny=ny, nz=nz)
    print(f"Wrote {len(rows)} ReaxFF starting geometries to {args.output}")
    for row in rows:
        print(f"- {row['case']}: {row['atom_count']} atoms")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
