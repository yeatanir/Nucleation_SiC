#!/usr/bin/env python3
"""Extract deposition metrics from completed AMS ReaxFF no-charge runs.

Run this script with the AMS ``amspython`` executable because the RKF reader
is provided by ``scm.plams``.
"""

from __future__ import annotations

import argparse
import csv
import math
import re
from collections import defaultdict
from pathlib import Path
from statistics import mean


BO_THRESHOLD = 0.30
BOHR_TO_ANGSTROM = 0.529177210903
PROJECTILE_ATOM_COUNTS = {"Si": 1, "Si2C": 3, "SiC2": 3}


def read(kf, section: str, key: str, default=None):
    try:
        return kf.read(section, key)
    except Exception:
        return default


def parse_case(name: str) -> dict[str, object]:
    pattern = re.compile(
        r"^(?P<substrate>.+)_(?P<projectile>Si2C|SiC2|Si)_v(?P<speed>[0-9.]+)_h(?P<height>[0-9.]+)"
        r"(?:_rep(?P<replica>[0-9]+))?_no_charges$"
    )
    match = pattern.match(name)
    if not match:
        raise ValueError(f"Could not parse case name: {name}")
    return {
        "case": name,
        "substrate": match.group("substrate"),
        "projectile": match.group("projectile"),
        "speed_A_fs": float(match.group("speed")),
        "height_A": float(match.group("height")),
        "replica": int(match.group("replica") or 1),
        "charge_mode": "no_charges",
    }


def minimum_image(delta: float, period: float) -> float:
    return delta - round(delta / period) * period if period > 0.0 else delta


def frame_coords(raw: list[float]) -> list[tuple[float, float, float]]:
    return [tuple(raw[i : i + 3]) for i in range(0, len(raw), 3)]


def projectile_bonds(kf, frame: int, projectile_indices: list[int], n_substrate: int) -> tuple[int, float]:
    indexes = read(kf, "History", f"Bonds.Index({frame})", [])
    atoms = read(kf, "History", f"Bonds.Atoms({frame})", [])
    orders = read(kf, "History", f"Bonds.Orders({frame})", [])
    bonded_pairs: set[tuple[int, int]] = set()
    strong_orders: list[float] = []
    for projectile_index in projectile_indices:
        if projectile_index + 1 >= len(indexes):
            continue
        start = int(indexes[projectile_index]) - 1
        end = int(indexes[projectile_index + 1]) - 1
        for offset in range(start, end):
            neighbor = int(atoms[offset])
            order = float(orders[offset])
            if neighbor <= n_substrate and order >= BO_THRESHOLD:
                bonded_pairs.add((projectile_index + 1, neighbor))
                strong_orders.append(order)
    return len(bonded_pairs), max(strong_orders, default=0.0)


def extract_run(results_dir: Path, case_info: dict[str, object]) -> dict[str, object]:
    from scm.plams import KFFile

    kf = KFFile(str(results_dir / "ams.rkf"))
    n_substrate = int(read(kf, "ChemicalSystem(1)", "nAtoms", 0))
    n_projectile = PROJECTILE_ATOM_COUNTS[str(case_info["projectile"])]
    initial_coords = frame_coords(read(kf, "ChemicalSystem(1)", "Coords", []))
    history_frames = int(read(kf, "History", "nEntries", 0))
    if history_frames < 1 or n_substrate < 1:
        raise ValueError(f"Incomplete RKF history: {results_dir}")

    lattice = read(kf, "ChemicalSystem(1)", "LatticeVectors", [])
    lx = float(lattice[0]) if len(lattice) >= 1 else 0.0
    ly = float(lattice[4]) if len(lattice) >= 5 else 0.0
    substrate_coords = initial_coords[:n_substrate]
    max_substrate_z = max(coord[2] for coord in substrate_coords)

    temperatures = [float(value) for value in read(kf, "MDHistory", "Temperature(1)", [])]
    total_energies = [float(value) for value in read(kf, "MDHistory", "TotalEnergy(1)", [])]
    potential_energies = [float(value) for value in read(kf, "MDHistory", "PotentialEnergy(1)", [])]
    kinetic_energies = [float(value) for value in read(kf, "MDHistory", "KineticEnergy(1)", [])]
    times = [float(value) for value in read(kf, "MDHistory", "Time(1)", [])]
    molecules = [float(value) for value in read(kf, "MDHistory", "Number of molecules(1)", [])]
    closest_distances: list[float] = []
    projectile_z: list[float] = []
    projectile_bond_counts: list[int] = []
    projectile_bond_orders: list[float] = []

    for frame in range(1, history_frames + 1):
        coords = frame_coords(read(kf, "History", f"Coords({frame})", []))
        if len(coords) >= n_substrate + n_projectile:
            projectile_atoms = coords[n_substrate : n_substrate + n_projectile]
            projectile_z.append(sum(atom[2] for atom in projectile_atoms) / len(projectile_atoms) * BOHR_TO_ANGSTROM)
            distances = []
            for projectile_atom in projectile_atoms:
                for atom in substrate_coords:
                    dx = minimum_image(projectile_atom[0] - atom[0], lx)
                    dy = minimum_image(projectile_atom[1] - atom[1], ly)
                    dz = projectile_atom[2] - atom[2]
                    distances.append(math.sqrt(dx * dx + dy * dy + dz * dz) * BOHR_TO_ANGSTROM)
            closest_distances.append(min(distances, default=math.nan))
            count, maximum = projectile_bonds(kf, frame, list(range(n_substrate, n_substrate + n_projectile)), n_substrate)
            projectile_bond_counts.append(count)
            projectile_bond_orders.append(maximum)

    final_bond_count = projectile_bond_counts[-1] if projectile_bond_counts else 0
    final_bond_order = projectile_bond_orders[-1] if projectile_bond_orders else 0.0
    final_bond_orders = [float(value) for value in read(kf, "History", f"Bonds.Orders({history_frames})", [])]
    md_results = {
        key: read(kf, "MDResults", key, math.nan)
        for key in ("MaxTemperature", "MeanTemperature", "StdDevTemperature", "MaxPotentialEnergy", "MinPotentialEnergy")
    }
    return {
        **case_info,
        "results_dir": str(results_dir),
        "n_substrate_atoms": n_substrate,
        "n_projectile_atoms": n_projectile,
        "n_history_frames": history_frames,
        "end_time_fs": times[-1],
        "initial_temperature_K": temperatures[0],
        "final_temperature_K": temperatures[-1],
        "mean_temperature_K": sum(temperatures) / len(temperatures),
        "peak_temperature_K": max(temperatures),
        "temperature_std_K": (sum((value - sum(temperatures) / len(temperatures)) ** 2 for value in temperatures) / len(temperatures)) ** 0.5,
        "md_max_temperature_K": float(md_results["MaxTemperature"]),
        "md_mean_temperature_K": float(md_results["MeanTemperature"]),
        "md_std_temperature_K": float(md_results["StdDevTemperature"]),
        "initial_total_energy_Ha": total_energies[0],
        "final_total_energy_Ha": total_energies[-1],
        "delta_total_energy_Ha": total_energies[-1] - total_energies[0],
        "final_potential_energy_Ha": potential_energies[-1],
        "final_kinetic_energy_Ha": kinetic_energies[-1],
        "final_molecule_count": molecules[-1],
        "minimum_projectile_surface_distance_A": min(closest_distances, default=math.nan),
        "final_projectile_surface_distance_A": closest_distances[-1] if closest_distances else math.nan,
        "initial_projectile_z_A": projectile_z[0] if projectile_z else math.nan,
        "final_projectile_z_A": projectile_z[-1] if projectile_z else math.nan,
        "projectile_z_displacement_A": projectile_z[-1] - projectile_z[0] if projectile_z else math.nan,
        "final_projectile_bond_count": final_bond_count,
        "final_max_projectile_bond_order": final_bond_order,
        "maximum_projectile_bond_order": max(projectile_bond_orders, default=0.0),
        "projectile_bonded_ever": bool(any(count > 0 for count in projectile_bond_counts)),
        "final_total_bond_count": len(final_bond_orders) // 2,
        "final_max_bond_order": max(final_bond_orders, default=0.0),
        "bond_order_threshold": BO_THRESHOLD,
    }


def write_summary(rows: list[dict[str, object]], path: Path) -> None:
    grouped: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in rows:
        grouped[str(row["substrate"])].append(row)
    lines = ["# ReaxFF No-Charge Campaign Summary", "", f"Completed cases: {len(rows)}", ""]
    for substrate, entries in sorted(grouped.items()):
        bonded = sum(bool(row["projectile_bonded_ever"]) for row in entries)
        min_gap = min(float(row["minimum_projectile_surface_distance_A"]) for row in entries)
        peak_temp = max(float(row["md_max_temperature_K"]) for row in entries)
        final_molecules = mean(float(row["final_molecule_count"]) for row in entries)
        lines.extend(
            [
                f"## {substrate}",
                f"- Cases: {len(entries)}",
                f"- Projectile bonded in at least one frame: {bonded}/{len(entries)}",
                f"- Closest projectile-surface distance: {min_gap:.3f} A",
                f"- Maximum observed system temperature: {peak_temp:.1f} K",
                f"- Mean final molecule count: {final_molecules:.2f}",
                "",
            ]
        )
    lines.extend(["## Case-level diagnostics", "", "| Surface | Speed (A/fs) | Height (A) | Closest distance (A) | Peak T (K) | Final molecules | Projectile bonded |", "|---|---:|---:|---:|---:|---:|---|"])
    for row in sorted(rows, key=lambda item: (str(item["substrate"]), float(item["speed_A_fs"]), float(item["height_A"]))):
        lines.append(
            f"| {row['substrate']} | {float(row['speed_A_fs']):.3f} | {float(row['height_A']):.1f} | "
            f"{float(row['minimum_projectile_surface_distance_A']):.3f} | {float(row['md_max_temperature_K']):.1f} | "
            f"{int(float(row['final_molecule_count']))} | {'yes' if row['projectile_bonded_ever'] else 'no'} |"
        )
    lines.extend(
        [
            "## Interpretation guardrails",
            "",
            "- A no-charge ReaxFF run can provide dynamics, energies, bond orders, and sticking diagnostics, but not charge transfer.",
            "- Projectile bonding is counted using a final/trajectory bond-order threshold of 0.30.",
            "- The 500 fs window and the global thermostat should be treated as a deposition-impact diagnostic, not as a direct growth-rate measurement.",
        ]
    )
    path.write_text("\n".join(lines) + "\n")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=Path(__file__).resolve().parents[1] / "reaxff/csi_growth_pilot_20260923/07_stability_matrix")
    args = parser.parse_args()
    rows = []
    for run_dir in sorted((args.root / "deposition").glob("*_no_charges")):
        result_dirs = sorted(run_dir.glob("*.results"))
        if not result_dirs:
            continue
        rows.append(extract_run(result_dirs[-1], parse_case(run_dir.name)))
    if not rows:
        raise SystemExit("No completed no-charge RKF results found")
    output = args.root / "reaxff_no_charge_metrics.csv"
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    write_summary(rows, args.root / "reaxff_no_charge_summary.md")
    print(f"Extracted {len(rows)} completed no-charge runs")
    print(f"Metrics: {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
