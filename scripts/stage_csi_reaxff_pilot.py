#!/usr/bin/env python3
"""Stage C/Si AMS ReaxFF pilot folders without launching simulations."""

from __future__ import annotations

import argparse
import csv
import math
import shutil
from dataclasses import dataclass
from pathlib import Path

import numpy as np


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_FFIELD = Path(
    "/Users/yeatanir/PhD/Continuum_Oxidation/porous_graphite_etching_focus/"
    "Stage_B/growth_test_ffield_20260923/ffield_growth_test"
)
DEFAULT_SOURCE = PROJECT_ROOT / "reaxff/edge_nucleation_geometries/starting_geometries"
DEFAULT_OUTPUT = PROJECT_ROOT / "reaxff/csi_growth_pilot_20260923"

SELECTED_CASES = (
    "terrace_cface_clean",
    "terrace_cface_Si_adatom",
    "terrace_cface_C_adatom",
    "terrace_cface_SiC_dimer",
    "step1bl_cface_clean",
    "step1bl_cface_Si_edge",
    "step1bl_cface_C_edge",
    "step1bl_cface_SiC_edge_dimer",
)

MD_TEMPERATURES_K = (2300, 2500, 2700, 3000)
REMD_TEMPERATURES_K = (2300, 2400, 2500, 2600, 2700, 2850, 3000, 3200)
REMD_CASES = ("terrace_cface_SiC_dimer", "step1bl_cface_SiC_edge_dimer")


@dataclass(frozen=True)
class XyzStructure:
    atoms: tuple[str, ...]
    coords: np.ndarray
    tags: tuple[str, ...]
    lattice: tuple[float, float, float]
    pbc: tuple[bool, bool, bool]


@dataclass(frozen=True)
class BgfCell:
    a: float
    b: float
    c: float
    alpha: float
    beta: float
    gamma: float


def parse_extended_xyz(path: Path) -> XyzStructure:
    lines = path.read_text().splitlines()
    if len(lines) < 2:
        raise ValueError(f"{path} is not a valid XYZ file")
    n_atoms = int(lines[0].strip())
    comment = lines[1]
    lattice = parse_lattice(comment)
    pbc = parse_pbc(comment)
    atoms: list[str] = []
    coords: list[list[float]] = []
    tags: list[str] = []
    for line in lines[2 : 2 + n_atoms]:
        parts = line.split()
        if len(parts) < 4:
            raise ValueError(f"Malformed atom line in {path}: {line}")
        atoms.append(parts[0])
        coords.append([float(parts[1]), float(parts[2]), float(parts[3])])
        tags.append(parts[4] if len(parts) > 4 else "atom")
    if len(atoms) != n_atoms:
        raise ValueError(f"{path} expected {n_atoms} atoms, found {len(atoms)}")
    return XyzStructure(tuple(atoms), np.array(coords, dtype=float), tuple(tags), lattice, pbc)


def parse_lattice(comment: str) -> tuple[float, float, float]:
    key = 'Lattice="'
    start = comment.find(key)
    if start < 0:
        return (math.nan, math.nan, math.nan)
    start += len(key)
    end = comment.find('"', start)
    values = [float(x) for x in comment[start:end].split()]
    if len(values) != 9:
        raise ValueError("Expected 9 Lattice values in extended XYZ")
    return (values[0], values[4], values[8])


def parse_pbc(comment: str) -> tuple[bool, bool, bool]:
    key = 'pbc="'
    start = comment.find(key)
    if start < 0:
        return (False, False, False)
    start += len(key)
    end = comment.find('"', start)
    values = comment[start:end].split()
    return tuple(v.upper().startswith("T") for v in values)  # type: ignore[return-value]


def parse_bgf_cell(path: Path) -> BgfCell:
    for line in path.read_text().splitlines():
        if line.startswith("CRYSTX"):
            parts = line.split()
            if len(parts) < 7:
                raise ValueError(f"Malformed CRYSTX in {path}")
            return BgfCell(*(float(x) for x in parts[1:7]))
    raise ValueError(f"No CRYSTX line in {path}")


def minimum_distance(coords: np.ndarray, lattice: tuple[float, float, float]) -> float:
    try:
        from scipy.spatial import cKDTree

        tree = cKDTree(coords, boxsize=lattice)
        distances, _ = tree.query(coords, k=2)
        return float(np.min(distances[:, 1]))
    except Exception:
        min_dist = float("inf")
        for i in range(len(coords)):
            delta = coords[i + 1 :] - coords[i]
            for axis, length in enumerate(lattice):
                delta[:, axis] -= length * np.round(delta[:, axis] / length)
            dist = np.sqrt(np.sum(delta * delta, axis=1))
            if len(dist):
                min_dist = min(min_dist, float(np.min(dist)))
        return min_dist


def bottom_frozen_atoms(coords: np.ndarray, cutoff_a: float = 6.5) -> list[int]:
    z_min = float(np.min(coords[:, 2]))
    frozen = np.where(coords[:, 2] <= z_min + cutoff_a)[0]
    return [int(i) + 1 for i in frozen]


def load_manifest(path: Path) -> dict[str, dict[str, str]]:
    with path.open(newline="") as handle:
        return {row["case"]: row for row in csv.DictReader(handle)}


def write_xyz(path: Path, structure: XyzStructure) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    ax, by, cz = structure.lattice
    with path.open("w") as handle:
        handle.write(f"{len(structure.atoms)}\n")
        handle.write(
            f'Lattice="{ax:.8f} 0.00000000 0.00000000 '
            f'0.00000000 {by:.8f} 0.00000000 '
            f'0.00000000 0.00000000 {cz:.8f}" '
            'Properties=species:S:1:pos:R:3 pbc="T T T"\n'
        )
        for atom, xyz in zip(structure.atoms, structure.coords):
            handle.write(f"{atom} {xyz[0]:.8f} {xyz[1]:.8f} {xyz[2]:.8f}\n")


def compact_atom_list(atom_ids: list[int]) -> str:
    if not atom_ids:
        return ""
    ids = sorted(set(atom_ids))
    ranges: list[str] = []
    start = previous = ids[0]
    for atom_id in ids[1:]:
        if atom_id == previous + 1:
            previous = atom_id
            continue
        ranges.append(f"{start}:{previous}" if start != previous else str(start))
        start = previous = atom_id
    ranges.append(f"{start}:{previous}" if start != previous else str(start))
    return " ".join(ranges)


def min_script(
    case: str,
    forcefield_rel: str,
    frozen: list[int],
    atoms: tuple[str, ...],
    coords: np.ndarray,
    lattice: tuple[float, float, float],
    charge_mode: str = "eem",
) -> str:
    constraints = compact_atom_list(frozen)
    ax, by, cz = lattice
    atom_lines = "\n".join(
        f"    {element:<2s} {xyz[0]: .8f} {xyz[1]: .8f} {xyz[2]: .8f}"
        for element, xyz in zip(atoms, coords)
    )
    if charge_mode == "no_charges":
        properties_block = "  BondOrders Yes"
        charge_block = "  Charges\n    Solver None\n  End"
    elif charge_mode == "eem":
        properties_block = "  BondOrders Yes\n  Charges Yes"
        charge_block = "  Charges\n    Converge\n      Charge 1.0e-6\n    End\n  End"
    else:
        raise ValueError(f"unsupported minimization charge mode: {charge_mode}")
    return f"""#!/bin/bash
set -euo pipefail
export NSCM="${{NSCM:-1}}"
export OMP_NUM_THREADS="${{OMP_NUM_THREADS:-1}}"
export SCM_THREADS="${{SCM_THREADS:-1}}"
export AMSHOME="${{AMSHOME:-/Applications/AMS2026.105.app/Contents/Resources/amshome}}"
export AMSBIN="${{AMSBIN:-$AMSHOME/bin}}"
export AMSRESOURCES="${{AMSRESOURCES:-$AMSHOME/atomicdata}}"
export SCM_TMPDIR="${{SCM_TMPDIR:-/private/tmp}}"
export AMS_JOBNAME={case}_min
"$AMSBIN/ams" --delete-old-results <<'EOF' > min.log 2>&1
Task GeometryOptimization
UseSymmetry False

System
  Atoms
{atom_lines}
  End
  Lattice
    {ax:.8f} 0.00000000 0.00000000
    0.00000000 {by:.8f} 0.00000000
    0.00000000 0.00000000 {cz:.8f}
  End
End

Constraints
  AtomList {constraints}
End

GeometryOptimization
  Method FIRE
  CoordinateType Cartesian
  Convergence
    Quality Basic
  End
  MaxIterations 1000
End

Properties
{properties_block}
End

Engine ReaxFF
  ForceField {forcefield_rel}
  TaperBO Yes
{charge_block}
EndEngine
EOF
"""


def md_script(case: str, forcefield_rel: str, temperature: int, seed: int, frozen: list[int]) -> str:
    constraints = compact_atom_list(frozen)
    return f"""#!/bin/bash
set -euo pipefail
export NSCM="${{NSCM:-1}}"
export OMP_NUM_THREADS="${{OMP_NUM_THREADS:-1}}"
export SCM_THREADS="${{SCM_THREADS:-1}}"
export AMSHOME="${{AMSHOME:-/Applications/AMS2026.105.app/Contents/Resources/amshome}}"
export AMSBIN="${{AMSBIN:-$AMSHOME/bin}}"
export AMSRESOURCES="${{AMSRESOURCES:-$AMSHOME/atomicdata}}"
export SCM_TMPDIR="${{SCM_TMPDIR:-/private/tmp}}"
export AMS_JOBNAME={case}_{temperature}K_seed{seed}
"$AMSBIN/ams" --delete-old-results <<'EOF' > md.log 2>&1
Task MolecularDynamics
UseSymmetry False

System
  GeometryFile ../../../02_minimization/{case}/{case}_min.results/ams.rkf
End

Constraints
  AtomList {constraints}
End

MolecularDynamics
  NSteps 100000
  TimeStep 0.1
  InitialVelocities
    Type Random
    Temperature {temperature}
    RandomSeed {seed}
  End
  Thermostat
    Type Berendsen
    Temperature {temperature}
    Tau 100
  End
  Trajectory
    SamplingFreq 1000
    WriteBonds Yes
    WriteMolecules Yes
  End
End

Properties
  BondOrders Yes
  Charges Yes
End

Engine ReaxFF
  ForceField {forcefield_rel}
  TaperBO Yes
  Charges
    Converge
      Charge 1.0e-6
    End
  End
EndEngine
EOF
"""


def remd_readme(case: str) -> str:
    temps = ", ".join(str(t) for t in REMD_TEMPERATURES_K)
    return f"""# REMD staging for {case}

Use this only after the minimization and short MD sanity checks pass.

Replica temperatures: {temps} K

Target settings:

- timestep: 0.1 fs
- thermostat: Berendsen
- thermostat tau: 100 fs
- first-pass length: 50 ps per replica
- exchange interval target: 0.5-1 ps

AMS-native REMD support should be checked before launching. If unavailable, use
checkpoint-swap orchestration around independent AMS MD replicas.
"""


def write_executable(path: Path, text: str) -> None:
    path.write_text(text)
    path.chmod(0o755)


def relative_forcefield_from(path: Path, root: Path) -> str:
    return str(Path(path).resolve().relative_to(root.resolve())) if Path(path).resolve().is_relative_to(root.resolve()) else str(path)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--ffield", type=Path, default=DEFAULT_FFIELD)
    parser.add_argument("--force", action="store_true", help="Overwrite generated staging files.")
    args = parser.parse_args()

    manifest = load_manifest(args.source / "manifest.csv")
    output = args.output
    inputs = output / "00_inputs"
    min_root = output / "02_minimization"
    md_root = output / "03_md"
    remd_root = output / "04_remd"
    analysis = output / "05_analysis"
    for directory in (inputs, min_root, md_root, remd_root, analysis):
        directory.mkdir(parents=True, exist_ok=True)

    staged_ffield = inputs / "ffield_growth_test"
    shutil.copy2(args.ffield, staged_ffield)

    selected_rows: list[dict[str, object]] = []
    audit_rows: list[dict[str, object]] = []
    for case in SELECTED_CASES:
        row = manifest[case]
        source_case = PROJECT_ROOT / row["bgf"]
        source_xyz = source_case.with_name("structure.xyz")
        source_meta = source_case.with_name("metadata.yaml")
        case_input = inputs / case
        case_input.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source_case, case_input / "geo.bgf")
        shutil.copy2(source_meta, case_input / "metadata.yaml")

        structure = parse_extended_xyz(source_xyz)
        bgf_cell = parse_bgf_cell(source_case)
        normalized = XyzStructure(
            structure.atoms,
            structure.coords,
            tuple("atom" for _ in structure.atoms),
            (bgf_cell.a, bgf_cell.b, bgf_cell.c),
            (True, True, True),
        )
        write_xyz(case_input / "structure.xyz", normalized)
        elements = sorted(set(structure.atoms))
        element_counts = {el: structure.atoms.count(el) for el in elements}
        min_dist = minimum_distance(structure.coords, structure.lattice)
        frozen = bottom_frozen_atoms(structure.coords)
        orthogonal = all(abs(x - 90.0) < 1.0e-6 for x in (bgf_cell.alpha, bgf_cell.beta, bgf_cell.gamma))
        cell_match = (
            abs(structure.lattice[0] - bgf_cell.a) < 1e-4
            and abs(structure.lattice[1] - bgf_cell.b) < 1e-4
            and abs(structure.lattice[2] - bgf_cell.c) < 1e-4
        )
        si_c_only = set(elements) <= {"Si", "C"}
        pbc_ok = all(structure.pbc)
        pass_flag = orthogonal and cell_match and si_c_only and pbc_ok and min_dist > 0.70

        selected_rows.append(row)
        audit_rows.append(
            {
                "case": case,
                "atom_count": len(structure.atoms),
                "elements": ";".join(f"{k}:{v}" for k, v in element_counts.items()),
                "xyz_cell_a": structure.lattice[0],
                "xyz_cell_b": structure.lattice[1],
                "xyz_cell_c": structure.lattice[2],
                "bgf_cell_a": bgf_cell.a,
                "bgf_cell_b": bgf_cell.b,
                "bgf_cell_c": bgf_cell.c,
                "alpha": bgf_cell.alpha,
                "beta": bgf_cell.beta,
                "gamma": bgf_cell.gamma,
                "pbc": " ".join("T" if x else "F" for x in structure.pbc),
                "min_distance_A": min_dist,
                "adsorbate_atom_count": sum(1 for tag in structure.tags if tag == "adsorbate"),
                "bottom_frozen_atom_count": len(frozen),
                "pass": pass_flag,
            }
        )

        case_min = min_root / case
        case_min.mkdir(parents=True, exist_ok=True)
        shutil.copy2(case_input / "geo.bgf", case_min / "geo.bgf")
        write_xyz(case_min / "input.xyz", normalized)
        shutil.copy2(case_input / "metadata.yaml", case_min / "metadata.yaml")
        min_ff = Path("../../00_inputs/ffield_growth_test")
        write_executable(
            case_min / "run_min.sh",
            min_script(
                case,
                str(min_ff),
                frozen,
                normalized.atoms,
                normalized.coords,
                normalized.lattice,
            ),
        )

        seeds = (1,) if "clean" in case else (1, 2, 3)
        for temperature in MD_TEMPERATURES_K:
            for seed in seeds:
                run_dir = md_root / case / f"{temperature}K" / f"seed_{seed}"
                run_dir.mkdir(parents=True, exist_ok=True)
                md_ff = Path("../../../../../00_inputs/ffield_growth_test")
                write_executable(run_dir / "run_md.sh", md_script(case, str(md_ff), temperature, seed, frozen))

    with (inputs / "selected_cases.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(selected_rows[0]))
        writer.writeheader()
        writer.writerows(selected_rows)
    with (inputs / "structure_audit.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(audit_rows[0]))
        writer.writeheader()
        writer.writerows(audit_rows)

    for case in REMD_CASES:
        case_dir = remd_root / case
        case_dir.mkdir(parents=True, exist_ok=True)
        (case_dir / "README.md").write_text(remd_readme(case))

    write_executable(
        output / "run_min_all.sh",
        "#!/bin/bash\nset -euo pipefail\n"
        + "\n".join(f"(cd 02_minimization/{case} && bash run_min.sh)" for case in SELECTED_CASES)
        + "\n",
    )
    write_executable(
        output / "run_md_sanity_all.sh",
        "#!/bin/bash\nset -euo pipefail\n"
        + "\n".join(
            f"(cd 03_md/{case}/{temperature}K/seed_{seed} && bash run_md.sh)"
            for case in SELECTED_CASES
            for temperature in MD_TEMPERATURES_K
            for seed in ((1,) if "clean" in case else (1, 2, 3))
        )
        + "\n",
    )
    (output / "README.md").write_text(
        "# C/Si AMS ReaxFF Growth Pilot\n\n"
        "Generated staging folder. This folder contains inputs and scripts only; "
        "the staging script does not launch AMS.\n\n"
        "Order:\n\n"
        "1. Inspect `00_inputs/structure_audit.csv`.\n"
        "2. Run `bash run_min_all.sh`.\n"
        "3. Confirm minimized structures and logs.\n"
        "4. Run `bash run_md_sanity_all.sh` only after minimization succeeds.\n"
    )

    print(f"Staged {len(SELECTED_CASES)} cases in {output}")
    print(f"Audit: {inputs / 'structure_audit.csv'}")
    print(f"Minimization launcher: {output / 'run_min_all.sh'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
