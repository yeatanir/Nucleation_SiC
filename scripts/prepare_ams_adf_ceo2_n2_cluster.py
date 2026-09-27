#!/usr/bin/env python3
"""Prepare CIF-derived non-periodic AMS/ADF CeO2/N cluster screens.

This is the laptop-feasible replacement for the periodic BAND screen. It cuts
small C-face terrace and step clusters from the supplied 4H-SiC CIF after an
orthogonal cell transform, H-passivates broken Si-C bonds, and freezes the
outer/bottom embedding shell.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import yaml
from ase import Atoms
from ase.build import make_supercell
from ase.io import read, write


SI_C_CUTOFF_A = 2.25
SI_H_A = 1.48
C_H_A = 1.10


@dataclass(frozen=True)
class Fragment:
    name: str
    description: str
    atoms: tuple[tuple[str, float, float, float], ...]
    spin_polarization: int


FRAGMENTS: tuple[Fragment, ...] = (
    Fragment("clean", "bare H-passivated cluster reference", (), 0),
    Fragment("O", "one adsorbed oxygen atom; CeO2 oxygen-activity proxy", (("O", 0.0, 0.0, 1.45),), 0),
    Fragment("N", "one activated nitrogen atom; N2 chemistry proxy, not molecular N2", (("N", 0.0, 0.0, 1.55),), 1),
    Fragment(
        "CeO2",
        "CeO2-like surface fragment",
        (("Ce", 0.0, 0.0, 3.10), ("O", 1.35, 0.0, 1.75), ("O", -1.35, 0.0, 1.75)),
        0,
    ),
    Fragment(
        "CeO2_N",
        "CeO2-like fragment with nearby activated nitrogen",
        (
            ("Ce", 0.0, 0.0, 3.10),
            ("O", 1.35, 0.0, 1.75),
            ("O", -1.35, 0.0, 1.75),
            ("N", 0.0, 2.05, 1.60),
        ),
        1,
    ),
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cif", default="dft/SiC.cif")
    parser.add_argument("--output", default="dft/ams_adf_ceo2_n2_cluster")
    parser.add_argument("--nx", type=int, default=5)
    parser.add_argument("--ny", type=int, default=4)
    parser.add_argument("--nz", type=int, default=2)
    parser.add_argument("--radius-A", type=float, default=4.0)
    parser.add_argument("--depth-A", type=float, default=6.5)
    parser.add_argument("--step-bilayers", type=int, default=2)
    args = parser.parse_args()

    root = Path(args.output)
    root.mkdir(parents=True, exist_ok=True)
    cif_path = Path(args.cif)

    terrace_slab = build_cif_slab(cif_path, args.nx, args.ny, args.nz, stepped=False, step_bilayers=args.step_bilayers)
    step_slab = build_cif_slab(cif_path, args.nx, args.ny, args.nz, stepped=True, step_bilayers=args.step_bilayers)

    jobs: list[dict] = []
    for surface_name, slab, mode in (("terrace", terrace_slab, "terrace"), ("step", step_slab, "step")):
        site = adsorption_site(slab, mode=mode)
        cluster, frozen = cut_passivated_cluster(slab, site, radius_a=args.radius_A, depth_a=args.depth_A)
        write(root / f"{surface_name}_cluster_reference.xyz", cluster)
        for fragment in FRAGMENTS:
            job_name = f"{surface_name}_{fragment.name}"
            job_dir = root / job_name
            job_dir.mkdir(parents=True, exist_ok=True)
            structure, frozen_indices = add_fragment(cluster, frozen, site, fragment)
            write(job_dir / "structure.xyz", structure)
            write_job_run(job_dir / "job.run", job_name, structure, frozen_indices, fragment.spin_polarization)
            metadata = {
                "job_name": job_name,
                "surface": surface_name,
                "fragment": fragment.name,
                "description": fragment.description,
                "atoms": len(structure),
                "frozen_atoms": len(frozen_indices),
                "source_cif": str(cif_path),
                "orthogonal_transform": "A=a1, B=a1+2*a2, C=c; determinant=2",
                "model": "finite H-passivated cluster cut from C-face 4H-SiC",
                "screening_level": "AMS ADF PBE/DZP/ZORA scalar, constrained GeometryOptimization",
                "primary_metric": "step_preference_eV from matched terrace/step clusters",
            }
            (job_dir / "metadata.yaml").write_text(yaml.safe_dump(metadata, sort_keys=False), encoding="utf-8")
            jobs.append(metadata | {"path": str(job_dir)})

    write_campaign_files(root, jobs)
    print(f"Wrote {len(jobs)} AMS/ADF cluster jobs to {root}")


def orthogonal_4h_from_cif(cif_path: Path) -> Atoms:
    atoms = read(cif_path)
    transform = np.array([[1, 0, 0], [1, 2, 0], [0, 0, 1]])
    orthogonal = make_supercell(atoms, transform, wrap=True)
    orthogonal.wrap()
    return orthogonal


def build_cif_slab(cif_path: Path, nx: int, ny: int, nz: int, *, stepped: bool, step_bilayers: int) -> Atoms:
    slab = orthogonal_4h_from_cif(cif_path).repeat((nx, ny, nz))
    slab.pbc = (True, True, False)
    cell = slab.cell.array.copy()
    positions = slab.get_positions()
    positions[:, 2] = cell[2, 2] - positions[:, 2]
    slab.set_positions(positions)
    slab.wrap()
    if stepped:
        slab = remove_top_bilayers_from_right_half(slab, step_bilayers)
    positions = slab.get_positions()
    positions[:, 2] -= positions[:, 2].min()
    slab.set_positions(positions)
    return slab


def remove_top_bilayers_from_right_half(slab: Atoms, step_bilayers: int) -> Atoms:
    positions = slab.get_positions()
    z_levels = sorted(clustered_levels(positions[:, 2], tol=0.08), reverse=True)
    top_plane_cut = z_levels[min(len(z_levels) - 1, step_bilayers * 2 - 1)] - 0.08
    x_cut = 0.5 * slab.cell[0, 0]
    keep = ~((positions[:, 0] > x_cut) & (positions[:, 2] >= top_plane_cut))
    return slab[keep]


def clustered_levels(values: np.ndarray, tol: float) -> list[float]:
    levels: list[list[float]] = []
    for value in sorted(float(v) for v in values):
        if not levels or abs(value - np.mean(levels[-1])) > tol:
            levels.append([value])
        else:
            levels[-1].append(value)
    return [float(np.mean(level)) for level in levels]


def adsorption_site(slab: Atoms, *, mode: str) -> np.ndarray:
    positions = slab.get_positions()
    if mode == "terrace":
        xy = np.array([0.5 * slab.cell[0, 0], 0.5 * slab.cell[1, 1]])
        window = (
            (abs(positions[:, 0] - xy[0]) < 3.0)
            & (abs(positions[:, 1] - xy[1]) < 3.0)
            & (positions[:, 2] > np.quantile(positions[:, 2], 0.75))
        )
        candidates = positions[window] if np.any(window) else positions
        return candidates[int(np.argmax(candidates[:, 2]))].copy()
    if mode == "step":
        x_cut = 0.5 * slab.cell[0, 0]
        window = (
            (abs(positions[:, 0] - x_cut) < 2.5)
            & (positions[:, 2] > np.quantile(positions[:, 2], 0.60))
        )
        candidates = positions[window] if np.any(window) else positions
        site = candidates[int(np.argmax(candidates[:, 2]))].copy()
        site[1] = 0.5 * slab.cell[1, 1]
        return site
    raise ValueError(f"unknown mode {mode}")


def cut_passivated_cluster(slab: Atoms, site: np.ndarray, *, radius_a: float, depth_a: float) -> tuple[Atoms, list[int]]:
    positions = slab.get_positions()
    radial = np.linalg.norm(positions[:, :2] - site[:2], axis=1)
    z_min = site[2] - depth_a
    selected = (radial <= radius_a) & (positions[:, 2] >= z_min) & (positions[:, 2] <= site[2] + 0.2)
    base_indices = np.where(selected)[0]
    base = slab[base_indices]
    index_map = {int(old): i for i, old in enumerate(base_indices)}
    frozen = set()
    base_pos = base.get_positions()
    center_xy = site[:2]
    for i, pos in enumerate(base_pos):
        if np.linalg.norm(pos[:2] - center_xy) > radius_a - 1.5 or pos[2] < z_min + 1.7:
            frozen.add(i)

    passivants: list[tuple[str, np.ndarray]] = []
    all_pos = slab.get_positions()
    symbols = slab.get_chemical_symbols()
    for old_i in base_indices:
        sym_i = symbols[int(old_i)]
        if sym_i not in {"Si", "C"}:
            continue
        missing_neighbors = nearest_opposite_neighbors(slab, int(old_i), base_indices)
        for old_j in missing_neighbors:
            direction = all_pos[int(old_j)] - all_pos[int(old_i)]
            norm = np.linalg.norm(direction)
            if norm <= 1.0e-8:
                continue
            bond_length = SI_H_A if sym_i == "Si" else C_H_A
            passivants.append(("H", all_pos[int(old_i)] + bond_length * direction / norm))

    cluster = base.copy()
    for symbol, pos in passivants:
        cluster += Atoms(symbols=[symbol], positions=[pos])
        frozen.add(len(cluster) - 1)

    cluster.center(vacuum=6.0)
    cluster.pbc = (False, False, False)
    return cluster, sorted(frozen)


def nearest_opposite_neighbors(slab: Atoms, atom_index: int, selected_indices: np.ndarray) -> list[int]:
    positions = slab.get_positions()
    symbols = slab.get_chemical_symbols()
    sym = symbols[atom_index]
    opposite = "C" if sym == "Si" else "Si"
    selected = {int(i) for i in selected_indices}
    distances = np.linalg.norm(positions - positions[atom_index], axis=1)
    neighbors = [
        i
        for i, (distance, symbol) in enumerate(zip(distances, symbols, strict=True))
        if i != atom_index and symbol == opposite and distance < SI_C_CUTOFF_A
    ]
    return [i for i in neighbors if i not in selected]


def add_fragment(
    cluster: Atoms, frozen: list[int], site_in_slab_frame: np.ndarray, fragment: Fragment
) -> tuple[Atoms, list[int]]:
    atoms = cluster.copy()
    # After centering, choose the top non-H atom nearest the original xy site as
    # the local adsorption anchor.
    positions = atoms.get_positions()
    symbols = atoms.get_chemical_symbols()
    heavy = np.array([symbol != "H" for symbol in symbols])
    top_z = np.max(positions[heavy, 2])
    top_heavy = heavy & (positions[:, 2] > top_z - 1.0)
    candidates = np.where(top_heavy)[0]
    anchor_idx = int(candidates[np.argmin(np.linalg.norm(positions[candidates, :2] - positions[candidates, :2].mean(axis=0), axis=1))])
    anchor = positions[anchor_idx].copy()
    for symbol, dx, dy, dz in fragment.atoms:
        atoms += Atoms(symbols=[symbol], positions=[anchor + np.array([dx, dy, dz])])
    return atoms, list(frozen)


def write_job_run(path: Path, job_name: str, atoms: Atoms, frozen_indices: list[int], spin_polarization: int) -> None:
    system = ams_system_block(atoms)
    constraints = constraints_block(atoms, frozen_indices)
    spin_block = f"  SpinPolarization {spin_polarization}\n  Unrestricted Yes\n" if spin_polarization else ""
    text = f"""#!/usr/bin/env bash
set -euo pipefail

AMSHOME="${{AMSHOME:-/Applications/AMS2026.105.app/Contents/Resources/amshome}}"
AMSBIN="${{AMSBIN:-$AMSHOME/bin}}"
AMSRESOURCES="${{AMSRESOURCES:-$AMSHOME/atomicdata}}"
SCM_TMPDIR="${{SCM_TMPDIR:-/private/tmp}}"
export AMSHOME AMSBIN AMSRESOURCES SCM_TMPDIR

AMS_JOBNAME={job_name} "$AMSBIN/ams" --delete-old-results <<'eor' > {job_name}.log 2>&1
Task GeometryOptimization

GeometryOptimization
  MaxIterations 250
  Convergence
    Gradients 3.0e-2
  End
End

{system}

{constraints}

Engine ADF
  Title {job_name} rough CeO2/N 4H-SiC C-face cluster screen
  Basis
    Type DZP
    Core Small
  End
  XC
    GGA PBE
  End
  Relativity
    Level Scalar
    Formalism ZORA
  End
{spin_block}  BeckeGrid
    Quality Normal
  End
  SCF
    Iterations 300
    Mixing 0.05
  End
  Symmetry NOSYM
EndEngine
eor
"""
    path.write_text(text, encoding="utf-8")
    path.chmod(0o755)


def ams_system_block(atoms: Atoms) -> str:
    lines = ["System", "  Atoms"]
    for symbol, (x, y, z) in zip(atoms.get_chemical_symbols(), atoms.get_positions(), strict=True):
        lines.append(f"    {symbol:2s} {x:14.8f} {y:14.8f} {z:14.8f}")
    lines.extend(["  End", "  Charge 0", "End"])
    return "\n".join(lines)


def constraints_block(atoms: Atoms, frozen_indices: list[int]) -> str:
    lines = ["Constraints"]
    positions = atoms.get_positions()
    for idx in frozen_indices:
        one_based = idx + 1
        x, y, z = positions[idx]
        lines.append(f"  Coordinate {one_based} x {x:.8f}")
        lines.append(f"  Coordinate {one_based} y {y:.8f}")
        lines.append(f"  Coordinate {one_based} z {z:.8f}")
    lines.append("End")
    return "\n".join(lines)


def write_campaign_files(root: Path, jobs: list[dict]) -> None:
    (root / "jobs.yaml").write_text(yaml.safe_dump({"jobs": jobs}, sort_keys=False), encoding="utf-8")
    priority = ["terrace_clean", "step_clean", "terrace_O", "step_O", "terrace_CeO2", "step_CeO2"]
    write_runner(root / "run_priority_local.sh", priority)
    write_runner(root / "run_serial_local.sh", [job["job_name"] for job in jobs])
    readme = """# AMS/ADF CeO2/N Cluster Static Screen

This replaces the periodic BAND campaign for local rough data.

Structure source:

- `../SiC.cif`, supplied from Materials Project/exported CIF.
- Orthogonal bulk transform used before cutting clusters: `A=a1`, `B=a1+2*a2`, `C=c`.
- The generated clusters expose C-face local motifs and are H-passivated at cut bonds.

Model:

- finite, non-periodic ADF clusters;
- frozen outer/bottom embedding shell plus H caps;
- PBE/DZP/ZORA scalar;
- constrained geometry optimization;
- intended for motif ranking only.

Recommended first local batch:

```bash
cd dft/ams_adf_ceo2_n2_cluster
bash run_priority_local.sh
python ../../scripts/analyze_ams_band_ceo2_n2_static.py --campaign .
```

Primary metric:

```text
step_preference_eV =
(E_step+frag - E_step_clean) - (E_terrace+frag - E_terrace_clean)
```

Negative means the fragment is more stable on the step cluster than on the terrace cluster.

Caveats:

- This is not a converged step free energy.
- The `N` fragment is an activated-N proxy, not N2 dissociation.
- Use these jobs only to decide whether CeO2-related species prefer steps strongly enough to justify better calculations.
"""
    (root / "README.md").write_text(readme, encoding="utf-8")


def write_runner(path: Path, jobs: list[str]) -> None:
    lines = [
        "#!/usr/bin/env bash",
        "set -euo pipefail",
        'ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"',
        'export AMSHOME="${AMSHOME:-/Applications/AMS2026.105.app/Contents/Resources/amshome}"',
        'export AMSBIN="${AMSBIN:-$AMSHOME/bin}"',
        'export AMSRESOURCES="${AMSRESOURCES:-$AMSHOME/atomicdata}"',
        'export SCM_TMPDIR="${SCM_TMPDIR:-/private/tmp}"',
        "",
        "for job in \\",
    ]
    lines.extend([f"  {job} \\" for job in jobs[:-1]])
    lines.append(f"  {jobs[-1]}")
    lines.extend(["do", '  echo "=== $job ==="', '  (cd "$ROOT/$job" && bash job.run)', "done", ""])
    path.write_text("\n".join(lines), encoding="utf-8")
    path.chmod(0o755)


if __name__ == "__main__":
    main()
