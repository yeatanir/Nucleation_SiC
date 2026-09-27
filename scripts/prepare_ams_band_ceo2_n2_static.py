#!/usr/bin/env python3
"""Prepare rough AMS BAND static adsorption screens for CeO2/N on 4H-SiC C-face.

The generated structures are intentionally screening geometries, not final
publication-grade vicinal slabs. They are meant to answer the first question:
does Ce/O/N prefer steps over terraces strongly enough to justify expensive NEB
and higher-level calculations?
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


ANG = 1.0


@dataclass(frozen=True)
class Fragment:
    name: str
    description: str
    atoms: tuple[tuple[str, float, float, float], ...]
    spin_polarization: int


FRAGMENTS: tuple[Fragment, ...] = (
    Fragment("clean", "bare relaxed slab reference", (), 0),
    Fragment("O", "one adsorbed oxygen atom; CeO2 oxygen-activity proxy", (("O", 0.0, 0.0, 1.45),), 0),
    Fragment("N", "one adsorbed/activated nitrogen atom; N2 chemistry proxy, not molecular N2", (("N", 0.0, 0.0, 1.55),), 1),
    Fragment(
        "CeO",
        "CeO fragment on surface; reduced ceria/oxygen-scavenging proxy",
        (("O", 0.0, 0.0, 1.45), ("Ce", 0.0, 0.0, 3.35)),
        1,
    ),
    Fragment(
        "CeO2",
        "CeO2-like fragment near surface",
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
    parser.add_argument("--output", default="dft/ams_band_ceo2_n2_static")
    parser.add_argument("--cif", default="dft/SiC.cif")
    parser.add_argument("--nx", type=int, default=3)
    parser.add_argument("--ny", type=int, default=2)
    parser.add_argument("--nz", type=int, default=2)
    parser.add_argument("--step-bilayers", type=int, default=2)
    parser.add_argument("--vacuum-A", type=float, default=18.0)
    args = parser.parse_args()

    output = Path(args.output)
    output.mkdir(parents=True, exist_ok=True)
    jobs: list[dict] = []

    cif_path = Path(args.cif)
    orthogonal_bulk = orthogonal_4h_from_cif(cif_path)
    write(output / "orthogonal_4h_sic_bulk.xyz", orthogonal_bulk)
    terrace = build_4h_cface_slab(cif_path, args.nx, args.ny, args.nz, args.vacuum_A, stepped=False)
    step = build_4h_cface_slab(
        cif_path,
        args.nx,
        args.ny,
        args.nz,
        args.vacuum_A,
        stepped=True,
        step_bilayers=args.step_bilayers,
    )

    for surface_name, slab, site in (
        ("terrace", terrace, adsorption_site(terrace, mode="terrace")),
        ("step", step, adsorption_site(step, mode="step")),
    ):
        for fragment in FRAGMENTS:
            job_name = f"{surface_name}_{fragment.name}"
            job_dir = output / job_name
            job_dir.mkdir(parents=True, exist_ok=True)
            structure = add_fragment(slab, site, fragment)
            write(job_dir / "structure.xyz", structure)
            write_job_run(job_dir / "job.run", job_name, structure, fragment.spin_polarization)
            metadata = {
                "job_name": job_name,
                "surface": surface_name,
                "fragment": fragment.name,
                "description": fragment.description,
                "atoms": len(structure),
                "source_cif": str(cif_path),
                "orthogonal_transform": "A=a1, B=a1+2*a2, C=c; determinant=2",
                "top_surface": "C-face after z inversion of supplied CIF",
                "screening_level": "AMS BAND PBE/DZP/ZORA scalar, GeometryOptimization",
                "interpretation": "Use relative terrace-vs-step preferences and relaxed motifs only; not final barriers.",
            }
            (job_dir / "metadata.yaml").write_text(yaml.safe_dump(metadata, sort_keys=False), encoding="utf-8")
            jobs.append(metadata | {"path": str(job_dir)})

    write_campaign_files(output, jobs)
    print(f"Wrote {len(jobs)} AMS BAND static-screen jobs to {output}")


def orthogonal_4h_from_cif(cif_path: Path) -> Atoms:
    """Return a doubled orthogonal 4H-SiC cell from the supplied hexagonal CIF."""

    atoms = read(cif_path)
    # New lattice vectors are A=a1, B=a1+2*a2, C=c. For the supplied hexagonal
    # cell this gives angles 90/90/90 and doubles the basal area.
    transform = np.array([[1, 0, 0], [1, 2, 0], [0, 0, 1]])
    orthogonal = make_supercell(atoms, transform, wrap=True)
    orthogonal.wrap()
    return orthogonal


def build_4h_cface_slab(
    cif_path: Path,
    nx: int,
    ny: int,
    nz: int,
    vacuum_a: float,
    *,
    stepped: bool,
    step_bilayers: int = 2,
) -> Atoms:
    slab = orthogonal_4h_from_cif(cif_path).repeat((nx, ny, nz))
    slab.pbc = (True, True, False)
    cell = slab.cell.array.copy()

    # The supplied CIF has the +c side Si-terminated. Invert z so the top
    # exposed surface used for adsorption is C-terminated.
    positions = slab.get_positions()
    positions[:, 2] = cell[2, 2] - positions[:, 2]
    slab.set_positions(positions)
    slab.wrap()

    if stepped:
        slab = remove_top_bilayers_from_right_half(slab, step_bilayers)
        cell = slab.cell.array.copy()

    positions = slab.get_positions()
    positions[:, 2] -= positions[:, 2].min()
    positions[:, 2] += 2.0
    slab.set_positions(positions)
    cell[2, 2] = positions[:, 2].max() + vacuum_a
    slab.set_cell(cell, scale_atoms=False)
    slab.info["screening_note"] = (
        "4H-SiC C-face slab generated from dft/SiC.cif, orthogonalized with A=a1 and B=a1+2*a2."
    )
    assert_orthogonal_cell(slab)
    assert top_surface_symbol(slab) == "C"
    return slab


def remove_top_bilayers_from_right_half(slab: Atoms, step_bilayers: int) -> Atoms:
    if step_bilayers <= 0:
        return slab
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


def top_surface_symbol(slab: Atoms) -> str:
    positions = slab.get_positions()
    return slab.get_chemical_symbols()[int(np.argmax(positions[:, 2]))]


def assert_orthogonal_cell(atoms: Atoms) -> None:
    cell = atoms.cell.array
    dots = [np.dot(cell[0], cell[1]), np.dot(cell[0], cell[2]), np.dot(cell[1], cell[2])]
    if any(abs(dot) > 1.0e-8 for dot in dots):
        raise ValueError(f"non-orthogonal cell generated: dot products {dots}")


def adsorption_site(atoms: Atoms, *, mode: str) -> np.ndarray:
    positions = atoms.get_positions()
    top_z = float(np.max(positions[:, 2]))
    if mode == "terrace":
        xy_target = np.array([0.5 * atoms.cell[0, 0] + 0.25 * atoms.cell[1, 0], 0.5 * atoms.cell[1, 1]])
        return np.array([xy_target[0], xy_target[1], top_z])
    if mode == "step":
        x_cut = 0.5 * atoms.cell[0, 0]
        near_step = np.abs(positions[:, 0] - x_cut) < 2.4
        surface = positions[:, 2] > np.quantile(positions[:, 2], 0.75)
        candidates = positions[near_step & surface]
        if len(candidates) == 0:
            candidates = positions[surface]
        idx = int(np.argmax(candidates[:, 2]))
        site = candidates[idx].copy()
        site[1] = 0.5 * atoms.cell[1, 1]
        return site
    raise ValueError(f"unknown adsorption mode: {mode}")


def add_fragment(slab: Atoms, site: np.ndarray, fragment: Fragment) -> Atoms:
    atoms = slab.copy()
    for symbol, dx, dy, dz in fragment.atoms:
        atoms += Atoms(symbols=[symbol], positions=[site + np.array([dx, dy, dz])])
    return atoms


def write_job_run(path: Path, job_name: str, atoms: Atoms, spin_polarization: int) -> None:
    system = ams_system_block(atoms)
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
  MaxIterations 300
  OptimizeLattice False
  Convergence
    Gradients 2.0e-2
  End
End

{system}

Engine BAND
  Title {job_name} rough CeO2/N 4H-SiC C-face static screen
  NumericalQuality Basic
  KSpace
    Quality Basic
  End
  XC
    GGA PBE
  End
  Basis
    Type DZP
    Core Small
  End
  Relativity
    Level Scalar
    Formalism ZORA
  End
{spin_block}  SCF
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
    lines.extend(["  End", "  Lattice"])
    for vector in atoms.cell.array:
        lines.append(f"    {vector[0]:14.8f} {vector[1]:14.8f} {vector[2]:14.8f}")
    lines.extend(["  End", "End"])
    return "\n".join(lines)


def write_campaign_files(output: Path, jobs: list[dict]) -> None:
    (output / "jobs.yaml").write_text(yaml.safe_dump({"jobs": jobs}, sort_keys=False), encoding="utf-8")
    queue_lines = [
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
    queue_lines.extend([f"  {job['job_name']} \\" for job in jobs[:-1]])
    queue_lines.append(f"  {jobs[-1]['job_name']}")
    queue_lines.extend(
        [
            "do",
            '  echo "=== $job ==="',
            '  (cd "$ROOT/$job" && bash job.run)',
            "done",
            "",
        ]
    )
    (output / "run_serial_local.sh").write_text("\n".join(queue_lines), encoding="utf-8")
    (output / "run_serial_local.sh").chmod(0o755)
    priority_jobs = ["terrace_clean", "step_clean", "terrace_O", "step_O", "terrace_CeO2", "step_CeO2"]
    priority_lines = [
        "#!/usr/bin/env bash",
        "set -euo pipefail",
        'ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"',
        'export AMSHOME="${AMSHOME:-/Applications/AMS2026.105.app/Contents/Resources/amshome}"',
        'export AMSBIN="${AMSBIN:-$AMSHOME/bin}"',
        'export AMSRESOURCES="${AMSRESOURCES:-$AMSHOME/atomicdata}"',
        'export SCM_TMPDIR="${SCM_TMPDIR:-/private/tmp}"',
        "",
        "# Minimum useful subset: clean references, oxygen proxy, and CeO2 proxy.",
        "for job in \\",
    ]
    priority_lines.extend([f"  {job} \\" for job in priority_jobs[:-1]])
    priority_lines.append(f"  {priority_jobs[-1]}")
    priority_lines.extend(
        [
            "do",
            '  echo "=== $job ==="',
            '  (cd "$ROOT/$job" && bash job.run)',
            "done",
            "",
        ]
    )
    (output / "run_priority_local.sh").write_text("\n".join(priority_lines), encoding="utf-8")
    (output / "run_priority_local.sh").chmod(0o755)
    readme = """# AMS BAND CeO2/N Static Adsorption Screen

Purpose: rough local screening for 4H-SiC C-face CeO2/N surface activity.

Structure source:

- `../SiC.cif`, supplied from Materials Project/exported CIF.
- Orthogonalization transform: `A=a1`, `B=a1+2*a2`, `C=c`.
- The supplied CIF has the +c side Si-terminated; generated slabs invert z so the exposed top surface is C-face.

Generated surfaces:

- `terrace_*`: approximate flat C-face reference slab.
- `step_*`: approximate stepped C-face slab made by removing the two top bilayers from half of the orthogonal CIF-derived slab.

Generated fragments:

- `clean`: slab reference.
- `O`: oxygen activity proxy from CeO2.
- `N`: activated nitrogen proxy. This is not molecular N2.
- `CeO`: reduced ceria / oxygen-scavenging proxy.
- `CeO2`: CeO2-like surface fragment.
- `CeO2_N`: CeO2-like surface fragment with nearby activated N.

Run locally, one job at a time:

```bash
cd dft/ams_band_ceo2_n2_static
bash run_serial_local.sh
```

Recommended first local batch:

```bash
cd dft/ams_band_ceo2_n2_static
bash run_priority_local.sh
```

This runs only `clean`, `O`, and `CeO2` for terrace and step. That is the minimum useful readout for whether CeO2-related chemistry prefers steps.

After jobs finish, analyze the first-pass step preference:

```bash
python ../../scripts/analyze_ams_band_ceo2_n2_static.py --campaign .
```

The run scripts default to AMS 2026.105:

```bash
AMSHOME=/Applications/AMS2026.105.app/Contents/Resources/amshome
```

Interpretation:

- Step preference is the main first readout: compare each fragment on `step_*` versus `terrace_*`.
- Do not treat these geometries as final C-face step energies.
- Do not start NEB until these static screens identify the relevant Ce/O/N binding motif.
- PBE/DZP/ZORA/BAND is a rough screening level chosen for local feasibility on the M5 Max.
"""
    (output / "README.md").write_text(readme, encoding="utf-8")


if __name__ == "__main__":
    main()
