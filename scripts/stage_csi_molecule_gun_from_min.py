#!/usr/bin/env python3
"""Stage Si, Si2C, and SiC2 molecule-gun AMS runs from minimized substrates."""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from stage_csi_reaxff_pilot import (
    DEFAULT_OUTPUT,
    bottom_frozen_atoms,
    parse_extended_xyz,
)


SUBSTRATES = ("terrace_cface_clean", "step1bl_cface_C_edge")
PROJECTILES = ("Si", "Si2C", "SiC2")
PROJECTILE_SPEED_A_FS = 0.012
AMU_A2_FS2_TO_EV = 103.6426965268
ATOMIC_MASSES_AMU = {"C": 12.011, "Si": 28.0855}


@dataclass(frozen=True)
class Molecule:
    name: str
    comment: str
    atoms: tuple[tuple[str, float, float, float], ...]


MOLECULES = {
    "Si": Molecule(
        "Si",
        "single Si atom",
        (("Si", 0.0, 0.0, 0.0),),
    ),
    "SiC2": Molecule(
        "SiC2",
        "SiC2 cyclic singlet, ADF/DZP ground state, E=-0.62333629 Ha",
        (
            ("Si", 0.00000009, 0.06019712, 0.0),
            ("C", -0.63559864, 1.80590161, 0.0),
            ("C", 0.63559856, 1.80590127, 0.0),
        ),
    ),
    "Si2C": Molecule(
        "Si2C",
        "Si2C cyclic singlet, ADF/DZP ground state, E=-0.52503984 Ha",
        (
            ("Si", -1.51912284, 0.11394977, 0.0),
            ("Si", 1.51912312, 0.11436319, 0.0),
            ("C", -0.00000027, 0.90268704, 0.0),
        ),
    ),
}


def read_xyz(path: Path) -> tuple[list[str], np.ndarray]:
    lines = path.read_text().splitlines()
    n_atoms = int(lines[0])
    atoms: list[str] = []
    coords: list[list[float]] = []
    for line in lines[2 : 2 + n_atoms]:
        parts = line.split()
        atoms.append(parts[0])
        coords.append([float(parts[1]), float(parts[2]), float(parts[3])])
    return atoms, np.array(coords, dtype=float)


def molecule_mass_amu(molecule: Molecule) -> float:
    return sum(ATOMIC_MASSES_AMU[element] for element, *_ in molecule.atoms)


def projectile_energy_ev(molecule: Molecule, speed_a_fs: float = PROJECTILE_SPEED_A_FS) -> float:
    return 0.5 * molecule_mass_amu(molecule) * speed_a_fs**2 * AMU_A2_FS2_TO_EV


def projectile_block(molecule: Molecule, system_name: str) -> str:
    coords = np.array([[x, y, z] for _, x, y, z in molecule.atoms], dtype=float)
    center = coords.mean(axis=0)
    lines = [f"System {system_name}", "  Atoms"]
    for element, x, y, z in molecule.atoms:
        shifted = np.array([x, y, z], dtype=float) - center
        lines.append(
            f"    {element:<2s} {shifted[0]: .8f} {shifted[1]: .8f} {shifted[2]: .8f} "
            "region=projectile"
        )
    lines.extend(["  End", "End"])
    return "\n".join(lines)


def substrate_system_block(
    *,
    atoms: list[str],
    coords: np.ndarray,
    lattice: tuple[float, float, float],
    sink_atoms: list[int],
) -> str:
    sink_ids = set(sink_atoms)
    ax, by, cz = lattice
    lines = ["System", "  Charge 0.0", "  Atoms"]
    for atom_id, (element, xyz) in enumerate(zip(atoms, coords), start=1):
        region = "base" if atom_id in sink_ids else "growth"
        lines.append(
            f"    {element:<2s} {xyz[0]: .8f} {xyz[1]: .8f} {xyz[2]: .8f} region={region},slab"
        )
    lines.extend(
        [
            "  End",
            "  Lattice",
            f"    {ax:.8f} 0.00000000 0.00000000",
            f"    0.00000000 {by:.8f} 0.00000000",
            f"    0.00000000 0.00000000 {cz:.8f}",
            "  End",
            "End",
        ]
    )
    return "\n".join(lines)


def insertion_site(
    campaign: Path,
    substrate: str,
    initial_height_a: float = 5.0,
    minimization_root: Path | None = None,
) -> tuple[float, float, float]:
    minimization_root = minimization_root or campaign / "02_minimization"
    result_xyz = minimization_root / substrate / f"{substrate}_min.results" / "output.xyz"
    source_xyz = campaign / "00_inputs" / substrate / "structure.xyz"
    geometry_path = result_xyz if result_xyz.exists() else source_xyz
    _, minimized = read_xyz(geometry_path)
    top_z = float(np.max(minimized[:, 2]))
    if substrate == "terrace_cface_clean":
        structure = parse_extended_xyz(source_xyz)
        x = structure.lattice[0] / 2.0
        y = structure.lattice[1] / 2.0
        z = top_z + initial_height_a
    else:
        # Impact the lower bilayer 3-4 atomic spacings away from the edge.
        # The offset is taken from the source geometry and transferred to the
        # relaxed edge position, so it remains stable under small relaxation shifts.
        source = parse_extended_xyz(source_xyz)
        edge = source.coords[-1]
        target_delta = np.array([-1.400000, -5.327259], dtype=float)
        x, y = (np.array([minimized[-1, 0], minimized[-1, 1]]) + target_delta).tolist()
        lateral = np.linalg.norm(minimized[:, :2] - np.array([x, y]), axis=1)
        lower_surface = minimized[(lateral < 2.0) & (minimized[:, 2] < minimized[-1, 2] - 1.0)]
        if len(lower_surface) == 0:
            raise ValueError("Could not identify lower-bilayer surface near step impact site")
        z = float(np.max(lower_surface[:, 2]) + initial_height_a)
    return x, y, z


def gun_script(
    *,
    substrate: str,
    projectile: str,
    system_name: str,
    substrate_system: str,
    coords: tuple[float, float, float],
    forcefield_rel: str,
    temperature: int = 2500,
    speed_a_fs: float = PROJECTILE_SPEED_A_FS,
    min_distance_a: float = 3.0,
    initial_height_a: float = 5.0,
    charge_mode: str = "slab_neutral",
    nsteps: int = 100000,
    equilibration_steps: int = 0,
    sampling_freq: int = 1000,
    rng_seed: tuple[int, ...] | None = None,
) -> str:
    mol_block = projectile_block(MOLECULES[projectile], system_name)
    x, y, z = coords
    if charge_mode == "slab_neutral":
        charge_block = """  Charges
    Solver Direct
    Constraint Region=slab Charge=0.0
    Converge
      Charge 1.0e-6
    End
  End"""
        properties_block = "  Charges Yes\n"
    elif charge_mode == "unconstrained":
        charge_block = """  Charges
    Solver Direct
    Converge
      Charge 1.0e-6
    End
  End"""
        properties_block = "  Charges Yes\n"
    elif charge_mode == "no_charges":
        charge_block = """  Charges
    Solver None
  End"""
        properties_block = ""
    else:
        raise ValueError(f"unsupported charge mode: {charge_mode}")
    seed_block = "" if rng_seed is None else "RNGSeed " + " ".join(str(value) for value in rng_seed) + "\n"
    insertion_step = equilibration_steps + 1
    return f"""#!/bin/bash
set -euo pipefail
export NSCM="${{NSCM:-1}}"
export OMP_NUM_THREADS="${{OMP_NUM_THREADS:-1}}"
export SCM_THREADS="${{SCM_THREADS:-1}}"
export AMSHOME="${{AMSHOME:-/Applications/AMS2026.105.app/Contents/Resources/amshome}}"
export AMSBIN="${{AMSBIN:-$AMSHOME/bin}}"
export AMSRESOURCES="${{AMSRESOURCES:-$AMSHOME/atomicdata}}"
export SCM_TMPDIR="${{SCM_TMPDIR:-/private/tmp}}"
export AMS_JOBNAME={substrate}_{projectile}_gun_{temperature}K_{charge_mode}_{speed_a_fs:.4f}_{initial_height_a:.1f}
"$AMSBIN/ams" --delete-old-results <<'EOF' > gun.log 2>&1
Task MolecularDynamics
UseSymmetry False

{seed_block}

{substrate_system}

{mol_block}

MolecularDynamics
  NSteps {nsteps}
  TimeStep 0.1
  InitialVelocities
    Type Random
    Temperature {temperature}
  End
  Thermostat
    Type Berendsen
    Temperature {temperature}
    Tau 100
  End
  AddMolecules
    System {system_name}
    StartStep {insertion_step}
    StopStep {insertion_step}
    Frequency 1
    Coords {x:.8f} {y:.8f} {z:.8f}
    VelocityDirection 0.0 0.0 -1.0
    Velocity {speed_a_fs:.6f}
    MinDistance {min_distance_a:.3f}
    NumAttempts 1
    Rotate Yes
  End
  Preserve
    Momentum No
    AngularMomentum No
  End
  Trajectory
    SamplingFreq {sampling_freq}
    WriteBonds Yes
    WriteMolecules Yes
  End
End

Properties
  BondOrders Yes
{properties_block}End

Engine ReaxFF
  ForceField {forcefield_rel}
  TaperBO Yes
{charge_block}
EndEngine
EOF
"""


def write_xyz_molecule(path: Path, molecule: Molecule) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    coords = np.array([[x, y, z] for _, x, y, z in molecule.atoms], dtype=float)
    center = coords.mean(axis=0)
    with path.open("w") as handle:
        handle.write(f"{len(molecule.atoms)}\n")
        handle.write(f"{molecule.comment}\n")
        for element, x, y, z in molecule.atoms:
            shifted = np.array([x, y, z], dtype=float) - center
            handle.write(f"{element} {shifted[0]:.8f} {shifted[1]:.8f} {shifted[2]:.8f}\n")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--temperature", type=int, default=2500)
    parser.add_argument("--speed", type=float, default=PROJECTILE_SPEED_A_FS)
    parser.add_argument("--height", type=float, default=5.0)
    parser.add_argument("--min-distance", type=float, default=3.0)
    parser.add_argument("--charge-mode", choices=("slab_neutral", "unconstrained"), default="slab_neutral")
    parser.add_argument("--nsteps", type=int, default=100000)
    args = parser.parse_args()

    campaign = args.campaign
    gun_root = campaign / "06_molecule_gun"
    projectile_root = campaign / "00_inputs" / "projectiles"
    gun_root.mkdir(parents=True, exist_ok=True)
    projectile_root.mkdir(parents=True, exist_ok=True)

    for molecule in MOLECULES.values():
        write_xyz_molecule(projectile_root / f"{molecule.name}.xyz", molecule)

    rows: list[dict[str, object]] = []
    for substrate in SUBSTRATES:
        source_xyz = campaign / "00_inputs" / substrate / "structure.xyz"
        structure = parse_extended_xyz(source_xyz)
        result_xyz = campaign / "02_minimization" / substrate / f"{substrate}_min.results" / "output.xyz"
        minimized_atoms, minimized_coords = read_xyz(result_xyz)
        sink_atoms = bottom_frozen_atoms(minimized_coords)
        substrate_system = substrate_system_block(
            atoms=minimized_atoms,
            coords=minimized_coords,
            lattice=structure.lattice,
            sink_atoms=sink_atoms,
        )
        coords = insertion_site(campaign, substrate, args.height)
        for projectile in PROJECTILES:
            run_dir = gun_root / substrate / projectile / f"{args.temperature}K"
            run_dir.mkdir(parents=True, exist_ok=True)
            system_name = f"{projectile}Projectile"
            projectile_molecule = MOLECULES[projectile]
            script = gun_script(
                substrate=substrate,
                projectile=projectile,
                system_name=system_name,
                substrate_system=substrate_system,
                coords=coords,
                forcefield_rel="../../../../00_inputs/ffield_growth_test",
                temperature=args.temperature,
                speed_a_fs=args.speed,
                min_distance_a=args.min_distance,
                initial_height_a=args.height,
                charge_mode=args.charge_mode,
                nsteps=args.nsteps,
            )
            run_path = run_dir / "run_gun.sh"
            run_path.write_text(script)
            run_path.chmod(0o755)
            rows.append(
                {
                    "substrate": substrate,
                    "projectile": projectile,
                    "temperature_K": args.temperature,
                    "thermostat_temperature_K": args.temperature,
                    "insert_x_A": coords[0],
                    "insert_y_A": coords[1],
                    "insert_z_A": coords[2],
                    "velocity_A_fs": args.speed,
                    "translational_energy_eV": projectile_energy_ev(projectile_molecule, args.speed),
                    "initial_height_A": args.height,
                    "min_distance_A": args.min_distance,
                    "charge_mode": args.charge_mode,
                    "nsteps": args.nsteps,
                    "base_atoms": len(sink_atoms),
                    "growth_atoms": len(minimized_atoms) - len(sink_atoms),
                    "run_dir": str(run_dir),
                }
            )

    with (gun_root / "gun_manifest.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    launcher = gun_root / "run_all_gun.sh"
    launcher.write_text(
        "#!/bin/bash\nset -euo pipefail\n"
        + "\n".join(f"(cd '{Path(row['run_dir']).relative_to(gun_root)}' && bash run_gun.sh)" for row in rows)
        + "\n"
    )
    launcher.chmod(0o755)
    print(f"Staged {len(rows)} molecule-gun runs in {gun_root}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
