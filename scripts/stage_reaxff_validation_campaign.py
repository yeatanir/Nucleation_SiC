#!/usr/bin/env python3
"""Stage the minimized, equilibrated 2500 K ReaxFF sticking campaign."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from stage_csi_molecule_gun_from_min import (
    MOLECULES,
    PROJECTILES,
    gun_script,
    insertion_site,
    read_xyz,
    substrate_system_block,
)
from stage_csi_reaxff_pilot import bottom_frozen_atoms, min_script, parse_extended_xyz


SUBSTRATES = ("terrace_cface_clean", "step1bl_cface_C_edge")
SPEEDS = (0.004, 0.012)
HEIGHT_A = 4.0
TEMPERATURE_K = 2500
EQUILIBRATION_STEPS = 20_000
POST_IMPACT_STEPS = 50_000
TOTAL_STEPS = EQUILIBRATION_STEPS + POST_IMPACT_STEPS
SAMPLING_FREQ = 100
SEEDS = {
    1: (101, 202, 303, 404, 505, 606, 707, 808),
    2: (1101, 1202, 1303, 1404, 1505, 1606, 1707, 1808),
    3: (2101, 2202, 2303, 2404, 2505, 2606, 2707, 2808),
}


def seed_text(seed: tuple[int, ...]) -> str:
    return "RNGSeed " + " ".join(str(value) for value in seed)


def control_script(case: str, system: str, forcefield_rel: str, seed: tuple[int, ...]) -> str:
    return f'''#!/bin/bash
set -euo pipefail
export NSCM="${{NSCM:-1}}"
export OMP_NUM_THREADS="${{OMP_NUM_THREADS:-1}}"
export SCM_THREADS="${{SCM_THREADS:-1}}"
export AMSHOME="${{AMSHOME:-/Applications/AMS2025.106.app/Contents/Resources/amshome}}"
export AMSBIN="${{AMSBIN:-$AMSHOME/bin}}"
export AMSRESOURCES="${{AMSRESOURCES:-$AMSHOME/atomicdata}}"
export SCM_TMPDIR="${{SCM_TMPDIR:-/private/tmp}}"
export AMS_JOBNAME={case}_2500K_no_charges
"$AMSBIN/ams" --delete-old-results <<'EOF' > control.log 2>&1
Task MolecularDynamics
UseSymmetry False

{seed_text(seed)}

{system}

MolecularDynamics
  NSteps {EQUILIBRATION_STEPS}
  TimeStep 0.1
  InitialVelocities
    Type Random
    Temperature {TEMPERATURE_K}
  End
  Thermostat
    Type Berendsen
    Temperature {TEMPERATURE_K}
    Tau 100
  End
  Trajectory
    SamplingFreq {SAMPLING_FREQ}
    WriteBonds Yes
    WriteMolecules Yes
  End
End

Properties
  BondOrders Yes
End

Engine ReaxFF
  ForceField {forcefield_rel}
  TaperBO Yes
  Charges
    Solver None
  End
EndEngine
EOF
'''


def require_minimized(root: Path, substrate: str) -> tuple[list[str], object]:
    output = root / "minimization" / substrate / f"{substrate}_min.results" / "output.xyz"
    if not output.exists():
        raise SystemExit(f"Missing minimized output: {output}. Run the minimization gate first.")
    atoms, coords = read_xyz(output)
    if len(atoms) == 0:
        raise SystemExit(f"Minimized output is empty: {output}")
    return atoms, coords


def stage_minimization(root: Path, source_root: Path) -> None:
    manifest = []
    for substrate in SUBSTRATES:
        source = parse_extended_xyz(source_root / substrate / "structure.xyz")
        frozen = bottom_frozen_atoms(source.coords)
        target = root / "minimization" / substrate
        target.mkdir(parents=True, exist_ok=True)
        script = min_script(
            case=substrate,
            forcefield_rel="../../../00_inputs/ffield_growth_test",
            frozen=frozen,
            atoms=source.atoms,
            coords=source.coords,
            lattice=source.lattice,
            charge_mode="no_charges",
        )
        path = target / "run_min.sh"
        path.write_text(script)
        path.chmod(0o755)
        manifest.append({"substrate": substrate, "max_iterations": 1000, "charge_mode": "no_charges", "frozen_atoms": len(frozen), "run_dir": str(target)})
    with (root / "minimization_manifest.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(manifest[0]))
        writer.writeheader()
        writer.writerows(manifest)
    launcher = root / "run_minimization.sh"
    launcher.write_text("#!/bin/bash\nset -euo pipefail\ncd \"$(dirname \"$0\")\"\n" + "\n".join(f"(cd '{Path(row['run_dir']).relative_to(root)}' && bash run_min.sh)" for row in manifest) + "\n")
    launcher.chmod(0o755)
    print(f"Staged {len(manifest)} no-charge minimizations in {root / 'minimization'}")


def stage_controls_and_deposition(root: Path, source_root: Path) -> None:
    controls = []
    deposition = []
    for substrate in SUBSTRATES:
        atoms, coords = require_minimized(root, substrate)
        source = parse_extended_xyz(source_root / substrate / "structure.xyz")
        frozen = bottom_frozen_atoms(coords)
        system = substrate_system_block(atoms=atoms, coords=coords, lattice=source.lattice, sink_atoms=frozen)
        for replica, seed in SEEDS.items():
            target = root / "substrate_controls" / f"{substrate}_rep{replica}"
            target.mkdir(parents=True, exist_ok=True)
            script = control_script(f"{substrate}_rep{replica}", system, "../../../00_inputs/ffield_growth_test", seed)
            path = target / "run_control.sh"
            path.write_text(script)
            path.chmod(0o755)
            controls.append({"substrate": substrate, "replica": replica, "seed": seed_text(seed), "run_dir": str(target)})
        site = insertion_site(source_root.parent, substrate, HEIGHT_A, minimization_root=root / "minimization")
        for projectile in PROJECTILES:
            for speed in SPEEDS:
                for replica, seed in SEEDS.items():
                    case = f"{substrate}_{projectile}_v{speed:.3f}_h{HEIGHT_A:.1f}_rep{replica}_no_charges"
                    target = root / "deposition" / case
                    target.mkdir(parents=True, exist_ok=True)
                    script = gun_script(
                        substrate=substrate,
                        projectile=projectile,
                        system_name=f"{projectile}Projectile",
                        substrate_system=system,
                        coords=site,
                        forcefield_rel="../../../00_inputs/ffield_growth_test",
                        temperature=TEMPERATURE_K,
                        speed_a_fs=speed,
                        min_distance_a=3.0,
                        initial_height_a=HEIGHT_A,
                        charge_mode="no_charges",
                        nsteps=TOTAL_STEPS,
                        equilibration_steps=EQUILIBRATION_STEPS,
                        sampling_freq=SAMPLING_FREQ,
                        rng_seed=seed,
                    )
                    path = target / "run_gun.sh"
                    path.write_text(script)
                    path.chmod(0o755)
                    deposition.append({"case": case, "substrate": substrate, "projectile": projectile, "speed_A_fs": speed, "height_A": HEIGHT_A, "replica": replica, "seed": seed_text(seed), "equilibration_steps": EQUILIBRATION_STEPS, "post_impact_steps": POST_IMPACT_STEPS, "total_steps": TOTAL_STEPS, "charge_mode": "no_charges", "run_dir": str(target)})
    write_manifest(root / "substrate_controls_manifest.csv", controls)
    write_manifest(root / "deposition_manifest.csv", deposition)
    write_launcher(root / "run_controls.sh", controls, "run_control.sh")
    write_launcher(root / "run_deposition.sh", deposition, "run_gun.sh")
    gate = root / "run_deposition_after_controls.sh"
    gate.write_text(
        "#!/bin/bash\n"
        "set -euo pipefail\n"
        "cd \"$(dirname \"$0\")\"\n"
        "mkdir -p deposition\n"
        "for control_dir in substrate_controls/terrace_cface_clean_rep1 substrate_controls/terrace_cface_clean_rep2 substrate_controls/terrace_cface_clean_rep3 substrate_controls/step1bl_cface_C_edge_rep1 substrate_controls/step1bl_cface_C_edge_rep2 substrate_controls/step1bl_cface_C_edge_rep3; do\n"
        "  control=\"$control_dir/control.log\"\n"
        "  while [ ! -f \"$control\" ]; do sleep 120; done\n"
        "  while ! grep -q 'NORMAL TERMINATION' \"$control\" 2>/dev/null; do\n"
        "    if grep -q 'STOP ERROR\\|ERROR: Process received SIGINT' \"$control\" 2>/dev/null; then\n"
        "      echo \"Control failed: $control\" >&2\n"
        "      exit 1\n"
        "    fi\n"
        "    sleep 120\n"
        "  done\n"
        "done\n"
        "bash run_deposition.sh > deposition_campaign.log 2>&1\n"
    )
    gate.chmod(0o755)
    print(f"Staged {len(controls)} substrate controls and {len(deposition)} deposition runs in {root}")


def write_manifest(path: Path, rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def write_launcher(path: Path, rows: list[dict[str, object]], script_name: str) -> None:
    text = "#!/bin/bash\nset -u\ncd \"$(dirname \"$0\")\"\nstatus=0\n" + "\n".join(f"(cd '{Path(row['run_dir']).relative_to(path.parent)}' && bash {script_name}) || status=$?" for row in rows) + "\nexit $status\n"
    path.write_text(text)
    path.chmod(0o755)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", type=Path, default=Path(__file__).resolve().parents[1] / "reaxff/csi_growth_pilot_20260923")
    parser.add_argument("--mode", choices=("minimization", "controls", "all"), default="minimization")
    args = parser.parse_args()
    root = args.campaign / "08_validation_campaign"
    source_root = args.campaign / "00_inputs"
    root.mkdir(parents=True, exist_ok=True)
    if args.mode in ("minimization", "all"):
        stage_minimization(root, source_root)
    if args.mode in ("controls", "all"):
        stage_controls_and_deposition(root, source_root)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
