#!/usr/bin/env python3
"""Stage small ReaxFF substrate/deposition stability diagnostics."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from stage_csi_molecule_gun_from_min import (
    MOLECULES,
    PROJECTILE_SPEED_A_FS,
    PROJECTILES,
    read_xyz,
    substrate_system_block,
    gun_script,
    insertion_site,
)
from stage_csi_reaxff_pilot import bottom_frozen_atoms, parse_extended_xyz


def substrate_script(case: str, system: str, forcefield_rel: str, nsteps: int, temperature: int) -> str:
    return f'''#!/bin/bash
set -euo pipefail
export NSCM="${{NSCM:-1}}"
export OMP_NUM_THREADS="${{OMP_NUM_THREADS:-1}}"
export SCM_THREADS="${{SCM_THREADS:-1}}"
export AMSHOME="${{AMSHOME:-/Applications/AMS2026.105.app/Contents/Resources/amshome}}"
export AMSBIN="${{AMSBIN:-$AMSHOME/bin}}"
export AMSRESOURCES="${{AMSRESOURCES:-$AMSHOME/atomicdata}}"
export SCM_TMPDIR="${{SCM_TMPDIR:-/private/tmp}}"
export AMS_JOBNAME={case}_substrate_{temperature}K
"$AMSBIN/ams" --delete-old-results <<'EOF' > substrate.log 2>&1
Task MolecularDynamics
UseSymmetry False

{system}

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
  Trajectory
    SamplingFreq 100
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


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", type=Path, default=Path(__file__).resolve().parents[1] / "reaxff/csi_growth_pilot_20260923")
    parser.add_argument("--temperature", type=int, default=2500)
    parser.add_argument("--nsteps", type=int, default=5000)
    parser.add_argument("--projectile", choices=PROJECTILES, default="Si")
    parser.add_argument("--speeds", type=float, nargs="+", default=(0.004, 0.006, 0.012))
    parser.add_argument("--heights", type=float, nargs="+", default=(4.0, 5.0, 6.0))
    parser.add_argument("--charge-modes", nargs="+", choices=("slab_neutral", "unconstrained", "no_charges"), default=("slab_neutral", "unconstrained"))
    args = parser.parse_args()
    campaign = args.campaign
    root = campaign / "07_stability_matrix"
    root.mkdir(parents=True, exist_ok=True)
    rows: list[dict[str, object]] = []
    for substrate in ("terrace_cface_clean", "step1bl_cface_C_edge"):
        source = parse_extended_xyz(campaign / "00_inputs" / substrate / "structure.xyz")
        atoms, coords = read_xyz(campaign / "02_minimization" / substrate / f"{substrate}_min.results" / "output.xyz") if (campaign / "02_minimization" / substrate / f"{substrate}_min.results" / "output.xyz").exists() else (list(source.atoms), source.coords)
        substrate_system = substrate_system_block(
            atoms=atoms,
            coords=coords,
            lattice=source.lattice,
            sink_atoms=bottom_frozen_atoms(coords),
        )
        substrate_dir = root / "substrate_only" / substrate
        substrate_dir.mkdir(parents=True, exist_ok=True)
        (substrate_dir / "run_substrate.sh").write_text(substrate_script(substrate, substrate_system, "../../../00_inputs/ffield_growth_test", args.nsteps, args.temperature))
        (substrate_dir / "run_substrate.sh").chmod(0o755)
        for speed in args.speeds:
            for height in args.heights:
                for charge_mode in args.charge_modes:
                    case = f"{substrate}_{args.projectile}_v{speed:.3f}_h{height:.1f}_{charge_mode}"
                    run_dir = root / "deposition" / case
                    run_dir.mkdir(parents=True, exist_ok=True)
                    coords_insert = insertion_site(campaign, substrate, height)
                    script = gun_script(
                        substrate=substrate,
                        projectile=args.projectile,
                        system_name=f"{args.projectile}Projectile",
                        substrate_system=substrate_system,
                        coords=coords_insert,
                        forcefield_rel="../../../00_inputs/ffield_growth_test",
                        temperature=args.temperature,
                        speed_a_fs=speed,
                        min_distance_a=3.0,
                        initial_height_a=height,
                        charge_mode=charge_mode,
                        nsteps=args.nsteps,
                    )
                    run_path = run_dir / "run_gun.sh"
                    run_path.write_text(script)
                    run_path.chmod(0o755)
                    rows.append({"case": case, "substrate": substrate, "projectile": args.projectile, "speed_A_fs": speed, "height_A": height, "charge_mode": charge_mode, "temperature_K": args.temperature, "nsteps": args.nsteps, "run_dir": str(run_dir)})
    with (root / "manifest.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    launcher = root / "run_all_stability.sh"
    launcher.write_text(
        "#!/bin/bash\nset -u\n"
        "status=0\n"
        + "\n".join(
            f"(cd '{Path(row['run_dir']).relative_to(root)}' && bash run_gun.sh) || status=$?"
            for row in rows
        )
        + "\nexit $status\n"
    )
    launcher.chmod(0o755)
    substrate_launcher = root / "run_substrate_controls.sh"
    substrate_launcher.write_text(
        "#!/bin/bash\nset -u\n"
        "status=0\n"
        "(cd substrate_only/terrace_cface_clean && bash run_substrate.sh) || status=$?\n"
        "(cd substrate_only/step1bl_cface_C_edge && bash run_substrate.sh) || status=$?\n"
        "exit $status\n"
    )
    substrate_launcher.chmod(0o755)
    print(f"Staged {len(rows)} deposition diagnostics plus substrate-only runs in {root}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
