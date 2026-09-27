#!/usr/bin/env python3
"""Analyze AMS BAND CeO2/N static-screen jobs."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
import yaml

HARTREE_TO_EV = 27.211386245988


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--campaign", default="dft/ams_band_ceo2_n2_static")
    args = parser.parse_args()

    root = Path(args.campaign)
    rows = []
    for metadata_path in sorted(root.glob("*/metadata.yaml")):
        metadata = yaml.safe_load(metadata_path.read_text(encoding="utf-8"))
        job_dir = metadata_path.parent
        energy_ha = read_final_energy(job_dir / f"{metadata['job_name']}.results" / "ams.rkf")
        rows.append(
            {
                **metadata,
                "path": str(job_dir),
                "completed": energy_ha is not None,
                "energy_Ha": energy_ha,
                "energy_eV": None if energy_ha is None else energy_ha * HARTREE_TO_EV,
            }
        )

    df = pd.DataFrame(rows).sort_values(["fragment", "surface"])
    df.to_csv(root / "energies.csv", index=False)

    preference = step_preference_table(df)
    preference.to_csv(root / "step_preference.csv", index=False)
    write_report(root, df, preference)
    print(f"Wrote {root / 'energies.csv'}")
    print(f"Wrote {root / 'step_preference.csv'}")
    print(f"Wrote {root / 'analysis_report.md'}")


def read_final_energy(rkf_path: Path) -> float | None:
    if not rkf_path.exists():
        return None
    try:
        from scm.plams import KFFile
    except Exception:
        return None
    try:
        kf = KFFile(str(rkf_path))
        try:
            n_entries = int(kf.read("History", "nEntries"))
            return float(kf.read("History", f"Energy({n_entries})"))
        except Exception:
            return float(kf.read("AMSResults", "Energy"))
    except Exception:
        return None


def step_preference_table(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty or not df["completed"].all():
        return pd.DataFrame(
            columns=[
                "fragment",
                "step_preference_eV",
                "interpretation",
            ]
        )
    pivot = df.pivot(index="fragment", columns="surface", values="energy_eV")
    e_step_clean = float(pivot.loc["clean", "step"])
    e_terrace_clean = float(pivot.loc["clean", "terrace"])
    rows = []
    for fragment in pivot.index:
        if fragment == "clean":
            continue
        step_preference = float((pivot.loc[fragment, "step"] - e_step_clean) - (pivot.loc[fragment, "terrace"] - e_terrace_clean))
        rows.append(
            {
                "fragment": fragment,
                "step_preference_eV": step_preference,
                "interpretation": "step-favored" if step_preference < 0.0 else "terrace-favored",
            }
        )
    return pd.DataFrame(rows).sort_values("step_preference_eV")


def write_report(root: Path, df: pd.DataFrame, preference: pd.DataFrame) -> None:
    completed = int(df["completed"].sum()) if not df.empty else 0
    lines = [
        "# AMS BAND CeO2/N Static Screen Analysis",
        "",
        f"Completed jobs: {completed} / {len(df)}",
        "",
        "Primary first-pass metric:",
        "",
        "`step_preference_eV = (E_step+frag - E_step_clean) - (E_terrace+frag - E_terrace_clean)`",
        "",
        "Negative values mean the fragment is more stable at the step than on the terrace. The fragment reservoir cancels in this comparison.",
        "",
    ]
    if preference.empty:
        lines.extend(
            [
                "No complete preference table yet. Run the jobs first:",
                "",
                "```bash",
                "cd dft/ams_band_ceo2_n2_static",
                "bash run_serial_local.sh",
                "python ../../scripts/analyze_ams_band_ceo2_n2_static.py --campaign .",
                "```",
            ]
        )
    else:
        lines.extend(["```text", preference.to_string(index=False), "```"])
    lines.extend(
        [
            "",
            "Caveats:",
            "",
            "- These are rough PBE/DZP/ZORA/BAND screening jobs.",
            "- The `N` fragment is activated nitrogen near the surface, not molecular N2 dissociation.",
            "- Absolute step formation energies require a SiC chemical-potential correction for the removed bilayers and a converged step geometry.",
            "- Use this table to choose the few motifs worth higher-level relaxation and NEB.",
        ]
    )
    (root / "analysis_report.md").write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
