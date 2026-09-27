#!/usr/bin/env python3
"""Summarize staged C/Si AMS ReaxFF pilot status."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CAMPAIGN = PROJECT_ROOT / "reaxff/csi_growth_pilot_20260923"


def log_status(path: Path) -> str:
    if not path.exists():
        return "not_started"
    text = path.read_text(errors="ignore")
    if "ERROR DETECTED" in text or "ERROR:" in text or "Execution of AMS failed" in text:
        return "error"
    if "NORMAL TERMINATION" in text or "AMS run finished" in text:
        return "finished"
    return "running_or_incomplete"


def maybe_final_energy_from_log(path: Path) -> str:
    if not path.exists():
        return ""
    last = ""
    for line in path.read_text(errors="ignore").splitlines():
        if "Energy" in line and any(token in line for token in ("Hartree", "a.u.", "eV")):
            last = line.strip()
    return last


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", type=Path, default=DEFAULT_CAMPAIGN)
    args = parser.parse_args()

    campaign = args.campaign
    min_rows = []
    for run_script in sorted((campaign / "02_minimization").glob("*/run_min.sh")):
        case_dir = run_script.parent
        case = case_dir.name
        log = case_dir / "min.log"
        result_dir = case_dir / f"{case}_min.results"
        min_rows.append(
            {
                "case": case,
                "status": log_status(log),
                "result_dir_exists": result_dir.exists(),
                "log": str(log),
                "last_energy_line": maybe_final_energy_from_log(log),
            }
        )

    md_rows = []
    for run_script in sorted((campaign / "03_md").glob("*/*/seed_*/run_md.sh")):
        run_dir = run_script.parent
        case = run_dir.parents[1].name
        temperature = run_dir.parents[0].name
        seed = run_dir.name
        log = run_dir / "md.log"
        md_rows.append(
            {
                "case": case,
                "temperature": temperature,
                "seed": seed,
                "status": log_status(log),
                "log": str(log),
            }
        )

    analysis = campaign / "05_analysis"
    analysis.mkdir(parents=True, exist_ok=True)
    write_csv(analysis / "minimization_status.csv", min_rows)
    write_csv(analysis / "md_status.csv", md_rows)
    print(f"Wrote {analysis / 'minimization_status.csv'}")
    print(f"Wrote {analysis / 'md_status.csv'}")
    return 0


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        path.write_text("")
        return
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
