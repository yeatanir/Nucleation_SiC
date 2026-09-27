#!/usr/bin/env python3
"""Summarize AMS ReaxFF stability logs into a CSV table."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path


def classify(log: Path) -> tuple[str, str]:
    if not log.exists():
        return "not_started", ""
    text = log.read_text(errors="replace")
    if "Unreasonably large charges produced by EEM" in text:
        return "eem_charge_failure", "Unreasonably large charges produced by EEM"
    if "STOP ERROR DETECTED" in text or "ERROR:" in text:
        return "error", text.split("ERROR:", 1)[-1].splitlines()[0].strip()
    if "NORMAL TERMINATION" in text:
        return "normal_termination", ""
    if "Molecular Dynamics Configuration Parameters" in text:
        return "started_incomplete", ""
    return "created_incomplete", ""


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, nargs="?", default=Path(__file__).resolve().parents[1] / "reaxff/csi_growth_pilot_20260923/07_stability_matrix")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    output = args.output or args.root / "stability_status.csv"
    rows = []
    for run in sorted(args.root.rglob("run_*.sh")):
        log_name = "substrate.log" if run.name == "run_substrate.sh" else "gun.log"
        status, detail = classify(run.parent / log_name)
        rows.append({"run_dir": str(run.parent), "run_script": run.name, "status": status, "detail": detail})
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]) if rows else ["run_dir", "run_script", "status", "detail"])
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} statuses to {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
