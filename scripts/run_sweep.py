#!/usr/bin/env python3
from __future__ import annotations

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from sic_pvt.sensitivity import one_at_a_time_grid


def main() -> None:
    for name, case in one_at_a_time_grid({"tau_step_s": 600.0}, {"tau_step_s": [60.0, 600.0, 3600.0]}):
        print(name, case)


if __name__ == "__main__":
    main()
