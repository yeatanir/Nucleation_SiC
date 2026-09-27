#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from sic_pvt.kmc.engine import BKLKMC
from sic_pvt.kmc.events import Event


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--steps", type=int, default=10)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()
    kmc = BKLKMC(rng=args.seed)
    events = [Event("Si_deposition", 1.0), Event("C_deposition", 1.0)]
    counts = {"Si_deposition": 0, "C_deposition": 0}
    for _ in range(args.steps):
        event = kmc.step(events)
        counts[event.name] += 1
    print({"time_s": kmc.state.time_s, "steps": kmc.state.steps, "counts": counts})


if __name__ == "__main__":
    main()
