#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("output_dir")
    args = parser.parse_args()
    output = Path(args.output_dir)
    report = output / "recipe_comparison.md"
    if not report.exists():
        raise SystemExit(f"Missing report: {report}")
    print(report.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
