#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from sic_pvt.recipe import Recipe


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--recipe", default="data/recipe_current.yaml")
    args = parser.parse_args()
    recipe = Recipe.from_current_yaml(args.recipe)
    fit = recipe.fit_exponential()
    for warning in recipe.warnings:
        print(f"WARNING: {warning}")
    print(f"A_Torr={fit.A_torr:.4f}")
    print(f"tau_min={fit.tau_min:.4f}")
    print(f"R2_log={fit.r2_log:.6f}")


if __name__ == "__main__":
    main()
