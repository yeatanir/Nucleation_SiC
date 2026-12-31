"""Furnace-scale ("virtual reactor") backend: DXF → regions → induction + heat transfer + vapour transport →
boule growth and 2D-nucleation risk, using :mod:`sic_pvt.surface_kinetics` at the growth front."""

from .dxf import read_dxf, write_dxf
from .materials import MATERIALS
from .pipeline import run_case, save_result, steady_case
from .regions import build_region_grid
from .spec import load_spec, resolve, save_spec, spec_from_dxf
from .thermal import Furnace, recipe_at

__all__ = ["read_dxf", "write_dxf", "MATERIALS", "run_case", "save_result", "steady_case", "build_region_grid",
           "load_spec", "resolve", "save_spec", "spec_from_dxf", "Furnace", "recipe_at"]
