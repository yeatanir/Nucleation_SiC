"""Calibration stubs that refuse placeholder-driven production fits."""

from __future__ import annotations

from .provenance import ParameterRegistry


def assert_independent_calibration_inputs(registry: ParameterRegistry, paths: list[str], *, allow_placeholders: bool = False) -> None:
    registry.require(paths, allow_placeholders=allow_placeholders)
