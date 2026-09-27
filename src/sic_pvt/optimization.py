"""Optimization hooks.

Recipe optimization is intentionally deferred until calibration and sensitivity
tests exist. This module provides a narrow placeholder API for later work.
"""

from __future__ import annotations


def guarded_objective(*_args, **_kwargs):
    raise NotImplementedError("Optimization is gated behind calibration and uncertainty analysis.")
