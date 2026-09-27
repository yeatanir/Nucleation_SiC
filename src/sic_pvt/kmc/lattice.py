"""Small lattice helpers for KMC smoke tests."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class SquareLattice:
    nx: int
    ny: int

    def wrap(self, x: int, y: int) -> tuple[int, int]:
        return x % self.nx, y % self.ny

    def neighbors4(self, x: int, y: int):
        return [self.wrap(x + 1, y), self.wrap(x - 1, y), self.wrap(x, y + 1), self.wrap(x, y - 1)]

    def empty_occupancy(self):
        return np.zeros((self.nx, self.ny), dtype=np.int8)
