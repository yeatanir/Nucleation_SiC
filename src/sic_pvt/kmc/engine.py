"""Minimal rejection-free BKL / n-fold-way event selector."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .events import Event


@dataclass
class KMCState:
    time_s: float = 0.0
    steps: int = 0


class BKLKMC:
    def __init__(self, rng=None):
        self.rng = np.random.default_rng(rng)
        self.state = KMCState()

    def step(self, events: list[Event]) -> Event:
        rates = np.array([event.rate_s for event in events], dtype=float)
        total = float(rates.sum())
        if total <= 0.0:
            raise ValueError("At least one event with positive rate is required.")
        choice = int(np.searchsorted(np.cumsum(rates), self.rng.random() * total))
        dt = -np.log(self.rng.random()) / total
        selected = events[choice]
        if selected.action is not None:
            selected.action()
        self.state.time_s += float(dt)
        self.state.steps += 1
        return selected
