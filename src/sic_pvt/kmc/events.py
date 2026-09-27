"""Event records for the reference n-fold-way engine."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable


@dataclass(frozen=True)
class Event:
    name: str
    rate_s: float
    action: Callable[[], None] | None = None
