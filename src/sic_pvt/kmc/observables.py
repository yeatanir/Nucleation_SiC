"""Observable accumulator for reduced KMC runs."""

from __future__ import annotations

from dataclasses import dataclass, field


@dataclass
class Observables:
    arrivals: dict[str, int] = field(default_factory=dict)
    incorporated: dict[str, int] = field(default_factory=dict)
    desorption: int = 0
    diffusion_hops: int = 0
    step_captured: int = 0
    island_captured: int = 0
    polytype_switch_events: int = 0

    def increment(self, bucket: str, species: str | None = None, amount: int = 1) -> None:
        value = getattr(self, bucket)
        if isinstance(value, dict):
            if species is None:
                raise ValueError("species is required for dictionary observable buckets")
            value[species] = value.get(species, 0) + amount
        else:
            setattr(self, bucket, value + amount)
