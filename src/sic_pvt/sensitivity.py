"""Small deterministic sensitivity helpers for reduced-model screening."""

from __future__ import annotations

import itertools


def one_at_a_time_grid(base: dict, variations: dict[str, list]):
    for key, values in variations.items():
        for value in values:
            case = dict(base)
            case[key] = value
            yield f"{key}={value}", case


def full_factorial_grid(variations: dict[str, list]):
    keys = list(variations)
    for values in itertools.product(*(variations[k] for k in keys)):
        yield dict(zip(keys, values, strict=True))
