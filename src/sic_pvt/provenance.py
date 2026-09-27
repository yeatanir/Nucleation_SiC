"""Provenance-aware parameter registry loading."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

import yaml

from .units import to_si


PLACEHOLDER_STATUSES = {"placeholder"}


@dataclass(frozen=True)
class Parameter:
    path: str
    name: str
    value: Any
    units: str | None
    category: str
    source: str | None
    status: str
    applicability: str | None = None
    uncertainty: Any | None = None
    notes: str | None = None

    @property
    def is_placeholder(self) -> bool:
        return self.status in PLACEHOLDER_STATUSES or self.value is None

    def value_si(self):
        if self.value is None:
            return None
        if self.units is None:
            return self.value
        return to_si(self.value, self.units)


class ParameterRegistry:
    def __init__(self, data: dict[str, Any]):
        self.data = data
        self.parameters = self._flatten(data)

    @classmethod
    def from_yaml(cls, path: str | Path) -> "ParameterRegistry":
        with Path(path).open("r", encoding="utf-8") as handle:
            return cls(yaml.safe_load(handle))

    def get(self, path: str) -> Parameter:
        try:
            return self.parameters[path]
        except KeyError as exc:
            raise KeyError(f"Unknown registry parameter: {path}") from exc

    def value(self, path: str, *, si: bool = True, allow_placeholder: bool = False):
        param = self.get(path)
        self.require([path], allow_placeholders=allow_placeholder)
        return param.value_si() if si else param.value

    def require(self, paths: list[str], *, allow_placeholders: bool = False) -> None:
        if allow_placeholders:
            return
        missing = [path for path in paths if self.get(path).is_placeholder]
        if missing:
            joined = ", ".join(missing)
            raise ValueError(
                "Production calculation requested placeholder parameters. "
                f"Set allow_placeholders=true only for sensitivity/debug runs: {joined}"
            )

    def _flatten(self, node: dict[str, Any]) -> dict[str, Parameter]:
        params: dict[str, Parameter] = {}
        for category, values in node.items():
            if not isinstance(values, dict) or category == "meta":
                continue
            for name, item in values.items():
                if not isinstance(item, dict) or "status" not in item:
                    continue
                path = f"{category}.{name}"
                params[path] = Parameter(
                    path=path,
                    name=name,
                    value=item.get("value"),
                    units=item.get("units"),
                    category=category,
                    source=item.get("source"),
                    status=item["status"],
                    applicability=item.get("applicability"),
                    uncertainty=item.get("uncertainty") or item.get("range"),
                    notes=item.get("notes") or item.get("note"),
                )
        return params
