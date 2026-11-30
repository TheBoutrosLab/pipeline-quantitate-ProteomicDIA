#!/usr/bin/env python3
"""Write explicit nested OpenMS overrides without copying executable defaults."""

from __future__ import annotations

import argparse
import json
import math
import re
from pathlib import Path
from typing import TypeAlias

import pyopenms as oms

PARAMETER_NAME: re.Pattern[str] = re.compile(
    r"[A-Za-z][A-Za-z0-9_.-]*(?::[A-Za-z][A-Za-z0-9_.-]*)*"
)


JSONScalar: TypeAlias = str | int | float | bool | None
JSONValue: TypeAlias = JSONScalar | list["JSONValue"] | dict[str, "JSONValue"]
OpenMSScalar: TypeAlias = str | int | float
OpenMSValue: TypeAlias = OpenMSScalar | list[str] | list[int] | list[float]


class OpenMSINIWriter:
    """Flatten, validate, and serialize explicit settings for one native OpenMS tool."""

    def __init__(self, tool: str, options: dict[str, JSONValue], base: Path | None = None) -> None:
        self.tool: str = tool
        self.options: dict[str, JSONValue] = options
        self.base: Path | None = base

    @classmethod
    def flatten_parameters(cls, options: dict[str, JSONValue],
            prefix: str = "") -> dict[str, JSONValue]:
        """Translate arbitrary nested namespaces to colon-separated native paths."""
        flattened: dict[str, JSONValue] = {}
        for key, value in options.items():
            if not isinstance(
                key,
                str,
            ) or not PARAMETER_NAME.fullmatch(key):
                raise ValueError(f"Invalid OpenMS parameter name: {key!r}")
            name = f"{prefix}:{key}" if prefix else key
            entries = (
                cls.flatten_parameters(
                    value,
                    name,
                )
                if isinstance(
                    value,
                    dict,
                )
                else {name: value}
            )
            for path, item in entries.items():
                if path in flattened:
                    raise ValueError(f"Duplicate OpenMS parameter path: {path}")
                flattened[path] = item
        return flattened

    @staticmethod
    def scalar_value(value: JSONValue, name: str) -> OpenMSScalar:
        """Represent OpenMS booleans as strings and retain explicit numeric types."""
        if isinstance(
            value,
            bool,
        ):
            return "true" if value else "false"
        if isinstance(
            value,
            (int, float),
        ):
            if not math.isfinite(value):
                raise ValueError(f"Nonfinite OpenMS parameter: {name}")
            return value
        if (
            isinstance(
                value,
                str,
            )
            and "\n" not in value
            and "\r" not in value
        ):
            return value
        raise ValueError(f"Unsupported value for OpenMS parameter {name}: {value!r}")

    @classmethod
    def parameter_value(cls, value: JSONValue, name: str) -> OpenMSValue:
        """Serialize scalar or homogeneous list values accepted by ParamXMLFile."""
        if not isinstance(
            value,
            list,
        ):
            return cls.scalar_value(
                value,
                name,
            )
        if not value:
            raise ValueError(f"Empty lists require an explicitly typed base INI: {name}")
        items = [
            cls.scalar_value(
                item,
                name,
            )
            for item in value
        ]
        if all(
            isinstance(
                item,
                (int, float),
            )
            for item in items
        ):
            if any(
                isinstance(
                    item,
                    float,
                )
                for item in items
            ):
                return [float(item) for item in items]
            return items
        if all(
            isinstance(
                item,
                str,
            )
            for item in items
        ):
            return items
        raise ValueError(f"Mixed string/numeric parameter list: {name}")

    def write(self, output: Path) -> int:
        """Overlay only supplied settings onto an optional native INI.

        No tool defaults or version-specific parameter catalogue are loaded. OpenMS
        supplies omitted defaults and validates native settings when quantitation runs.
        Existing values in a supplied base INI remain explicit user choices.
        """
        tool = self.tool
        options = self.options
        base = self.base
        if not PARAMETER_NAME.fullmatch(tool) or ":" in tool:
            raise ValueError(f"Invalid OpenMS tool name: {tool}")
        parameters = oms.Param()
        serializer = oms.ParamXMLFile()
        if base is not None:
            serializer.load(
                str(base),
                parameters,
            )
        overrides = self.flatten_parameters(options)
        for name, value in overrides.items():
            parameters.setValue(
                f"{tool}:1:{name}",
                self.parameter_value(
                    value,
                    name,
                ),
            )
        serializer.store(
            str(output),
            parameters,
        )
        return len(overrides)


def main() -> None:
    """Create a minimal native INI from JSON namespace overrides."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--tool",
        required=True,
    )
    parser.add_argument(
        "--parameters",
        required=True,
        type=Path,
    )
    parser.add_argument(
        "--base-ini",
        type=Path,
    )
    parser.add_argument(
        "--output",
        required=True,
        type=Path,
    )
    args = parser.parse_args()
    options = json.loads(args.parameters.read_text(encoding="utf-8"))
    if not isinstance(
        options,
        dict,
    ):
        raise ValueError("OpenMS parameters must be a JSON object")
    writer = OpenMSINIWriter(
        args.tool,
        options,
        args.base_ini,
    )
    count = writer.write(args.output)
    print(f"Wrote {args.output} with {count} explicit {args.tool} overrides")


if __name__ == "__main__":
    main()
