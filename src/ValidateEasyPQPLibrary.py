#!/usr/bin/env python3
"""Reject decoy-marked rows in an upstream target-only EasyPQP library."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

from OpenSWATHIO import TableRow

TARGET_FLAGS: set[str] = {"0", "0.0", "false"}
DECOY_FLAGS: set[str] = {"1", "1.0", "true"}


class EasyPQPLibraryValidator:
    """Validate target-only library headers, row structure, and decoy indicators."""

    @classmethod
    def validate(cls, source: Path) -> int:
        """Stream the complete cohort TSV and reject decoys or invalid decoy indicators.

        EasyPQP target libraries may omit the decoy column. If any Decoy/decoy or
        is_decoy columns are supplied, every indicator must explicitly denote target.
        Protein names alone do not establish target/decoy status.
        """
        with source.open(
            encoding="utf-8-sig",
            newline="",
        ) as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fields = reader.fieldnames
            if not fields or len(fields) != len(set(fields)):
                raise ValueError("EasyPQP library requires nonempty, unique TSV headers")
            flags = [name for name in fields if name.strip().lower() in {"decoy", "is_decoy"}]
            count = 0
            for row in reader:
                if None in row or None in row.values():
                    raise ValueError(f"Malformed library TSV record at line {reader.line_num}")
                cls.validate_flags(row, flags, reader.line_num)
                count += 1
            if not count:
                raise ValueError("EasyPQP library contains no fragment rows")
        return count

    @staticmethod
    def validate_flags(row: TableRow, flags: list[str], line_number: int) -> None:
        """Reject explicit decoys and unsupported flag values at their source line."""
        for field in flags:
            value = row[field].strip().lower()
            if value in DECOY_FLAGS:
                raise ValueError(
                    f"Input EasyPQP library contains a decoy at line {line_number} "
                    f"({field}={row[field]!r}); supply a target-only library. "
                    "OpenSWATH decoy assays are generated separately."
                )
            if value not in TARGET_FLAGS:
                raise ValueError(f"Invalid {field} indicator at line {line_number}: {row[field]!r}")


def main() -> None:
    """Validate an upstream library without modifying its contents."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        required=True,
        type=Path,
    )
    args = parser.parse_args()
    count = EasyPQPLibraryValidator.validate(args.input)
    print(f"Validated {count} target-only EasyPQP fragment rows")


if __name__ == "__main__":
    main()
