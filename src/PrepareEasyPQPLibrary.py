#!/usr/bin/env python3
"""Split an EasyPQP library and prepare annotations for the selected quantitation method."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

# EasyPQP's b/y annotations use the fragment ordinal and explicit charge.
# Common neutral losses can follow the charge, e.g. y9^2-H2O.
ANNOTATION: re.Pattern[str] = re.compile(
    r"([abcxyz])([1-9][0-9]*)\^([1-9][0-9]*)(?:-(H2O|NH3|CO|H3PO4))?"
)


class EasyPQPLibraryPreparer:
    """Select a fraction and prepare annotations for the selected quantitation engine."""

    def __init__(self, fraction_id: str | None = None, engine: str = "DIA-NN") -> None:
        self.fraction_id: str | None = fraction_id
        self.engine: str = engine

    def prepare(self, source: Path, destination: Path) -> int:
        """Select one fraction, optionally add DIA-NN annotations, and count fragment rows."""
        fraction_id = self.fraction_id
        engine = self.engine
        if source.resolve() == destination.resolve():
            raise ValueError("The DIA-NN library destination must differ from the source library")

        with source.open(
            "r",
            encoding="utf-8",
            newline="",
        ) as input_handle:
            reader = csv.DictReader(
                input_handle,
                delimiter="\t",
            )
            fields = reader.fieldnames
            if (
                not fields
                or len(fields) != len(set(fields))
                or (engine == "DIA-NN" and "Annotation" not in fields)
            ):
                raise ValueError("EasyPQP library needs unique columns including Annotation")
            has_fraction = "fraction_id" in fields
            if fraction_id and not has_fraction:
                raise ValueError("Fractionated input requires a fraction_id library column")
            if has_fraction and not fraction_id:
                raise ValueError("Annotated library requires a matching fraction_id")
            annotations = (
                ("FragmentType", "FragmentSeriesNumber", "FragmentCharge", "FragmentLossType")
                if engine == "DIA-NN"
                else ()
            )
            output_fields = [
                *(name for name in fields if name != "fraction_id"),
                *(name for name in annotations if name not in fields),
            ]
            destination.parent.mkdir(
                parents=True,
                exist_ok=True,
            )
            temporary = destination.with_name(destination.name + ".tmp")
            count = 0
            try:
                with temporary.open(
                    "w",
                    encoding="utf-8",
                    newline="",
                ) as output_handle:
                    writer = csv.DictWriter(
                        output_handle,
                        fieldnames=output_fields,
                        delimiter="\t",
                        lineterminator="\n",
                    )
                    writer.writeheader()
                    for row in reader:
                        if None in row or any(value is None for value in row.values()):
                            raise ValueError(f"Malformed TSV row at line {reader.line_num}")
                        if has_fraction:
                            if row["fraction_id"].strip() != fraction_id:
                                continue
                            del row["fraction_id"]
                        if engine == "OpenSWATH":
                            writer.writerow(row)
                            count += 1
                            continue
                        self.annotate_row(
                            row,
                            fields,
                            reader.line_num,
                        )
                        writer.writerow(row)
                        count += 1
                if count == 0:
                    raise ValueError("EasyPQP library has no fragment rows")
                temporary.replace(destination)
            finally:
                temporary.unlink(missing_ok=True)
        return count

    @staticmethod
    def annotate_row(row: dict[str, str], fields: list[str], line_number: int) -> None:
        """Derive DIA-NN fragment fields and reject conflicts with explicit annotations."""
        annotation = row["Annotation"].strip()
        match = ANNOTATION.fullmatch(annotation)
        if not match:
            raise ValueError(
                "Cannot determine fragment type, series number, and charge from "
                f"Annotation {annotation!r} at line {line_number}"
            )
        expected = {
            "FragmentType": match.group(1),
            "FragmentSeriesNumber": match.group(2),
            "FragmentCharge": match.group(3),
            "FragmentLossType": match.group(4) or "noloss",
        }
        for name, value in expected.items():
            if name in fields and row[name].strip() != value:
                raise ValueError(
                    f"{name} {row[name]!r} disagrees with "
                    f"Annotation {annotation!r} at line {line_number}"
                )
            row[name] = value


def main() -> None:
    """Parse command-line arguments and prepare the EasyPQP library."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        required=True,
        type=Path,
    )
    parser.add_argument(
        "--output",
        required=True,
        type=Path,
    )
    parser.add_argument("--fraction-id")
    parser.add_argument(
        "--engine",
        choices=["DIA-NN", "OpenSWATH"],
        default="DIA-NN",
    )
    args = parser.parse_args()
    preparer = EasyPQPLibraryPreparer(
        args.fraction_id,
        args.engine,
    )
    count = preparer.prepare(
        args.input,
        args.output,
    )
    print(f"Prepared {count} EasyPQP library rows")


if __name__ == "__main__":
    main()
