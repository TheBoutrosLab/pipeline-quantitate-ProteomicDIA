#!/usr/bin/env python3
"""Collect staged fraction reports and acquisition provenance for R aggregation."""

from __future__ import annotations

import argparse
import csv
import json
from operator import itemgetter
from pathlib import Path

from OpenSWATHIO import AcquisitionEntry, ReportEntry, TableRow, TSVTable


class ReportManifestWriter:
    """Validate and write the portable report/acquisition bundle used by R."""

    def __init__(self, entries: list[ReportEntry], acquisitions: list[AcquisitionEntry]) -> None:
        self.entries: list[ReportEntry] = entries
        self.acquisitions: list[AcquisitionEntry] = acquisitions

    def validate(self) -> None:
        """Require one report per fraction and one acquisition per sample/fraction pair."""
        fractions = [entry["fraction_id"] for entry in self.entries]
        if not self.entries or len(fractions) != len(set(fractions)):
            raise ValueError("Duplicate or empty fraction report mapping")
        if set(fractions) != {entry["fraction_id"] for entry in self.acquisitions}:
            raise ValueError("Report and acquisition fractions differ")
        pairs = {(entry["sample_name"], entry["fraction_id"]) for entry in self.acquisitions}
        if len(pairs) != len(self.acquisitions):
            raise ValueError("Duplicate acquisition mapping")
        for entry in self.entries:
            for field in ("report_tsv", "assay_tsv"):
                if not Path(entry[field]).is_file():
                    raise ValueError(f"Missing staged {field}: {entry[field]}")

    def write(self) -> None:
        """Write portable filenames and retain resolved acquisition paths separately."""
        self.validate()
        path = Path("openswath-reports.csv")
        with path.open(
            "w",
            encoding="utf-8",
            newline="",
        ) as handle:
            writer = csv.DictWriter(
                handle,
                ["fraction_id", "report_tsv", "assay_tsv"],
            )
            writer.writeheader()
            entries = sorted(
                self.entries,
                key=itemgetter("fraction_id"),
            )
            writer.writerows(entries)
        acquisitions = sorted(
            self.acquisitions,
            key=itemgetter("run_id"),
        )
        # Convert only the published bundle; internal OSW/TRIC mappings keep full paths.
        rows: list[TableRow] = [
            {
                "run_id": entry["run_id"],
                "sample_name": entry["sample_name"],
                "fraction_id": entry["fraction_id"],
                "acquisition": Path(entry["acquisition"]).name,
                "acquisition_path": entry["acquisition"],
            }
            for entry in acquisitions
        ]
        TSVTable.write(
            "acquisitions.tsv",
            ["run_id", "sample_name", "fraction_id", "acquisition", "acquisition_path"],
            rows,
        )


def main() -> None:
    """Read staged report/acquisition inputs and write the aggregation manifests."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--entries",
        required=True,
    )
    parser.add_argument(
        "--acquisitions",
        required=True,
    )
    args = parser.parse_args()
    entries_path = Path(args.entries)
    acquisitions_path = Path(args.acquisitions)
    entries_text = entries_path.read_text(encoding="utf-8")
    acquisitions_text = acquisitions_path.read_text(encoding="utf-8")
    entries: list[ReportEntry] = json.loads(entries_text)
    acquisitions: list[AcquisitionEntry] = json.loads(acquisitions_text)
    writer = ReportManifestWriter(
        entries,
        acquisitions,
    )
    writer.write()


if __name__ == "__main__":
    main()
