"""Typed TSV and acquisition records shared by the OpenSWATH scripts."""

from __future__ import annotations

import csv
import json
import math
import re
from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import TypeAlias, TypedDict, cast

FilePath: TypeAlias = str | Path
TableRow: TypeAlias = dict[str, str]
TableData: TypeAlias = tuple[list[str], list[TableRow]]


class AcquisitionEntry(TypedDict):
    """One original acquisition and its biological sample/fraction identity."""

    run_id: str
    sample_name: str
    fraction_id: str
    acquisition: str


class OSWAcquisitionEntry(AcquisitionEntry):
    """An acquisition with its staged native OSW file."""

    osw: str


class FractionInput(TypedDict):
    """One source library and all acquisition OSWs for that fraction."""

    fraction_id: str
    library: str
    acquisitions: list[OSWAcquisitionEntry]


class FractionMetadata(TypedDict):
    """Acquisition provenance exported for a single fraction."""

    fraction_id: str
    acquisitions: list[AcquisitionEntry]


class ReportEntry(TypedDict):
    """One fraction's selected report and remapped assay annotation table."""

    fraction_id: str
    report_tsv: str
    assay_tsv: str


class TSVTable:
    """Read and write identity-sensitive tables without numeric coercion."""

    @staticmethod
    def read(path: FilePath) -> TableData:
        """Read a table as strings, rejecting duplicate headers and malformed records."""
        with Path(path).open(
            encoding="utf-8",
            newline="",
        ) as handle:
            reader = csv.DictReader(
                handle,
                delimiter="\t",
            )
            fields = reader.fieldnames
            if not fields or len(fields) != len(set(fields)):
                raise ValueError(f"Missing or duplicate headers: {path}")
            rows = list(reader)
            if any(None in row or None in row.values() for row in rows):
                raise ValueError(f"Malformed TSV record: {path}")
        validated_rows = cast(list[TableRow], rows)
        return list(fields), validated_rows

    @staticmethod
    def write(path: FilePath, fields: list[str], rows: Iterable[Mapping[str, object]]) -> None:
        """Write a table with a deterministic column order, including empty tables."""
        with Path(path).open(
            "w",
            encoding="utf-8",
            newline="",
        ) as handle:
            writer = csv.DictWriter(
                handle,
                fields,
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(rows)


def precursor_key(sequence: str, charge: str | int) -> str:
    """Normalize UniMod capitalization and terminal underscores for stable identity."""
    sequence = re.sub(
        r"(?i)unimod:",
        "UniMod:",
        sequence.strip("_"),
    )
    return sequence + "/" + str(int(charge))


class CandidateTable:
    """Read and validate acquisition-resolved PyProphet candidates."""

    @classmethod
    def read(cls, source: FilePath, mapping: FilePath) -> TableData:
        """Validate acquisition-resolved candidates while retaining sample confidence."""
        fields, rows = TSVTable.read(source)
        required = {
            "run_id",
            "filename",
            "transition_group_id",
            "id",
            "RT",
            "m_score",
            "d_score",
            "Intensity",
            "pipeline_run_id",
            "native_feature_id",
            "cohort_feature_id",
            "sample_name",
            "fraction_id",
        }
        if not required.issubset(fields):
            raise ValueError(f"PyProphet export lacks candidate columns: {required - set(fields)}")
        acquisitions = json.loads(Path(mapping).read_text(encoding="utf-8"))
        expected = {entry["run_id"]: entry for entry in acquisitions}
        if not expected or len(expected) != len(acquisitions):
            raise ValueError("Empty or duplicate acquisition mapping")
        seen: set[tuple[str, str]] = set()
        observed: set[str] = set()
        for row in rows:
            run = row["pipeline_run_id"]
            if run not in expected:
                raise ValueError(f"Unknown exported acquisition: {run}")
            cls.validate_row(
                row,
                expected[run],
            )
            identity = (run, row["id"])
            if identity in seen:
                raise ValueError(f"Duplicate exported feature: {identity}")
            seen.add(identity)
            observed.add(run)
        if observed != set(expected):
            missing = sorted(set(expected) - observed)
            raise ValueError(
                f"No scored candidates for {missing}; inspect OpenSWATH/PyProphet logs"
            )
        return fields, rows

    @staticmethod
    def validate_row(row: TableRow, entry: AcquisitionEntry) -> None:
        """Check acquisition identity and finite feature measurements."""
        run = row["pipeline_run_id"]
        identity = (run, row["id"])
        if row["sample_name"] != entry["sample_name"] or row["fraction_id"] != entry["fraction_id"]:
            raise ValueError(f"Inconsistent acquisition metadata for {run}")
        for column in ("RT", "m_score", "d_score", "Intensity"):
            if not math.isfinite(float(row[column])):
                raise ValueError(f"Non-finite {column} for {identity}")
        if not 0 <= float(row["m_score"]) <= 1 or float(row["Intensity"]) < 0:
            raise ValueError(f"Invalid feature quantity or q-value for {identity}")
