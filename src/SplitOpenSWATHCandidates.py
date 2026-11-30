#!/usr/bin/env python3
"""Split acquisition-resolved candidates using the merged OSW's fraction metadata."""

from __future__ import annotations

import argparse
import csv
import json
import shutil
from contextlib import ExitStack
from pathlib import Path
from typing import TypeAlias

from OpenSWATHIO import FractionMetadata

SplitOutputs: TypeAlias = tuple[dict[str, csv.DictWriter], dict[str, str]]


class CandidateSplitter:
    """Partition native candidates and stage assay/provenance files per fraction."""

    REQUIRED: set[str] = {
        "pipeline_run_id",
        "fraction_id",
        "transition_group_id",
        "m_score_peptide_experiment_wide",
        "m_score_protein_experiment_wide",
        "m_score_peptide_global",
        "m_score_protein_global",
    }

    def __init__(self, source: Path, metadata: Path, destination: Path) -> None:
        self.source: Path = source
        self.metadata: Path = metadata
        self.destination: Path = destination

    def prepare_outputs(self, fields: list[str],
            entries: list[FractionMetadata], stack: ExitStack) -> SplitOutputs:
        """Open per-fraction writers and retain the original acquisition mapping."""
        writers: dict[str, csv.DictWriter] = {}
        runs: dict[str, str] = {}
        for entry in entries:
            fraction = entry["fraction_id"]
            shutil.copyfile(
                self.metadata / f"{fraction}-assays.tsv",
                self.destination / f"{fraction}-assays.tsv",
            )
            path = self.destination / f"{fraction}-candidates.tsv"
            output = stack.enter_context(
                path.open("w", encoding="utf-8", newline="")
            )
            writer = csv.DictWriter(output, fields, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writers[fraction] = writer
            for acquisition in entry["acquisitions"]:
                runs[acquisition["run_id"]] = fraction
            path = self.destination / f"{fraction}-acquisitions.json"
            text = json.dumps(entry["acquisitions"], indent=2)
            path.write_text(text + "\n")
        return writers, runs

    def split(self) -> None:
        """Preserve assay IDs, coordinates, and confidence while splitting acquisition rows."""
        manifest = self.metadata / "fractions.json"
        text = manifest.read_text(encoding="utf-8")
        entries: list[FractionMetadata] = json.loads(text)
        self.destination.mkdir()
        with ExitStack() as stack:
            handle = stack.enter_context(self.source.open(encoding="utf-8", newline=""))
            reader = csv.DictReader(handle, delimiter="\t")
            if not reader.fieldnames or not self.REQUIRED.issubset(reader.fieldnames):
                raise ValueError(
                    "Cohort export lacks acquisition or sample/global confidence columns"
                )
            writers, runs = self.prepare_outputs(
                fields=list(reader.fieldnames),
                entries=entries,
                stack=stack,
            )
            observed: set[str] = set()
            for row in reader:
                run = row["pipeline_run_id"]
                fraction = row["fraction_id"]
                if runs.get(run) != fraction:
                    raise ValueError(
                        f"Inconsistent candidate acquisition/fraction: {run}, {fraction}"
                    )
                writers[fraction].writerow(row)
                observed.add(run)
            if observed != set(runs):
                missing = sorted(set(runs) - observed)
                raise ValueError(f"Cohort export has no candidates for {missing}")


def main() -> None:
    """Prepare per-fraction candidate bundles for native selection or TRIC."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        required=True,
        type=Path,
    )
    parser.add_argument(
        "--metadata",
        required=True,
        type=Path,
    )
    parser.add_argument(
        "--output",
        required=True,
        type=Path,
    )
    args = parser.parse_args()
    splitter = CandidateSplitter(
        args.input,
        args.metadata,
        args.output,
    )
    splitter.split()


if __name__ == "__main__":
    main()
