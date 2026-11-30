#!/usr/bin/env python3
"""Adapt native PyProphet candidate exports exclusively for multi-run TRIC alignment."""

from __future__ import annotations

import argparse
from collections import defaultdict
from pathlib import Path

from OpenSWATHIO import CandidateTable, FilePath, TableRow, TSVTable

REQUIRED: set[str] = {
    "Sequence",
    "FullPeptideName",
    "Charge",
    "ProteinName",
    "decoy",
    "delta_rt",
    "leftWidth",
    "rightWidth",
}


class TRICInputPreparer:
    """Adapt acquisition and feature identities for multi-sample TRIC alignment."""

    @classmethod
    def prepare(cls, source: FilePath, mapping: FilePath, destination: FilePath) -> None:
        """Split acquisitions and rewrite IDs required by TRIC's global feature lookup."""
        fields, rows = CandidateTable.read(
            source=source,
            mapping=mapping,
        )
        if not REQUIRED.issubset(fields):
            raise ValueError(f"PyProphet export lacks TRIC columns: {REQUIRED - set(fields)}")
        runs = cls.group_by_run(rows)
        if len(runs) < 2:
            raise ValueError("TRIC input preparation requires multiple acquisitions")
        Path(destination).mkdir()
        for run, candidates in sorted(runs.items()):
            TSVTable.write(
                path=Path(destination) / (run + ".tsv"),
                fields=fields,
                rows=candidates,
            )

    @staticmethod
    def group_by_run(rows: list[TableRow]) -> dict[str, list[TableRow]]:
        """Keep cohort/original IDs while adapting TRIC's globally unique feature keys."""
        runs: dict[str, list[TableRow]] = defaultdict(list)
        for row in rows:
            run = row["pipeline_run_id"]
            # TRIC rewrites run_id during alignment; preserve the other provenance fields.
            row["id"] = run + "_" + row["native_feature_id"]
            row["run_id"] = run
            runs[run].append(row)
        return runs


def main() -> None:
    """Prepare per-run TRIC candidate tables without selecting or dropping peaks."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        required=True,
    )
    parser.add_argument(
        "--mapping",
        required=True,
    )
    parser.add_argument(
        "--output",
        required=True,
    )
    args = parser.parse_args()
    TRICInputPreparer.prepare(
        args.input,
        args.mapping,
        args.output,
    )


if __name__ == "__main__":
    main()
