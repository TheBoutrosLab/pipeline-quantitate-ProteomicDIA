#!/usr/bin/env python3
"""Select confident native OpenSWATH peak groups for one acquisition without alignment."""

from __future__ import annotations

import argparse
import math
from typing import TypeAlias

from OpenSWATHIO import CandidateTable, FilePath, TableRow, TSVTable

FeatureRank: TypeAlias = tuple[float, float, str]


class FeatureSelector:
    """Select confident native peak groups for one acquisition without alignment."""

    def __init__(self, threshold: float) -> None:
        if not math.isfinite(threshold) or not 0 < threshold <= 1:
            raise ValueError("Feature q-value threshold must be in (0, 1]")
        self.threshold: float = threshold

    @staticmethod
    def rank(row: TableRow) -> FeatureRank:
        """Prefer lower q-value, then higher discriminant score, then stable feature ID."""
        return float(row["m_score"]), -float(row["d_score"]), row["id"]

    def select(self, source: FilePath, mapping: FilePath, destination: FilePath) -> None:
        """Retain the best passing native feature per assay, preserving original IDs."""
        threshold = self.threshold
        fields, rows = CandidateTable.read(
            source,
            mapping,
        )
        if len({row["pipeline_run_id"] for row in rows}) != 1:
            raise ValueError("Direct feature selection requires exactly one acquisition")
        best: dict[str, tuple[FeatureRank, TableRow]] = {}
        for row in rows:
            if float(row["m_score"]) > threshold:
                continue
            assay = row["transition_group_id"]
            rank = self.rank(row)
            if assay not in best or rank < best[assay][0]:
                best[assay] = (rank, row)
        selected = [best[assay][1] for assay in sorted(best)]
        # Selection does not manufacture alignment clusters or rewrite native run IDs.
        TSVTable.write(destination, fields, selected)
        print(f"Selected {len(selected)} native features at q-value <= {threshold}")


def main() -> None:
    """Select single-acquisition features directly from the native candidate export."""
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
    parser.add_argument(
        "--qvalue",
        required=True,
        type=float,
    )
    args = parser.parse_args()
    selector = FeatureSelector(args.qvalue)
    selector.select(
        args.input,
        args.mapping,
        args.output,
    )


if __name__ == "__main__":
    main()
