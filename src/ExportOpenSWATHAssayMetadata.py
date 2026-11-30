#!/usr/bin/env python3
"""Export stable target metadata from an OpenMS PQP using upstream EasyPQP annotations."""

from __future__ import annotations

import argparse
import json
import sqlite3
from pathlib import Path

from OpenSWATHIO import FilePath, TSVTable, precursor_key


class AssayMetadataExporter:
    """Read upstream protein groups and export actual native fraction assay annotations."""

    @staticmethod
    def source_metadata(path: FilePath) -> tuple[dict[str, str], bool]:
        """Preserve upstream group labels, including unassigned target precursors.

        Blank ProteinId values are valid for precursor/peptide quantitation. They do
        not define a protein group and must not acquire one during registry creation.
        Conflicting labels for the same precursor remain an input error.
        """
        fields, rows = TSVTable.read(path)
        required = {"ModifiedPeptideSequence", "PrecursorCharge", "ProteinId"}
        if not rows or not required.issubset(fields):
            raise ValueError("EasyPQP library lacks target peptide/protein annotations")
        decoy_column = next(
            (key for key in fields if key.strip().lower() in {"decoy", "is_decoy"}),
            None,
        )
        targets: dict[str, str] = {}
        has_decoys = False
        for row in rows:
            decoy = row[decoy_column].strip().lower() if decoy_column else "0"
            if decoy not in ("0", "0.0", "1", "1.0", "false", "true"):
                raise ValueError(f"Invalid decoy indicator: {decoy}")
            if decoy in ("1", "1.0", "true"):
                has_decoys = True
                continue
            key = precursor_key(
                row["ModifiedPeptideSequence"],
                row["PrecursorCharge"],
            )
            members = {value.strip() for value in row["ProteinId"].split(";") if value.strip()}
            group = ";".join(sorted(members))
            if key in targets and targets[key] != group:
                raise ValueError(
                    f"Conflicting upstream protein groups for {key}: "
                    f"{targets[key]!r} versus {group!r}"
                )
            targets[key] = group
        if not targets:
            raise ValueError("Library contains no targets")
        return targets, has_decoys

    @classmethod
    def export_metadata(cls, source: FilePath, pqp: FilePath,
            output: FilePath, fraction: str | None = None) -> None:
        """Map PQP numeric IDs to stable precursors and quantify-transition signatures."""
        targets, _ = cls.source_metadata(source)
        connection = sqlite3.connect(
            f"file:{Path(pqp).resolve()}?mode=ro",
            uri=True,
        )
        query = """
            SELECT p.ID, p.CHARGE, p.DECOY, pep.MODIFIED_SEQUENCE, pep.UNMODIFIED_SEQUENCE
            FROM PRECURSOR p
            JOIN PRECURSOR_PEPTIDE_MAPPING m ON m.PRECURSOR_ID = p.ID
            JOIN PEPTIDE pep ON pep.ID = m.PEPTIDE_ID
            ORDER BY p.ID
        """
        if fraction is not None:
            query = query.replace(
                "pep.MODIFIED_SEQUENCE",
                "f.MODIFIED_SEQUENCE",
            )
            query = query.replace(
                "pep.UNMODIFIED_SEQUENCE",
                "f.UNMODIFIED_SEQUENCE",
            )
            query = query.replace(
                "ORDER BY p.ID",
                "JOIN PRECURSOR_FRACTION f ON p.ID=f.PRECURSOR_ID ORDER BY p.ID",
            )
            query = query.replace(
                "ORDER BY p.ID",
                "WHERE p.ID IN (SELECT PRECURSOR_ID FROM PRECURSOR_FRACTION "
                "WHERE FRACTION_ID=?) ORDER BY p.ID",
            )
        rows: list[dict[str, object]] = []
        seen: set[int] = set()
        seen_precursors: set[tuple[int, str]] = set()
        records = connection.execute(
            query,
            (fraction,) if fraction is not None else (),
        )
        for (
            identifier,
            charge,
            decoy,
            modified,
            stripped,
        ) in records:
            key = precursor_key(
                modified,
                charge,
            )
            if identifier in seen:
                raise ValueError(f"Ambiguous PQP peptide mapping: {identifier}")
            seen.add(identifier)
            if (decoy, key) in seen_precursors:
                raise ValueError(f"Multiple assays represent the same precursor: {key}")
            seen_precursors.add((decoy, key))
            if not decoy and key not in targets:
                raise ValueError(f"Assay no longer matches upstream peptide identity: {key}")
            fragments = connection.execute(
                """
                SELECT t.TYPE, t.ORDINAL, t.CHARGE, t.ANNOTATION, t.PRODUCT_MZ
                FROM TRANSITION t JOIN TRANSITION_PRECURSOR_MAPPING m ON t.ID=m.TRANSITION_ID
                WHERE m.PRECURSOR_ID=? AND t.DETECTING=1
                ORDER BY t.TYPE, t.ORDINAL, t.CHARGE, t.ANNOTATION, t.PRODUCT_MZ
            """,
                (identifier,),
            ).fetchall()
            if not fragments:
                raise ValueError(f"No detecting transitions for {key}")
            signature = json.dumps(
                [
                    list(f[:4])
                    + [
                        round(f[4], 5)
                    ]
                    for f in fragments
                ]
            )
            rows.append(
                {
                    "transition_group_id": str(identifier),
                    "precursor_id": key,
                    "modified_sequence": modified,
                    "stripped_sequence": stripped,
                    "charge": charge,
                    "protein_group": targets.get(
                        key,
                        "",
                    ),
                    "decoy": decoy,
                    "transition_signature": signature,
                }
            )
        connection.close()
        if not rows or not any(r["decoy"] for r in rows) or all(r["decoy"] for r in rows):
            raise ValueError("Prepared assays must contain both targets and decoys")
        TSVTable.write(
            output,
            list(rows[0]),
            rows,
        )


def main() -> None:
    """Export metadata from the final target/decoy PQP."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--library",
        required=True,
    )
    parser.add_argument(
        "--pqp",
        required=True,
    )
    parser.add_argument(
        "--output",
        required=True,
    )
    args = parser.parse_args()
    AssayMetadataExporter.export_metadata(
        args.library,
        args.pqp,
        args.output,
    )


if __name__ == "__main__":
    main()
