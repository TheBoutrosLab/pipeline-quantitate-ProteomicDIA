#!/usr/bin/env python3
"""Merge native OSWs with sample runs, fraction-specific assays, and acquisition provenance.

The input manifest lists fraction libraries and their acquisition OSWs. Library
IDs are local to each fraction; experimental feature IDs are local to each OSW.
All references are remapped before inserting observations into the cohort OSW.
"""

from __future__ import annotations

import argparse
import json
import sqlite3
from collections.abc import Iterable, Iterator
from contextlib import contextmanager
from operator import itemgetter
from pathlib import Path
from types import TracebackType
from typing import Any, TypeAlias

from ExportOpenSWATHAssayMetadata import AssayMetadataExporter
from OpenSWATHIO import (
    FilePath,
    FractionInput,
    OSWAcquisitionEntry,
    precursor_key,
)

SQLRow: TypeAlias = dict[str, Any]
IDMaps: TypeAlias = dict[str, dict[int, int]]
PeptideRegistration: TypeAlias = tuple[dict[int, int], dict[int, SQLRow]]


LIBRARY_TABLES: tuple[str, ...] = (
    "GENE",
    "PEPTIDE",
    "PROTEIN",
    "PRECURSOR",
    "TRANSITION",
    "PEPTIDE_GENE_MAPPING",
    "PEPTIDE_PROTEIN_MAPPING",
    "PRECURSOR_PEPTIDE_MAPPING",
    "TRANSITION_PRECURSOR_MAPPING",
    "TRANSITION_PEPTIDE_MAPPING",
)


class OSWDatabase:
    """Own SQLite access, connection lifetime, transactions, and native OSW operations.

    Callers work with row dictionaries and database operations. Connections and
    cursors remain internal, including those used to read source acquisitions.
    """

    def __init__(self, path: FilePath, *, read_only: bool = False) -> None:
        if read_only:
            self._connection = sqlite3.connect(
                Path(path).resolve().as_uri() + "?mode=ro",
                uri=True,
            )
        else:
            self._connection = sqlite3.connect(path)
        self._connection.row_factory = sqlite3.Row

    def __enter__(self) -> OSWDatabase:
        """Keep database access within a scope that always closes its connection."""
        return self

    def __exit__(self, exc_type: type[BaseException] | None,
            exc_value: BaseException | None, traceback: TracebackType | None) -> None:
        """Commit successful work or roll back failed work, then close the connection."""
        try:
            self._connection.__exit__(exc_type, exc_value, traceback)
        finally:
            self._connection.close()

    @classmethod
    @contextmanager
    def read_only(cls, path: FilePath) -> Iterator[OSWDatabase]:
        """Yield a source database that SQLite cannot modify."""
        with cls(path, read_only=True) as database:
            yield database

    @staticmethod
    def _identifier(name: str) -> str:
        """Quote a SQLite table or column identifier read from the native schema."""
        escaped = name.replace('"', '""')
        return f'"{escaped}"'

    def iter_rows(self, table: str, *, order_by: str | None = None) -> Iterator[SQLRow]:
        """Stream native records as dictionaries without exposing SQLite cursors."""
        statement = f"SELECT * FROM {self._identifier(table)}"
        if order_by is not None:
            statement += f" ORDER BY {self._identifier(order_by)}"
        for row in self._connection.execute(statement):
            yield dict(row)

    def insert_row(self, table: str, row: SQLRow) -> None:
        """Insert a native row using named columns and bound values."""
        columns = ",".join(self._identifier(column) for column in row)
        placeholders = ",".join("?" for _ in row)
        self._connection.execute(
            f"INSERT INTO {self._identifier(table)} ({columns}) VALUES ({placeholders})",
            list(row.values()),
        )

    def precursor_peptides(self) -> dict[int, int]:
        """Read the one-to-one precursor-to-modified-peptide mapping for a fraction."""
        mapping: dict[int, int] = {}
        for row in self.iter_rows("PRECURSOR_PEPTIDE_MAPPING"):
            precursor_id = row["PRECURSOR_ID"]
            if precursor_id in mapping:
                raise ValueError("Each precursor assay must map to exactly one modified peptide")
            mapping[precursor_id] = row["PEPTIDE_ID"]
        return mapping

    def feature_tables(self) -> list[str]:
        """Discover native observation tables that must be copied into the cohort."""
        rows = self._connection.execute(
            "SELECT name FROM sqlite_master WHERE type='table' "
            "AND (name='FEATURE' OR name GLOB 'FEATURE_*') ORDER BY name"
        )
        return [row[0] for row in rows]

    def commit(self) -> None:
        """Finish pending writes before attaching or detaching an acquisition."""
        self._connection.commit()

    def schema_statements(self) -> list[str]:
        """Read native table definitions for cloning an empty output database."""
        rows = self._connection.execute(
            "SELECT sql FROM sqlite_master WHERE type='table' "
            "AND name NOT LIKE 'sqlite_%' AND sql IS NOT NULL"
        )
        return [row[0] for row in rows]

    def create_output(self, source: OSWDatabase) -> None:
        """Create empty native tables and the acquisition provenance schema."""
        # Clone native columns without copying source observations or assay rows.
        for statement in source.schema_statements():
            self._connection.execute(statement)
        for row in source.iter_rows("VERSION"):
            self.insert_row(
                "VERSION",
                row,
            )
        # Link merged features back to their acquisition, fraction, and original IDs.
        self._connection.executescript("""
            CREATE TABLE ACQUISITION (
                ID INTEGER PRIMARY KEY,
                RUN_ID INTEGER NOT NULL,
                FRACTION_ID TEXT NOT NULL,
                PIPELINE_RUN_ID TEXT NOT NULL UNIQUE,
                FILENAME TEXT NOT NULL,
                ORIGINAL_RUN_ID TEXT NOT NULL
            );
            CREATE TABLE FEATURE_ACQUISITION (
                FEATURE_ID INTEGER PRIMARY KEY,
                ACQUISITION_ID INTEGER NOT NULL,
                ORIGINAL_FEATURE_ID TEXT NOT NULL
            );
            CREATE TABLE PRECURSOR_FRACTION (
                PRECURSOR_ID INTEGER PRIMARY KEY,
                FRACTION_ID TEXT NOT NULL,
                ORIGINAL_PRECURSOR_ID INTEGER NOT NULL,
                MODIFIED_SEQUENCE TEXT NOT NULL,
                UNMODIFIED_SEQUENCE TEXT NOT NULL
            );
        """)

    def create_temp_id_mapping(self, name: str, pairs: Iterable[tuple[int, int]]) -> None:
        """Create a temporary lookup to rewrite IDs without loading feature rows."""
        self._connection.execute(f"DROP TABLE IF EXISTS temp.{name}")
        self._connection.execute(
            f"CREATE TEMP TABLE {name} (OLD_ID INTEGER PRIMARY KEY, NEW_ID INTEGER)"
        )
        self._connection.executemany(
            f"INSERT INTO {name} VALUES (?,?)",
            pairs,
        )

    def copy_features(self, tables: list[str], sample_id: int) -> None:
        """Copy every native feature column while remapping its relational identifiers."""
        mapping_columns = {
            "ID": "feature_map",
            "FEATURE_ID": "feature_map",
            "PRECURSOR_ID": "precursor_map",
            "TRANSITION_ID": "transition_map",
        }
        for table in tables:
            columns = [
                row[1] for row in self._connection.execute(f"PRAGMA main.table_info({table})")
            ]
            expressions = []
            for column in columns:
                # Collapse acquisitions to sample runs and rewrite only relational IDs.
                if column == "RUN_ID":
                    expression = str(sample_id)
                elif column in mapping_columns and (column != "ID" or table == "FEATURE"):
                    mapping = mapping_columns[column]
                    expression = (
                        f"(SELECT NEW_ID FROM {mapping} WHERE OLD_ID=s.{self._identifier(column)})"
                    )
                else:
                    expression = f"s.{self._identifier(column)}"
                expressions.append(expression)
            # Copy measured values directly in SQLite without loading feature rows.
            selected = ",".join(expressions)
            self._connection.execute(
                f"INSERT INTO main.{self._identifier(table)} "
                f"SELECT {selected} FROM acquisition.{self._identifier(table)} s"
            )

    def merge_acquisition(self, entry: OSWAcquisitionEntry, sample_id: int,
            acquisition_id: int, feature_offset: int, *, tables: list[str]) -> int:
        """Append one acquisition with unique feature IDs and original-file provenance."""
        self._connection.execute(
            "ATTACH DATABASE ? AS acquisition",
            (str(Path(entry["osw"]).resolve()),),
        )
        # Each input OSW represents one acquisition; retain its original run identity.
        original_runs = self._connection.execute("SELECT ID FROM acquisition.RUN").fetchall()
        if len(original_runs) != 1:
            raise ValueError(f"Expected one acquisition in {entry['osw']}")
        self.insert_row(
            "ACQUISITION",
            {
                "ID": acquisition_id,
                "RUN_ID": sample_id,
                "FRACTION_ID": entry["fraction_id"],
                "PIPELINE_RUN_ID": entry["run_id"],
                "FILENAME": entry["acquisition"],
                "ORIGINAL_RUN_ID": str(original_runs[0][0]),
            },
        )
        # Allocate cohort feature IDs even when source IDs are sparse or reused.
        self._connection.execute("DROP TABLE IF EXISTS temp.feature_map")
        self._connection.execute(
            "CREATE TEMP TABLE feature_map (OLD_ID INTEGER PRIMARY KEY, "
            "NEW_ID INTEGER UNIQUE NOT NULL)"
        )
        self._connection.execute(
            "INSERT INTO feature_map SELECT ID, ? + ROW_NUMBER() OVER (ORDER BY ID) "
            "FROM acquisition.FEATURE",
            (feature_offset,),
        )
        count = self._connection.execute("SELECT COUNT(*) FROM feature_map").fetchone()[0]
        self.copy_features(
            tables,
            sample_id,
        )
        # Keep the reverse lookup from each merged feature to its source feature.
        self._connection.execute(
            "INSERT INTO FEATURE_ACQUISITION "
            "SELECT NEW_ID, ?, CAST(OLD_ID AS TEXT) FROM feature_map",
            (acquisition_id,),
        )
        # Finish reads and writes involving the attached source before detaching it.
        self._connection.commit()
        self._connection.execute("DETACH DATABASE acquisition")
        return feature_offset + count

    def validate_fraction_library(self, reference: FilePath) -> None:
        """Require samples of one fraction to use exactly the same prepared library."""
        self._connection.execute(
            "ATTACH DATABASE ? AS reference",
            (str(Path(reference).resolve()),),
        )
        # Compare both directions so missing and extra assay rows are both rejected.
        for table in LIBRARY_TABLES:
            for left, right in (("acquisition", "reference"), ("reference", "acquisition")):
                mismatch = self._connection.execute(
                    f"SELECT * FROM {left}.{table} EXCEPT SELECT * FROM {right}.{table} LIMIT 1"
                ).fetchone()
                if mismatch:
                    raise ValueError(f"Inconsistent {table} within a fraction")
        self._connection.execute("DETACH DATABASE reference")

    def validate_acquisition(self, source: FilePath, reference: FilePath) -> None:
        """Check one acquisition against the prepared library of its fraction."""
        self._connection.execute(
            "ATTACH DATABASE ? AS acquisition",
            (str(Path(source).resolve()),),
        )
        self.validate_fraction_library(reference)
        self._connection.execute("DETACH DATABASE acquisition")


class AssayRegistry:
    """Allocate cohort IDs while retaining native fraction assay definitions."""

    def __init__(self, database: OSWDatabase, decoy_tag: str) -> None:
        self.database: OSWDatabase = database
        self.decoy_tag: str = decoy_tag
        # Look up IDs by table, annotation name, then decoy flag (0=target, 1=decoy).
        self.entity_id_map: dict[str, dict[str, dict[int, int]]] = {
            "PEPTIDE": {},
            "PROTEIN": {},
            "GENE": {},
        }
        # Each native table has its own cohort ID sequence.
        self.counts: dict[str, int] = {
            "PEPTIDE": 0,
            "PROTEIN": 0,
            "GENE": 0,
            "PRECURSOR": 0,
            "TRANSITION": 0,
        }
        self.peptide_groups: dict[int, str] = {}
        self.gene_links: set[tuple[tuple[str, int], ...]] = set()

    def get_entity_id(self, table: str, name: str, decoy: int, source_row: SQLRow) -> int:
        """Reuse a cohort ID or insert the first row for this name and target/decoy status."""
        entity_ids = self.entity_id_map[table].setdefault(name, {})
        if decoy not in entity_ids:
            self.counts[table] += 1
            entity_ids[decoy] = self.counts[table]
            self.database.insert_row(
                table,
                dict(source_row, ID=entity_ids[decoy]),
            )
        return entity_ids[decoy]

    def register_fraction_assay(self, table: str, fraction: str,
            row: SQLRow, peptide: SQLRow | None = None) -> int:
        """Allocate a distinct assay ID, even for chemically identical precursors."""
        self.counts[table] += 1
        new_id = self.counts[table]
        original = row["ID"]
        self.database.insert_row(
            table,
            dict(
                row,
                ID=new_id,
                TRAML_ID=f"{fraction}|{row['TRAML_ID']}",
            ),
        )
        # Preserve the actual fraction sequence, including independently shuffled decoys.
        if table == "PRECURSOR":
            self.database.insert_row(
                "PRECURSOR_FRACTION",
                {
                    "PRECURSOR_ID": new_id,
                    "FRACTION_ID": fraction,
                    "ORIGINAL_PRECURSOR_ID": original,
                    "MODIFIED_SEQUENCE": peptide["MODIFIED_SEQUENCE"],
                    "UNMODIFIED_SEQUENCE": peptide["UNMODIFIED_SEQUENCE"],
                },
            )
        return new_id

    def protein_group(self, peptide_id: int, group: str, decoy: int) -> None:
        """Keep upstream groups intact rather than reinferring their membership."""
        if peptide_id in self.peptide_groups:
            if self.peptide_groups[peptide_id] != group:
                raise ValueError("Conflicting upstream group for a shared modified peptide")
            return
        self.peptide_groups[peptide_id] = group
        # Unassigned peptides remain available for peptide quantities without a protein link.
        if not group:
            return
        protein_id = self.get_entity_id(
            table="PROTEIN",
            name=group,
            decoy=decoy,
            source_row={
                "PROTEIN_ACCESSION": self.decoy_tag + group if decoy else group,
                "DECOY": decoy,
            },
        )
        self.database.insert_row(
            "PEPTIDE_PROTEIN_MAPPING",
            {
                "PEPTIDE_ID": peptide_id,
                "PROTEIN_ID": protein_id,
            },
        )

    def register_peptides(self, source: OSWDatabase, precursors: list[SQLRow],
            peptides: dict[int, int], target_rows: dict[str, SQLRow]) -> PeptideRegistration:
        """Pair decoy confidence units across fractions without altering their assays.

        Independent native shuffles can produce different decoy sequences for
        the same target. They must compete over the same fractions as that target
        during global inference. PEPTIDE uses one representative decoy sequence;
        PRECURSOR_FRACTION retains each assay's actual sequence for export.
        """
        rows = {row["ID"]: row for row in source.iter_rows("PEPTIDE")}
        mapping: dict[int, int] = {}
        for precursor in precursors:
            original_id = peptides[precursor["ID"]]
            target = precursor
            if precursor["DECOY"]:
                target = target_rows[precursor["TRAML_ID"].removeprefix(self.decoy_tag)]
            # Key decoy confidence by its paired target; keep the actual decoy row below.
            sequence = rows[peptides[target["ID"]]]["MODIFIED_SEQUENCE"]
            new_id = self.get_entity_id(
                table="PEPTIDE",
                name=sequence,
                decoy=precursor["DECOY"],
                source_row=rows[original_id],
            )
            if original_id in mapping and mapping[original_id] != new_id:
                raise ValueError("A source decoy peptide maps to multiple target identities")
            mapping[original_id] = new_id
        # Retain native peptide rows that are not referenced by a precursor assay.
        for original_id, row in rows.items():
            if original_id not in mapping:
                mapping[original_id] = self.get_entity_id(
                    table="PEPTIDE",
                    name=row["MODIFIED_SEQUENCE"],
                    decoy=row["DECOY"],
                    source_row=row,
                )
        return mapping, rows

    def copy_mappings(self, source: OSWDatabase, maps: IDMaps) -> None:
        """Rewrite assay mappings, deduplicating links between shared peptide/gene rows."""
        for table in (
            "PRECURSOR_PEPTIDE_MAPPING",
            "TRANSITION_PRECURSOR_MAPPING",
            "TRANSITION_PEPTIDE_MAPPING",
            "PEPTIDE_GENE_MAPPING",
        ):
            for record in source.iter_rows(table):
                # Resolve each foreign key through the map for its referenced annotation or assay.
                row = {
                    column: maps[column.removesuffix("_ID")][value]
                    for column, value in record.items()
                }
                # Shared peptides and genes can produce the same link in several fractions.
                if table == "PEPTIDE_GENE_MAPPING":
                    link = tuple(row.items())
                    if link in self.gene_links:
                        continue
                    self.gene_links.add(link)
                self.database.insert_row(table, row)

    def add_fraction(self, source: OSWDatabase, fraction: str, library: FilePath) -> IDMaps:
        """Register native fraction assays with shared target/paired-decoy confidence IDs."""
        # Use upstream TSV protein groups alongside the native OSW assay definitions.
        targets, _ = AssayMetadataExporter.source_metadata(library)
        records = list(source.iter_rows("PRECURSOR", order_by="ID"))
        peptides = source.precursor_peptides()
        target_rows = {row["TRAML_ID"]: row for row in records if not row["DECOY"]}
        peptide_ids, peptide_rows = self.register_peptides(
            source,
            records,
            peptides,
            target_rows,
        )
        maps = {
            "PEPTIDE": peptide_ids,
            "GENE": {},
            "PRECURSOR": {},
        }
        # Reuse shared biological IDs, but allocate fresh precursor IDs for this fraction.
        for row in source.iter_rows("GENE", order_by="ID"):
            maps["GENE"][row["ID"]] = self.get_entity_id(
                table="GENE",
                name=row["GENE_NAME"],
                decoy=row["DECOY"],
                source_row=row,
            )
        for row in records:
            peptide = peptide_rows[peptides[row["ID"]]]
            new_id = self.register_fraction_assay(
                "PRECURSOR",
                fraction,
                row,
                peptide,
            )
            maps["PRECURSOR"][row["ID"]] = new_id
            target = row
            if row["DECOY"]:
                target = target_rows[row["TRAML_ID"].removeprefix(self.decoy_tag)]
            # Both target and decoy assays inherit the paired target's upstream group.
            target_peptide = peptide_rows[peptides[target["ID"]]]
            key = precursor_key(
                target_peptide["MODIFIED_SEQUENCE"],
                target["CHARGE"],
            )
            self.protein_group(
                peptide_ids[peptides[row["ID"]]],
                targets[key],
                row["DECOY"],
            )
        # Register transitions before rewriting all assay mapping tables.
        maps["TRANSITION"] = {
            row["ID"]: self.register_fraction_assay(
                "TRANSITION",
                fraction,
                row,
            )
            for row in source.iter_rows("TRANSITION", order_by="ID")
        }
        self.copy_mappings(
            source,
            maps,
        )
        return maps


class OSWMerger:
    """Coordinate sample identities, fraction assays, acquisition merging, and exports."""

    def __init__(self, entries: list[FractionInput], output: Path,
            metadata: Path, decoy_tag: str = "DECOY_") -> None:
        self.entries: list[FractionInput] = entries
        self.output: Path = output
        self.metadata: Path = metadata
        self.decoy_tag: str = decoy_tag

    def prepare_inputs(self) -> tuple[list[OSWAcquisitionEntry], dict[str, int]]:
        """Keep deterministic sample IDs and reject duplicate fraction/acquisition pairs."""
        self.entries.sort(key=itemgetter("fraction_id"))
        if not self.entries or len({row["fraction_id"] for row in self.entries}) != len(
            self.entries
        ):
            raise ValueError("Empty or duplicate fraction mapping")
        acquisitions: list[OSWAcquisitionEntry] = [
            {
                **item, "fraction_id": row["fraction_id"],
            }
            for row in self.entries
            for item in row["acquisitions"]
        ]
        # All fractions of one biological sample share a deterministic cohort RUN.ID.
        names = sorted({item["sample_name"] for item in acquisitions})
        samples = {
            name: index
            for index, name in enumerate(names, start=1)
        }
        pairs = {(item["sample_name"], item["fraction_id"]) for item in acquisitions}
        if len(pairs) != len(acquisitions):
            raise ValueError("Duplicate sample/fraction acquisition")
        return acquisitions, samples

    def merge(self) -> None:
        """Build the cohort database before writing its portable metadata bundle."""
        acquisitions, samples = self.prepare_inputs()
        # The first acquisition supplies the native schema, not the cohort's assay IDs.
        first = acquisitions[0]["osw"]
        with OSWDatabase.read_only(first) as source, OSWDatabase(self.output) as database:
            database.create_output(source)
            tables = source.feature_tables()
            for name, sample_id in samples.items():
                row = {
                    "ID": sample_id,
                    "FILENAME": name,
                }
                database.insert_row("RUN", row)
            self.merge_fractions(
                database=database,
                samples=samples,
                tables=tables,
            )
        # Export sidecars only after the merged database has been committed and closed.
        self.write_metadata(acquisitions)
        print(f"Merged {len(acquisitions)} acquisitions into {len(samples)} sample runs")

    def merge_fractions(self, database: OSWDatabase,
            samples: dict[str, int], tables: list[str]) -> None:
        """Register each fraction once, then copy its acquisitions with those ID maps."""
        # One registry spans every fraction so shared identities retain the same IDs.
        registry = AssayRegistry(database, self.decoy_tag)
        offset = 0
        acquisition_id = 0
        for fraction in self.entries:
            records = sorted(
                fraction["acquisitions"],
                key=itemgetter("sample_name"),
            )
            # Register the fraction library once; validate all its samples against it.
            reference = records[0]["osw"]
            with OSWDatabase.read_only(reference) as library:
                maps = registry.add_fraction(
                    library,
                    fraction["fraction_id"],
                    fraction["library"],
                )
            # Reuse these source-assay -> cohort-assay lookups for every sample here.
            database.create_temp_id_mapping(
                "precursor_map",
                maps["PRECURSOR"].items(),
            )
            database.create_temp_id_mapping(
                "transition_map",
                maps["TRANSITION"].items(),
            )
            # Persist registered assays before attaching acquisition databases for copying.
            database.commit()
            for record in records:
                acquisition_id += 1
                database.validate_acquisition(
                    record["osw"],
                    reference,
                )
                acquisition = {
                    **record,
                    "fraction_id": fraction["fraction_id"],
                }
                # Carry the feature-ID offset forward across all samples and fractions.
                offset = database.merge_acquisition(
                    acquisition,
                    samples[record["sample_name"]],
                    acquisition_id,
                    offset,
                    tables=tables,
                )
        database.commit()

    def write_metadata(self, acquisitions: list[OSWAcquisitionEntry]) -> None:
        """Export actual assay sequences and original acquisition paths per fraction."""
        self.metadata.mkdir()
        # Downstream exports use this mapping to recover acquisition-level run identities.
        fields = ("run_id", "sample_name", "fraction_id", "acquisition")
        fractions = [
            {
                "fraction_id": entry["fraction_id"],
                "acquisitions": [
                    {key: item[key] for key in fields}
                    for item in acquisitions
                    if item["fraction_id"] == entry["fraction_id"]
                ],
            }
            for entry in self.entries
        ]
        manifest = self.metadata / "fractions.json"
        manifest.write_text(
            json.dumps(
                fractions,
                indent=2,
            )
            + "\n"
        )
        # Export actual fraction assay sequences rather than representative shared decoys.
        for fraction in self.entries:
            AssayMetadataExporter.export_metadata(
                fraction["library"],
                self.output,
                self.metadata / f"{fraction['fraction_id']}-assays.tsv",
                fraction["fraction_id"],
            )


def main() -> None:
    """Parse fraction/acquisition inputs and write the sample-aware cohort database."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--entries",
        required=True,
        type=Path,
    )
    parser.add_argument(
        "--output",
        required=True,
        type=Path,
    )
    parser.add_argument(
        "--metadata",
        required=True,
        type=Path,
    )
    parser.add_argument(
        "--decoy-tag",
        default="DECOY_",
    )
    args = parser.parse_args()
    text = args.entries.read_text(encoding="utf-8")
    entries: list[FractionInput] = json.loads(text)
    merger = OSWMerger(
        entries=entries,
        output=args.output,
        metadata=args.metadata,
        decoy_tag=args.decoy_tag,
    )
    merger.merge()


if __name__ == "__main__":
    main()
