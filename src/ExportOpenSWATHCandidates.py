#!/usr/bin/env python3
"""Export native PyProphet candidates while retaining peptides without protein labels.

PyProphet 3.0.15's legacy exporter uses inner joins for protein names and protein
confidence, dropping unmapped peptides even with loose export cutoffs. Reuse its
reader, quantity calculations, peptide confidence, and TSV writer, adapting protein
joins and restoring acquisition identity to preserve unassigned observations.
No inference scores are invented or recalculated here. This adapter targets the
pinned PyProphet export API.
"""

from __future__ import annotations

import argparse
import sqlite3
from pathlib import Path

import pandas as pd
from pyprophet._config import ExportIOConfig
from pyprophet.io.export.osw import OSWReader, OSWWriter

from OpenSWATHIO import FilePath


# The public reader API is inherited; this adapter overrides only internal joins.
class CandidateReader(OSWReader):  # pylint: disable=too-few-public-methods
    """Retain native feature rows when optional protein annotations are absent."""

    def _add_protein_data(self, data: pd.DataFrame, con: sqlite3.Connection) -> pd.DataFrame:
        """Attach the native protein-name aggregation using a left join."""
        proteins = pd.read_sql_query(
            """
            SELECT PEPTIDE_ID AS id_peptide,
                   GROUP_CONCAT(PROTEIN.PROTEIN_ACCESSION,';') AS ProteinName
            FROM PEPTIDE_PROTEIN_MAPPING
            INNER JOIN PROTEIN ON PEPTIDE_PROTEIN_MAPPING.PROTEIN_ID=PROTEIN.ID
            GROUP BY PEPTIDE_ID
        """,
            con,
        )
        result = data.merge(
            proteins,
            on="id_peptide",
            how="left",
            validate="many_to_one",
        )
        result["ProteinName"] = result["ProteinName"].fillna("")
        return result

    def _add_protein_error_data(self, data: pd.DataFrame,
            con: sqlite3.Connection, cfg: ExportIOConfig) -> pd.DataFrame:
        """Attach sample/global confidence without dropping protein-unassigned peptides."""
        for context, suffix in (("experiment-wide", "experiment_wide"), ("global", "global")):
            run_column = "RUN_ID AS id_run," if context != "global" else ""
            group_columns = "RUN_ID, PEPTIDE_ID" if context != "global" else "PEPTIDE_ID"
            column = f"m_score_protein_{suffix}"
            confidence = pd.read_sql_query(
                f"""
                SELECT {run_column} PEPTIDE_ID AS id_peptide, MIN(QVALUE) AS {column}
                FROM PEPTIDE_PROTEIN_MAPPING
                JOIN SCORE_PROTEIN
                    ON PEPTIDE_PROTEIN_MAPPING.PROTEIN_ID=SCORE_PROTEIN.PROTEIN_ID
                WHERE CONTEXT=? GROUP BY {group_columns}
            """,
                con,
                params=(context,),
            )
            keys = ["id_run", "id_peptide"] if context != "global" else ["id_peptide"]
            data = data.merge(
                confidence,
                on=keys,
                how="left",
                validate="many_to_one",
            )
        values = data["m_score_protein_global"]
        return data.loc[values.isna() | (values < cfg.max_global_protein_qvalue)]


class CandidateExporter:
    """Export native quantities/confidence and restore original acquisition identity."""

    def __init__(self, infile: FilePath, outfile: FilePath | None, *,
            transition_quantification: bool, max_rs_peakgroup_qvalue: float,
            max_global_peptide_qvalue: float, max_global_protein_qvalue: float) -> None:
        # Mirror export tsv's output naming when no explicit destination is supplied.
        output = Path(outfile) if outfile is not None else Path(infile).with_suffix(".tsv")
        self.config: ExportIOConfig = ExportIOConfig(
            infile=str(infile),
            outfile=str(output),
            subsample_ratio=1.0,
            level="export",
            context="export",
            export_format="legacy_merged",
            out_type="tsv",
            transition_quantification=transition_quantification,
            max_rs_peakgroup_qvalue=max_rs_peakgroup_qvalue,
            max_global_peptide_qvalue=max_global_peptide_qvalue,
            max_global_protein_qvalue=max_global_protein_qvalue,
            ipf="disable",
            peptide=True,
            protein=True,
            use_alignment=False,
            exclude_decoys=False,
        )

    @staticmethod
    def restore_acquisitions(data: pd.DataFrame, osw: FilePath) -> pd.DataFrame:
        """Retain sample confidence while restoring actual acquisition identity for TRIC.

        Cohort FEATURE.ID remains the merged peak-group identifier. Its original
        acquisition-local ID is retained separately, without converting it to float.
        """
        with sqlite3.connect(osw) as connection:
            provenance = pd.read_sql_query(
                """
                SELECT CAST(f.FEATURE_ID AS TEXT) AS id,
                       f.ORIGINAL_FEATURE_ID AS native_feature_id,
                       a.ID AS acquisition_id, a.PIPELINE_RUN_ID AS pipeline_run_id,
                       a.FRACTION_ID AS fraction_id, a.FILENAME AS acquisition,
                       r.FILENAME AS sample_name,
                       p.MODIFIED_SEQUENCE AS assay_modified_sequence,
                       p.UNMODIFIED_SEQUENCE AS assay_sequence
                FROM FEATURE_ACQUISITION f
                JOIN ACQUISITION a ON f.ACQUISITION_ID=a.ID
                JOIN RUN r ON a.RUN_ID=r.ID
                JOIN FEATURE feature ON f.FEATURE_ID=feature.ID
                JOIN PRECURSOR_FRACTION p ON feature.PRECURSOR_ID=p.PRECURSOR_ID
            """,
                connection,
            )
        data["id"] = data["id"].astype(str)
        data = data.merge(
            provenance,
            on="id",
            how="left",
            validate="one_to_one",
        )
        if data["pipeline_run_id"].isna().any():
            raise ValueError("Scored candidate has no acquisition provenance")
        data["cohort_feature_id"] = data["id"]
        data["sample_run_id"] = data["run_id"]
        data["run_id"] = data["acquisition_id"]
        data["filename"] = data["acquisition"]
        data["FullPeptideName"] = data.pop("assay_modified_sequence")
        data["Sequence"] = data.pop("assay_sequence")
        return data

    def export(self) -> None:
        """Retain alternatives and decoys for later single-run selection or TRIC."""
        reader = CandidateReader(self.config)
        data = reader.read()
        data = self.restore_acquisitions(
            data,
            self.config.infile,
        )
        writer = OSWWriter(self.config)
        writer.export_results(data)
        print(
            f"Exported {len(data)} candidates; unassigned peptides retain blank protein confidence"
        )


def main() -> None:
    """Expose the relevant pyprophet export tsv options using their native CLI names."""
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
        epilog=(
            "Fixed workflow behavior: legacy_merged TSV; peptide/protein confidence included; "
            "decoys retained; IPF and native alignment recovery disabled; acquisition "
            "provenance restored; protein-unassigned peptides retained."
        ),
    )
    parser.add_argument(
        "--in",
        dest="infile",
        required=True,
        type=Path,
        help="Scored/inferred OSW with the pipeline's acquisition and fraction mappings",
    )
    parser.add_argument(
        "--out",
        dest="outfile",
        type=Path,
        help="Output TSV; when omitted, replace the input extension with .tsv",
    )
    parser.add_argument(
        "--transition_quantification",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Append aggregated fragment-level quantification columns",
    )
    parser.add_argument(
        "--max_rs_peakgroup_qvalue",
        type=float,
        default=ExportIOConfig.max_rs_peakgroup_qvalue,
        help="Maximum run-specific peak-group q-value for export",
    )
    parser.add_argument(
        "--max_global_peptide_qvalue",
        type=float,
        default=ExportIOConfig.max_global_peptide_qvalue,
        help="Maximum global peptide q-value for export",
    )
    parser.add_argument(
        "--max_global_protein_qvalue",
        type=float,
        default=ExportIOConfig.max_global_protein_qvalue,
        help="Maximum global protein q-value; protein-unassigned peptides remain included",
    )
    args = parser.parse_args()
    if not args.infile.is_file():
        parser.error(f"Input OSW does not exist or is not a file: {args.infile}")
    exporter = CandidateExporter(
        infile=args.infile,
        outfile=args.outfile,
        transition_quantification=args.transition_quantification,
        max_rs_peakgroup_qvalue=args.max_rs_peakgroup_qvalue,
        max_global_peptide_qvalue=args.max_global_peptide_qvalue,
        max_global_protein_qvalue=args.max_global_protein_qvalue,
    )
    exporter.export()


if __name__ == "__main__":
    main()
