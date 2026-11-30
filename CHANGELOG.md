# Changelog

All notable changes to `pipeline-quantitate-ProteomicDIA` are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Record recovered TRIC quantities and contributing fraction counts in the report, and publish target/decoy selection diagnostics before final decoy removal.
- Expose optional native `TRIC.target_fdr` seed calibration with configuration-level validation against incompatible fixed cutoffs.
- Add an optional OpenSWATH quantitation route with target-only input validation, separate target assay selection and decoy generation, separate cohort OSW merging, PyProphet scoring, and inference processes, and TRIC alignment for multi-sample cohorts within each fraction.
- Select one route with `quantitation_method`, defaulting to DIA-NN, and configure OpenMS commands, PyProphet, and TRIC through separate namespaces.
- Support nested exact-command OpenMS namespaces and generate a minimal workflow INI from explicit overrides while inheriting native executable defaults.
- Require identical fraction sets across samples and use one input-CSV sample count to choose direct native feature selection or TRIC for the entire cohort; prepare TRIC inputs only for multi-sample cohorts.
- Merge all OpenSWATH acquisitions with sample-level run IDs, distinct fraction assay IDs, shared peptide/upstream group confidence identities, and acquisition/fraction provenance tables.
- Score peak groups once across the cohort and estimate native sample-level and global peptide/protein-group confidence in separate inference processes.
- Aggregate OpenSWATH precursor quantities across fractions and calculate peptide matrices and protein-group MaxLFQ with the DIA-NN R package while retaining upstream protein groups.
- Publish cohort reports, matrices, acquisition provenance, native tool diagnostics, and checksums; retain console output through standard Nextflow task logs and add unfractionated, fractionated, and single-acquisition OpenSWATH integration cases.

### Changed

- Group OpenSWATH direct-confidence cutoffs, global identity filters, and normalization under `AggregateOpenSWATHQuantitation`.
- Match the candidate exporter to the relevant `pyprophet export tsv` CLI options and native defaults; pass pipeline overrides directly without JSON and omit unused transition/IPF/alignment filtering options.
- Group PyProphet settings under `score`, `infer-peptide`, `infer-protein`, and `export` child namespaces; support explicit negative Boolean switches and configurable candidate-export filters.
- Document every supported tool namespace in the default configuration, keeping empty optional namespaces as commented blocks.
- Refactor Python scripts into typed classes for database operations, assay registration, export, selection, and manifest writing; expand calls for readability while retaining compact function definitions and existing CLI/file contracts.
- Encapsulate SQLite connections, SQL operations, and transaction handling in `OSWDatabase`; pass database objects to assay registration and merge orchestration.
- Store peptide, protein-group, and gene IDs in one typed `entity_id_map` dictionary with a single `get_entity_id()` method.

### Fixed

- Retain TRIC-selected measurements that fail direct confidence cutoffs while enforcing global peptide/protein-group identity filters; preserve strict single-sample filtering and reject missing TRIC selection markers.
- Pass TRIC candidate rows using the shared TSV writer's `rows` argument.
- Preserve native per-fraction fragment selections, reference intensities, RT, and ion mobility; remove assay-library merge/resplit and forced reference-fragment harmonization.
- Restore acquisition identity from OSW metadata for fraction-specific TRIC and retain sample/global confidence in the final report; allow distinct fraction transition profiles during aggregation.
- Remove task-local PyProphet home overrides; the rebuilt image uses an explicit shared DuckDB extension directory.
- Omit empty optional tool namespaces so Nextflow 24.10 can load defaults before run-specific overrides are merged.
- Avoid the Nextflow 24.10 variable-tracking error when passing optional OpenSwathWorkflow settings to INI generation.
- Retain precursors with missing protein annotations through assay preparation, candidate export, and peptide quantitation; exclude them from protein inference and quantities.
- Guard optional parameter reads and remove redundant value-channel conversions to avoid Nextflow warnings.
- Point all OpenSWATH integration CSVs to the regenerated overlap-only demultiplexed E. coli fixtures, replacing stale `_indexed-*` paths in the fractionated and single-acquisition cases; inherit native window-assignment defaults.

## [1.3.2] - 2026-11-20

### Changed

- Migrate the pipeline license from GPL to BSD 3-Clause and update license documentation; shared code and third-party tools retain their respective licenses.

## [1.3.1] - 2026-11-18

### Fixed

- Use staged acquisition filenames in the DIA-NN file list to avoid crashes with long absolute paths ([#17](https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/issues/17)).
- Cap an inherited unlimited soft stack limit at 8 MiB before launching DIA-NN while preserving finite limits ([#18](https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/issues/18)).

## [1.3.0] - 2026-11-11

### Added

- Quantify fractionated DIA cohorts with fraction-specific EasyPQP libraries and publish only combined report, precursor, peptide, and protein-group quantities across fractions ([#13](https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/issues/13)).
- Publish the sample-to-acquisition table and fraction-specific DIA-NN logs with the final results.

### Changed

- Use upstream R lintr with project-specific four-space indentation while retaining the existing Python and YAML static checks.
- Preserve native DIA-NN reports for unfractionated cohorts and run cross-fraction R aggregation only when fractions are present.

## [1.2.0] - 2026-11-03

### Added

- Add optional copy staging of acquisitions and reference inputs into the task work directory, enabled in the HeLa dia-PASEF integration case.
- Add a HeLa dia-PASEF DIA-NN integration case using the original `.d` acquisition and its generated EasyPQP library.
- Accept original Bruker `.d` acquisition directories alongside mzML files and publish the sample-to-acquisition manifest ([#8](https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/issues/8)).

### Fixed

- Preserve and validate fragment type, series number, charge, and neutral loss from EasyPQP annotations in a staged DIA-NN TSV library ([#9](https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/issues/9)).

## [1.1.0] - 2026-10-22

### Added

- Support DIA-NN `.speclib` libraries, including predicted libraries with a required source FASTA and optional reannotation ([#4](https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/issues/4)).
- Support additional DIA-NN options through a `'DIA-NN'` configuration namespace with direct snake_case-to-flag mapping.
- Add an NFTest integration case for predicted libraries.

### Changed

- Use one `params.library` setting for EasyPQP TSV and DIA-NN `.speclib` inputs.
- Write DIA-NN options and mzML paths to the generated `--cfg` file to keep the invocation short.
- Set protein inference defaults by library type and warn about inconsistent FASTA or protein inference settings during configuration.

### Fixed

- Keep process logs as individual files after successful runs ([#2](https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/issues/2)).

## [1.0.0] - 2026-10-19

### Added

- Add cohort-wide DIA-NN quantification from an EasyPQP spectral library and one mzML per sample.
- Add Boutros Lab configuration, input validation, output records, and a skipped nf-test integration scaffold.
- Align DIA-NN options with FragPipe quantification, including matrix q-value, profiling, quantification, and library information flags.
- Use FragPipe’s verified trailing `--cfg filelist_diann.txt--` syntax to load cohort runs from a file while keeping the command length constant.
- Record staged mzML runs in `filelist_diann.txt` within the work directory.
- Make DIA-NN fragment interference removal configurable, disabled by default to match FragPipe.
- Publish only dataset-prefixed DIA-NN reports, `diann.log`, and `output.sha512` directly in the DIA-NN output directory.

[1.0.0]: https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/releases/tag/v1.0.0
[1.1.0]: https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/compare/v1.0.0...v1.1.0
[1.2.0]: https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/compare/v1.1.0...v1.2.0
[1.3.0]: https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/compare/v1.2.0...v1.3.0
[1.3.1]: https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/compare/v1.3.0...v1.3.1
[1.3.2]: https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/compare/v1.3.1...v1.3.2
[unreleased]: https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/compare/v1.3.2...HEAD
