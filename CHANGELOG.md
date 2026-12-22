# Changelog

All notable changes to `pipeline-quantitate-ProteomicDIA` are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Changed

- Update release action to use GitHub App

## [2.0.2] - 2026-12-03

### Changed

- Rename OpenSWATH `.peptide_matrix.tsv` to `.stripped_peptide_matrix.tsv`, `.coverage.tsv` to `.fraction_coverage.tsv`, and coverage `Precursors` to `Precursors.Observed`; downstream importers must use the new names ([#30](https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/issues/30)).
- Use filenames in both workflows' acquisition manifests; move OpenSWATH's resolved paths to the additional `acquisition_path` column while retaining its other coverage/provenance fields. Match acquisitions between workflows using `sample_name` and `fraction_id`.

### Removed

- Remove the standalone synthetic DIA-NN aggregation regression case and its fixtures; retain the existing nf-test integration cases.

## [2.0.1] - 2026-12-01

### Fixed

- Read DIA-NN protein annotations and report identifiers as text, preserving leading zeros and allowing entirely blank protein names when aggregating fractionated reports ([#27](https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/issues/27)).

## [2.0.0] - 2026-11-30

### Added

- Add a selectable OpenSWATH quantitation route alongside DIA-NN, with target-only EasyPQP validation, per-fraction assay selection and decoy generation, and one OpenSwathWorkflow invocation per acquisition.
- Merge acquisition OSWs with sample-level run IDs, distinct fraction assay IDs, shared peptide/upstream protein-group confidence identities, and acquisition provenance; score once across the cohort and estimate sample-level and global confidence with PyProphet.
- Align multiple samples with TRIC within each fraction, retain globally confident alignment-supported measurements with recovery flags, and support optional native seed FDR calibration; use direct feature selection for single-sample cohorts.
- Publish cohort reports and matrices with fraction-specific precursor/peptide quantities, sample-level protein-group MaxLFQ and top-three quantities, acquisition mappings, selection/coverage diagnostics, native QC outputs, and checksums; retain peptides without protein annotations for precursor/peptide quantitation.
- Configure OpenMS tools through nested exact-command namespaces, PyProphet through subcommand namespaces, and TRIC and R reporting separately; inherit unspecified native defaults and generate an override INI only when configured.
- Add unfractionated, fractionated, and single-acquisition OpenSWATH integration cases using demultiplexed E. coli fixtures, with configuration/output documentation and an updated workflow diagram.

### Changed

- Require matching fraction sets across all samples and select exactly one quantitation route through `quantitation_method`, defaulting to DIA-NN.
- Add protein accession annotations to both custom protein-group matrices and retain available native protein names in the DIA-NN aggregation; write missing values as empty TSV fields in both custom routes.
- Remove the unused EasyPQP preparation module and document both quantitation methods in the README introduction.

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
[2.0.0]: https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/compare/v1.3.2...v2.0.0
[2.0.1]: https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/compare/v2.0.0...v2.0.1
[2.0.2]: https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/compare/v2.0.1...v2.0.2
[unreleased]: https://github.com/TheBoutrosLab/pipeline-quantitate-ProteomicDIA/compare/v2.0.2...HEAD
