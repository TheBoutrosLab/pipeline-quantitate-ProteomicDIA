# DIA-NN nf-test integration cases

Four cases are defined:

- `test-integration-DIANN-fractionated` quantifies two E. coli samples across fractions F1–F3 using the annotated EasyPQP cohort library produced by `generate-ProteomicSpectralLibrary-1.1.0`. Its CSV lives beside the test config and uses `$TEST_DATA_DIR` paths.
- `test-integration-DIANN-bruker` quantifies the original HeLa dia-PASEF `.d` acquisition against its generated EasyPQP TSV library. Its CSV lives beside the test config and points to the `.d` directory under `$TEST_DATA_DIR`. This case enables `copy_inputs_to_work` to read the acquisition from local scratch.
- `test-integration-DIANN-predicted` quantifies E. coli mzML files against a predicted `.speclib` and its source FASTA.
- `test-integration-DIANN` uses an E. coli EasyPQP TSV and remains skipped.

The fractionated, Bruker, and predicted cases run when selected. These integration cases do not bundle raw data or separate nf-test assertions; each case relies on the pipeline's checks for a nonempty DIA-NN main report and, for TSV input, recognized fragment types, charges, and neutral losses. Set `TEST_DATA_DIR` in `.env` (copied from `.env-template`) to the directory containing the test data. The Bruker and fractionated cases require the completed spectral-library outputs at the paths in their test configs.

Inside a Slurm job, run `bash test/run-nftest.sh test-integration-DIANN-bruker`. The runner writes outputs and work files under `/scratch/$SLURM_JOB_ID/<case>`.

The HeLa case also checks that DIA-NN accepts the staged EasyPQP library without a missing-fragment-annotation warning.

## DIA-NN aggregation regression

`test-regression-DIANN-aggregation` contains small synthetic reports for two fractions
and two samples; it does not require raw acquisitions or a DIA-NN search. Its R
runner invokes the production aggregation CLI and checks all-blank, mixed, and
absent `Protein.Names` columns. Protein accessions `000123` and `123` must remain
separate, numeric-looking names must retain their leading zeros, and protein
quantities must remain unchanged. Sample and fraction IDs also retain leading zeros.
Missing names must be blank in the output matrix; an absent names column stays absent.

Run this standalone regression on a worker from the repository root, using the
same image as `aggregate_DIANNQuantitation`:

```bash
docker run --rm \
    -u "$(id -u):$(id -g)" \
    -v "$PWD:/pipeline:ro" \
    -w /tmp \
    ghcr.io/theboutroslab/diann-rpackage:af538f6 \
    Rscript /pipeline/test/test-regression-DIANN-aggregation/TestAggregateDIANNQuantitation.R
```

The runner creates and removes its outputs in a temporary directory. It is separate
from the nf-test integration cases and has not been executed locally.

## OpenSWATH cases

The `test-integration-OpenSWATH`, `test-integration-OpenSWATH-fractionated`, and
`test-integration-OpenSWATH-single` cases reuse the E. coli acquisitions and libraries.
They select `quantitation_method = 'OpenSWATH'` and exercise multi-run TRIC alignment,
fraction-specific quantitation, and the single-acquisition selection path, respectively.
All three use the custom SQLite OSW merger, a single cohort-wide scoring pass,
and native sample-level plus global peptide/upstream protein-group inference.
The fractionated case exercises distinct fraction assay IDs, sample-level run IDs,
and acquisition/fraction provenance. Different selected fragments across fractions
must be accepted. The single case must skip TRIC preparation and alignment.

Expected merged OSW identities: the same fraction assay has one precursor ID across
samples, different fractions have distinct precursor IDs, matching targets share a
peptide ID, and every feature links to one acquisition. Sample q-values are shared
across a sample's fractions; global q-values are shared across samples. These are
worker-side inspection expectations; no Python test scripts are added.

TRIC reports must contain `align_clusterid`; only primary-cluster observations are
quantified. A selected target with raw peak-group q-value between the direct cutoff
and `TRIC.max_fdr_quality` must remain quantified when its global identity passes,
even if its sample-level confidence fails the direct thresholds. Its original
confidence values stay unchanged, with `Quantitation.Recovered = TRUE` on that
sample/fraction/precursor row. Direct and recovered measurements stay separate
across fractions. The single-sample case retains strict direct
confidence checks. Inspect `*-report.selection_stats.tsv` for target and decoy counts
before and after identity/quantitation filters; final reports remain target-only.
Optional `TRIC.target_fdr` must be accepted with the native default seed cutoff and
rejected when combined with a nondefault `fdr_cutoff`.

The fractionated report must have unique `(Run, Fraction.ID, Precursor.Id)` rows
and retain the original `PEPTIDE/2` precursor format. The same precursor in two
fractions must have separate quantities, original feature IDs, q-values, and RTs.
The report has the 25 columns documented in `docs/openswath.md`; former representative
fields, cross-fraction counts/coverage flags, and constant method columns are absent.
Precursor and both peptide matrices must include `Fraction.ID`, with missing
sample/fraction measurements written as empty fields (`NA` in R). Peptide summation stays within
each fraction. MaxLFQ must use distinct internal IDs for each fraction/precursor
pair and produce one protein-group quantity per sample. Top-three protein sums
select fraction-specific features consistently across samples. Both custom protein
matrices must include `Protein.Group` and `Protein.Ids` before sample columns;
the DIA-NN aggregation also retains `Protein.Names` when available. Inspect missing
quantities in raw TSVs as empty fields, with no literal `NA` placeholders. These are
worker-side inspection expectations, not locally executed tests.

All three cases require the regenerated E. coli mzML fixtures preprocessed with
ProteoWizard's `--filter "demultiplex optimization=overlap_only"`. The staggered
acquisitions are demultiplexed before OpenSWATH extraction; no custom
`min_upper_edge_dist` override is applied. The configs retain 20 ppm extraction
and an uncalibrated full-RT search.

For these E. coli fixtures, the regenerated paths are
`LFQ_Orbitrap_AIF_Ecoli_0{1,2}-10min-{3,4,5}.mzML` for the fractionated case and
`LFQ_Orbitrap_AIF_Ecoli_01-30min-3.mzML` for the single-acquisition case. The older
`_indexed-10min-*` and `_indexed-30min-*` paths refer to the original conversions;
indexing alone does not demultiplex their overlapping isolation windows.

No local integration tests have been run.
