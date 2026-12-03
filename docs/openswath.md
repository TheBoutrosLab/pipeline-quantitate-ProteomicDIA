# OpenSWATH quantitation

Select this route with `params.quantitation_method = 'OpenSWATH'`. DIA-NN remains
an independent alternative selected by the same parameter. The input is a target-only
EasyPQP cohort TSV and an acquisition CSV with `sample_name,path`, plus `fraction_id`
in both files for fractionated experiments. All samples must have the same fraction IDs.

## Processes and file flow

Only Nextflow processes are nodes. Edge labels identify file inputs and outputs.

```mermaid
flowchart TD
    V["validate_EasyPQPLibrary<br/>ValidateEasyPQPLibrary.py"]
    S["split_EasyPQPLibrary<br/>PrepareEasyPQPLibrary.py"]
    P["prepare_OpenSWATHAssayLibrary<br/>OpenSwathAssayGenerator"]
    D["generate_OpenSWATHDecoys<br/>OpenSwathDecoyGenerator"]
    I["write_OpenSwathWorkflowINI (when configured)<br/>WriteOpenMSINI.py / pyOpenMS"]
    Q["quantitate_OpenSWATH<br/>OpenSwathWorkflow per acquisition"]
    M["merge_OpenSWATHFeatures<br/>MergeOpenSWATHFeatures.py / sqlite3"]
    C["score_OpenSWATHPeakGroups<br/>PyProphet score MS2 / one cohort model"]
    IP["infer_OpenSWATHPeptide<br/>PyProphet infer peptide<br/>experiment-wide + global"]
    IG["infer_OpenSWATHProtein<br/>PyProphet infer protein<br/>experiment-wide + global"]
    E["export_OpenSWATHCandidates<br/>ExportOpenSWATHCandidates.py / PyProphet"]
    B["split_OpenSWATHCandidates<br/>SplitOpenSWATHCandidates.py"]
    TIN["prepare_TRICInput (multiple samples)<br/>PrepareTRICInput.py"]
    T["align_OpenSWATHFeatures<br/>TRIC / LocalMST + lowess"]
    U["select_OpenSWATHFeatures (one sample)<br/>SelectOpenSWATHFeatures.py"]
    W["write_OpenSWATHReportManifest<br/>WriteOpenSWATHReportManifest.py"]
    A["aggregate_OpenSWATHQuantitation<br/>AggregateOpenSWATHQuantitation.R<br/>data.table + DIA-NN R MaxLFQ"]
    V -->|"validated cohort library.tsv"| S
    S -->|"fraction library.tsv"| P
    P -->|"fraction-targets.pqp + source TSV"| D
    D -->|"fraction-assays.pqp + acquisition mzML"| Q
    I -->|"OpenSwathWorkflow.ini"| Q
    Q -->|"all acquisition OSWs"| M
    S -->|"source TSVs + sample/fraction/acquisition mapping"| M
    M -->|"cohort-merged.osw"| C
    C -->|"cohort-scored.osw"| IP
    IP -->|"cohort-peptide.osw"| IG
    IG -->|"cohort-protein.osw, including acquisition metadata"| E
    E -->|"cohort-candidates.tsv with restored acquisition identity"| B
    M -->|"assay-metadata: fraction TSVs + fractions.json"| B
    B -->|"fraction candidates.tsv + assays.tsv + acquisition JSON"| TIN
    TIN -->|"tric-input/run.tsv + assays.tsv"| T
    B -->|"fraction candidates.tsv + assays.tsv + acquisition JSON"| U
    T -->|"fraction-aligned.tsv + assays.tsv"| W
    U -->|"fraction-selected.tsv + assays.tsv"| W
    W -->|"manifest + reports + assays + acquisitions.tsv + diagnostics"| A
```

1. **Validate and split the target library.** `validate_EasyPQPLibrary` rejects
   decoy input rows, malformed rows, invalid decoy flags, and empty libraries.
   `split_EasyPQPLibrary` retains each fraction's rows. DIA-NN-specific annotation
   preparation is used only on the DIA-NN route.
2. **Prepare native fraction assays.** `prepare_OpenSWATHAssayLibrary` selects
   transitions with `OpenSwathAssayGenerator`; `generate_OpenSWATHDecoys` then
   generates a target/decoy PQP independently for each fraction. Fragments,
   library intensities, expected RT, and ion mobility remain fraction-specific.
   There is no intermediate PQP merge, reference-fragment harmonization, or resplit.
3. **Extract candidates.** `quantitate_OpenSWATH` invokes `OpenSwathWorkflow`
   once per acquisition using the corresponding fraction PQP. An optional process
   writes an INI containing explicit workflow overrides. Native tools supply omitted defaults.
4. **Merge all OSWs once.** `merge_OpenSWATHFeatures` runs
   `MergeOpenSWATHFeatures.py` with Python's `sqlite3`. It clones the native schema,
   assigns globally unique precursor and transition IDs per fraction, unifies
   target peptide identities and fixed upstream protein groups, and rewrites all
   experimental feature references. Samples within a fraction must use the same
   prepared library. Feature IDs are unique across the whole cohort.
5. **Score peak groups once.** `score_OpenSWATHPeakGroups` trains a single
   PyProphet model across the cohort. Its candidate groups remain distinct by
   sample and fraction-specific precursor ID.
6. **Infer peptide and protein confidence.** Separate processes invoke native
   PyProphet for both `experiment-wide` and `global` contexts. Because `RUN.ID`
   represents samples, experiment-wide inference selects each sample's strongest
   evidence across its fractions and calibrates confidence across the cohort.
   Global inference selects evidence across the complete cohort. Inference does
   not sum scores, calculate abundance, or change upstream protein-group membership.
7. **Export and restore acquisition identity.** `ExportOpenSWATHCandidates.py`
   reuses PyProphet's reader/writer and native quantities, using left protein joins
   so unassigned peptides survive. It attaches sample and global confidence and
   restores original acquisition filenames, fraction IDs, and original feature IDs
   from the OSW metadata. Alternative candidates and decoys remain for alignment.
8. **Split candidates for selection.** `split_OpenSWATHCandidates` writes one
   candidate TSV, remapped assay TSV, and acquisition JSON per fraction. Expected
   RT annotations already belong to the correct fraction assay; no restoration is needed.
9. **Select or align.** For one biological sample, `select_OpenSWATHFeatures`
   chooses the best passing feature per fraction assay without any TRIC step.
   For multiple samples, `prepare_TRICInput` prepares per-acquisition tables and
   `align_OpenSWATHFeatures` runs TRIC within each fraction across samples.
   No raw-signal requantification or intensity imputation is performed.
10. **Aggregate quantities.** A separate manifest process supplies the fraction
    reports and acquisition mapping to the R script. It keeps TRIC-selected
    measurements after global peptide/group identity filtering, including weaker
    observations accepted through alignment. Direct single-sample selection retains
    strict peak-group and sample/global confidence checks. Each measurement remains
    a separate sample/fraction/precursor row in the report and precursor matrix.
    The script optionally normalizes these quantities and calculates sample-level
    protein-group MaxLFQ with fraction-specific feature IDs using the DIA-NN R
    package. Different fraction fragment selections are allowed; fixed upstream
    protein membership is still checked.

## OSW identities and fraction metadata

The merged/scored/inferred OSWs retain the native tables and add:

| Table | Content |
| --- | --- |
| `RUN` (native) | One numeric ID and sample name in `FILENAME` per biological sample |
| `PRECURSOR_FRACTION` | Cohort precursor ID, fraction ID, original local precursor ID, and actual modified/unmodified assay sequences |
| `ACQUISITION` | Acquisition ID, sample `RUN_ID`, fraction, stable pipeline run ID, original filename, and original native run ID |
| `FEATURE_ACQUISITION` | Cohort feature ID, acquisition ID, and original acquisition-local feature ID |

The same chemical precursor in F1 and F2 has different `PRECURSOR.ID` values;
its F1 assay uses the same cohort ID in every sample. Target assays share a
`PEPTIDE.ID` by modified sequence, and protein mappings retain the upstream groups.
Independent native shuffling can give a target different decoy sequences across
fractions. Decoy peptide confidence identities are therefore paired by the target
modified sequence, giving target and decoy inference the same fraction search
opportunities. The native `PEPTIDE` row stores one representative decoy sequence;
`PRECURSOR_FRACTION` retains the actual sequence of every fraction assay, which is
restored in candidate exports. Extracted fragment definitions and scores are unchanged.

PyProphet reads the standard tables; the pipeline explicitly preserves the metadata
through its scoring/inference copies. TRIC receives acquisition-specific identities,
not the sample-level `RUN.ID` used for confidence estimation. PQP/OSW databases remain
intermediate files, while `acquisitions.tsv` is published with the cohort reports.

All stdout/stderr uses standard Nextflow logs. The shared process logger copies
`.command.*` files under `<log_output_dir>/process-log/<process>/`, with fraction
or acquisition subdirectories for processes that run more than once. Native PDFs,
optional override INI, and TRIC YAML are published under `output/OpenSWATH/diagnostics/`.

## Containers and acquisition formats

| Component | Default image |
| --- | --- |
| EasyPQP validation/splitting and INI writing | `ghcr.io/theboutroslab/pyopenms:3.5.0` |
| OpenMS | `ghcr.io/theboutroslab/openms:3.6.0` |
| PyProphet and SQLite merging/candidate preparation | `ghcr.io/theboutroslab/pyprophet:3.0.15` |
| TRIC | `ghcr.io/theboutroslab/msproteomicstools:0.11.0` |
| Aggregation | `ghcr.io/theboutroslab/diann-rpackage:af538f6` |

Override these through `docker_image_openms`, `docker_image_pyprophet`,
`docker_image_msproteomicstools`, and `docker_image_diann_rpackage`.
The default OpenMS image requires mzML. Direct Bruker `.d` input requires a suitable
OpenTIMS-enabled image and `openswath_supports_bruker = true`; that flag acknowledges
image capability, it does not add the capability. Use original DIA acquisitions,
not reconstructed diaTracer spectra. `copy_inputs_to_work` also applies to OpenSWATH.

## Tool options and calibration

Use exact command names as independent namespaces. Optional OpenMS namespaces
are omitted by default; the installed executable supplies every omitted value.
Declare a namespace only when supplying overrides. Nextflow 24.10 rejects empty
namespace blocks, including `OpenSwathWorkflow {}`, during configuration loading.
The example below contains explicit user choices, not pipeline defaults:

```groovy
params {
    OpenSwathWorkflow {
        mz_extraction_window = 15.0
        mz_extraction_window_unit = 'ppm'
        Calibration {
            auto_irt {
                enabled = false
            }
        }
        Scoring {
            Scores {
                use_rt_score = false
            }
        }
    }
    OpenSwathAssayGenerator {
        min_transitions = 3
        max_transitions = 6
    }
    OpenSwathDecoyGenerator {
        method = 'shuffle'
    }
    PyProphet {
        score {
            classifier = 'LDA'
        }
        // Optional inference overrides; leave unused namespaces commented out.
        // 'infer-peptide' {
        //     lfdr_truncate = false
        // }
        // 'infer-protein' {
        //     pi0_method = 'bootstrap'
        // }
        export {
            transition_quantification = true
            max_rs_peakgroup_qvalue = 1.01
            max_global_peptide_qvalue = 1.01
            max_global_protein_qvalue = 1.01
        }
    }
    TRIC {
        method = 'LocalMST'
        realign_method = 'lowess'
        max_rt_diff = 60
        alignment_score = 0.0001
        fdr_cutoff = 0.01
        max_fdr_quality = 0.05
    }
    AggregateOpenSWATHQuantitation {
        qvalue = 0.01
        peptide_qvalue = 0.01
        protein_qvalue = 0.01
        normalization = 'none'
    }
}
```

Nested namespaces flatten to native colon-delimited names: for example,
`OpenSwathWorkflow.Calibration.auto_irt.enabled` becomes
`OpenSwathWorkflow:1:Calibration:auto_irt:enabled` in the INI. Quoted native keys
such as `'Calibration:auto_irt:enabled'` also work; declaring the same leaf through
both forms is an error. No catalogue of scientific parameters or defaults is
maintained in the pipeline. OpenMS checks native parameter names, types, and values
when it runs; settings must be supported by the selected executable version.

`WriteOpenMSINI.py` serializes explicit strings, integers, floating-point numbers,
booleans, and nonempty homogeneous lists. Workflow INI booleans are native strings
`true`/`false`, so `enabled = false` remains an explicit false override. Use `15.0`
for floating-point INI parameters, and a base INI to express typed empty lists.
With no base INI, the generated file contains only explicit overrides. When
`openswath_ini` is supplied, its values are retained unless explicitly overridden
by `params.OpenSwathWorkflow`. Updating OpenMS automatically changes omitted
defaults; values present in a user-supplied base INI remain user choices.

All PyProphet options live under one `PyProphet` namespace, grouped by command:

| Child namespace | Process | Options |
| --- | --- | --- |
| `score` | `score_OpenSWATHPeakGroups` | Native scoring options; pipeline default `classifier = 'LDA'`. |
| `'infer-peptide'` | `infer_OpenSWATHPeptide` | Native peptide error-estimation options. |
| `'infer-protein'` | `infer_OpenSWATHProtein` | Native protein error-estimation options. |
| `export` | `export_OpenSWATHCandidates` | Candidate-export options passed to the PyProphet API adapter. |

The inference namespaces accept `parametric`, `pfdr`, `pi0_lambda`, `pi0_method`,
`pi0_smooth_df`, `pi0_smooth_log_pi0`, `lfdr_truncate`, `lfdr_monotone`,
`lfdr_transformation`, `lfdr_adj`, `lfdr_eps`, and `color_palette`. Omitted settings
use native PyProphet defaults; `pi0_lambda` is a three-number list. Input/output
paths and `context` are managed; both inference processes use the complete cohort
and run `--context experiment-wide` followed by `--context global`.

For scoring and inference, Boolean values emit explicit paired switches:
`lfdr_truncate = false` becomes `--no-lfdr_truncate`, while `true` emits
`--lfdr_truncate`. The presence-only scoring flag `profile` is omitted when false.
Lists supply multiple command arguments, such as `pi0_lambda = [0.1, 0.5, 0.05]`.

`PyProphet.export` supports `transition_quantification`, `max_rs_peakgroup_qvalue`,
`max_global_peptide_qvalue`, and `max_global_protein_qvalue`. The process passes
these directly to `ExportOpenSWATHCandidates.py` using the native `pyprophet export tsv`
argument names, including `--in`, `--out`, and
`--transition_quantification` / `--no-transition_quantification`. No JSON options
file is used. When called directly, the script uses native export q-value defaults
(0.05 for peak groups, 0.01 for global peptides and proteins), enables transition
quantification, and derives a `.tsv` output path from the input if `--out` is omitted.
Its `--help` lists supported arguments, defaults, and fixed workflow behavior.

The pipeline explicitly supplies 1.01 for the three export q-value cutoffs so all
candidate confidence values remain available before final filtering. A smaller
export cutoff removes candidates before TRIC or direct selection; final reporting
cutoffs remain in the separate `AggregateOpenSWATHQuantitation` namespace.
The adapter always writes one `legacy_merged` TSV with peptide/protein confidence,
decoys retained, IPF and native alignment recovery disabled, and acquisition
provenance restored. It preserves peptides without protein annotations. These
behaviors are fixed rather than exposed as configurable CLI arguments.
`max_transition_pep`, IPF filtering, and alignment-recovery cutoffs are not exposed:
the workflow does not perform transition-level scoring, IPF, or native alignment.

```bash
python3 ExportOpenSWATHCandidates.py \
    --in cohort-protein.osw \
    --out cohort-candidates.tsv \
    --transition_quantification \
    --max_rs_peakgroup_qvalue 1.01 \
    --max_global_peptide_qvalue 1.01 \
    --max_global_protein_qvalue 1.01
```

`AggregateOpenSWATHQuantitation` controls final quantitation and reporting:

| Parameter | Default | Used by |
| --- | --- | --- |
| `qvalue` | `0.01` | Direct peak-group confidence cutoff and single-sample feature selection; identifies weaker TRIC-supported observations without rejecting them. |
| `peptide_qvalue` | `0.01` | Global peptide identity filter for all routes; also sample-level filtering for direct selection. |
| `protein_qvalue` | `0.01` | Global protein-group identity filter for assigned peptides; also sample-level filtering for direct selection. |
| `normalization` | `'none'` | One factor per sample applied to fraction-specific measurements; choices `none` and `median`. |

These are independent of the loose candidate-export cutoffs under `PyProphet.export`.
Move the former top-level `openswath_report_qvalue`, `openswath_peptide_qvalue`,
`openswath_protein_qvalue`, and `openswath_normalization` settings into this namespace;
old names are rejected during configuration validation.

Move existing `PyProphet.classifier` settings into `PyProphet.score`, and replace
`PyProphetPeptide` / `PyProphetProtein` with the corresponding inference children.
The old layout is rejected during configuration validation.

Assay/decoy namespaces also accept arbitrary nested subsections; these are flattened
and passed as native command-line options. For these commands and TRIC, Boolean
`true` emits a standalone flag and `false` omits it. Use strings `'true'`/`'false'`
for value-taking OpenMS Boolean options and `'True'`/`'False'` for TRIC Boolean
values. Lists supply multiple values to an option.
The previous `OpenSWATH.assay`, `.decoy`, and `.workflow` namespaces are rejected;
use the exact command namespaces above.

Precedence is native OpenMS defaults, then the optional base INI, then explicit
workflow namespace overrides, then pipeline-managed execution arguments. Input and
output paths, allocated threads, the workflow INI argument, and staged calibration
files cannot be overridden through command namespaces. Other file-valued settings
must reference paths visible inside the quantitation container; arbitrary INI paths
are not automatically staged or rewritten.

Calibration is a run-specific analysis choice. The pipeline no longer disables
automatic iRT calibration or RT scoring, and it no longer supplies an extraction
window or mass tolerance by default. Choose settings appropriate for the library's
RT units and the acquisition. For example, a deliberately uncalibrated search can
set `rt_extraction_window = -1.0`, `Calibration.auto_irt.enabled = false`, and
`Scoring.Scores.use_rt_score = false` explicitly. For calibrated extraction:

```groovy
params {
    openswath_calibrants = '/data/irt-assays.tsv'
    OpenSwathWorkflow {
        rt_extraction_window = 600.0
        Scoring {
            Scores {
                use_rt_score = true
            }
        }
    }
}
```

Other staged inputs are `openswath_rt_norm` (a shared `.trafoXML` transformation),
`openswath_windows` (window TSV), and the optional base `openswath_ini`. Do not
supply calibrants and an RT transformation together. Only share a transformation
across runs if valid for all of them; use calibrants for run-specific fitting.
`openswath_save_chromatograms` retains sqMass files in work directories.

For multi-sample cohorts, TRIC selects a primary cluster (`align_clusterid == 1`)
using a confident seed and RT matching, with weaker extension candidates limited by
`TRIC.max_fdr_quality`. Aggregation requires this selection marker and retains
selected measurements with positive quantities that pass global peptide/protein-group
identity filters. It does not reject those measurements for failing the direct
peak-group cutoff or pre-alignment sample-level peptide/protein cutoffs. Original
q-values remain unchanged and do not become alignment-adjusted confidence estimates.
For one sample, strict direct peak-group and sample/global identity filters remain.

A selected TRIC observation is marked recovered when it fails any direct-confidence
check: the peak-group `qvalue`, sample `peptide_qvalue`, or assigned sample
`protein_qvalue`. This flag describes why the observation can contribute through
alignment; it does not claim a new significance level. For example, a selected
peak group with raw q-value 0.03 can contribute with the default 0.01 direct cutoff
when its global identity passes and TRIC accepts it under `max_fdr_quality = 0.05`.

`TRIC.target_fdr` is optional. A positive value enables native assay-level seed
calibration across runs; keep `fdr_cutoff` at its native default of 0.01 in that mode.
A nondefault fixed `fdr_cutoff` cannot be combined with enabled `target_fdr`.
Omitting `target_fdr` (or using a nonpositive value) retains fixed-cutoff behavior,
where `max_fdr_quality` must be at least `fdr_cutoff`. Seed calibration does not
assign corrected q-values to recovered observations or guarantee a particular FDR
for each quantified matrix cell. Native TRIC alignment statistics remain in its
process logs, with selected target/decoy counts also summarized by aggregation.
The default image supports the Python LocalMST implementation and statsmodels
LOWESS, not TRIC's optional Cython acceleration or R smoothers.

## Final outputs and quantity definitions

Only cohort results are published under `output/OpenSWATH/`. PQP/OSW databases,
per-fraction reports, candidate TSVs, and optional chromatograms remain intermediate.

| File | Content |
| --- | --- |
| `<dataset_id>-report.tsv` | One row per sample, fraction, and precursor; actual feature quantities, coordinates, provenance, recovery flag, sample/global confidence, and sample-level protein quantities |
| `<dataset_id>-report.pr_matrix.tsv` | Normalized quantities with separate rows for each fraction/precursor pair |
| `<dataset_id>-report.modified_peptide_matrix.tsv` | Sum of precursor charge states for each modified sequence within each fraction |
| `<dataset_id>-report.stripped_peptide_matrix.tsv` | Sum across charges and modifications for each stripped sequence within each fraction |
| `<dataset_id>-report.pg_matrix.tsv` | Protein-group MaxLFQ from the DIA-NN R package, with `Protein.Group` and `Protein.Ids` identifiers |
| `<dataset_id>-report.fraction_coverage.tsv` | Expected sample/fraction combinations, `Acquisition.Present`, `Precursors.Observed`, quantities, and acquisition filename/path |
| `<dataset_id>-report.normalization.tsv` | Explicit normalization method and sample factors |
| `<dataset_id>-report.selection_stats.tsv` | Per-sample/fraction target/decoy counts before removal: selected, directly confident, alignment-supported, passing global identity and quantitation filters, plus quantities |
| `acquisitions.tsv` | `run_id`, `sample_name`, `fraction_id`, acquisition filename, and resolved `acquisition_path` |
| `diagnostics/` | Generated override INI when configured, PyProphet QC PDFs, and multi-run TRIC YAML diagnostics |
| `output.sha512` | Checksums of all final files except the checksum file itself |

The stripped-peptide and fraction-coverage filenames, and `Precursors.Observed`,
match the fractionated DIA-NN route. OpenSWATH's coverage table retains all its
additional fields, including `Acquisition.Present`, `Quantity`, and acquisition
provenance. It still reports zero observed precursors for an acquisition with no
accepted measurements; missing intensities are not converted to zero.

In the published manifest, `acquisition` contains only the filename, such as
`LFQ_01.mzML`, and `acquisition_path` preserves the resolved full path previously
stored there. Internal OSW and TRIC acquisition metadata continues to retain full
paths. Match manifests across workflows by `(sample_name, fraction_id)`, since
`run_id` is specific to the OpenSWATH route.

For downstream consumers upgrading from v2.0.x, replace `.peptide_matrix.tsv` with
`.stripped_peptide_matrix.tsv`, `.coverage.tsv` with `.fraction_coverage.tsv`, and
coverage `Precursors` with `Precursors.Observed`. Read `acquisition_path` wherever a
full source path is needed. Old filenames are not emitted as aliases. These changes
do not alter quantitation, filtering, or fraction-specific row identities.

`Precursor.Quantity` is the selected MS2 feature area for one sample, fraction,
and precursor. Measurements from different fractions are never summed into one
precursor quantity, even when their sequence and charge match. The report key is
`Run`, `Fraction.ID`, and `Precursor.Id`; `Precursor.Id` retains its chemical
`PEPTIDE/2` format. Each fraction retains its own selected fragments and reference
intensities. Fixed upstream protein membership is validated across fractions;
different transition profiles are allowed. Missing sample/fraction measurements
remain absent from the report and missing in matrices, without zero filling or substitution.
Missing values are stored as `NA` in R and written as empty TSV fields, matching
the custom DIA-NN writer.

`Precursor.Normalised` equals raw quantity by default. Optional median normalization
computes each sample's median over its positive fraction-specific measurements and
scales it to the median of sample medians. The resulting single factor is applied
to all that sample's fractions and recorded in `.normalization.tsv`. This scaling
does not equalize fractions separately or implement MaxQuant's delayed normalization;
its factors can depend on which measurements are observed.

`PG.Quantity` and `PG.Normalised` sum the same top three fraction-specific features
per upstream group, selected by median normalized quantity across samples, with
fraction and precursor IDs breaking ties. Only observed selected features contribute;
missing features are not replaced by another fraction or a sample-specific alternative.
These top-three sums can still vary with missing measurements and are custom estimates.
`PG.MaxLFQ` uses all positive normalized fraction-specific features. An internal ID
represents each `(Fraction.ID, Precursor.Id)` pair, so `diann_maxlfq()` compares the
same fraction/precursor across samples while keeping biological samples as columns.
The internal ID is not published and does not change `Precursor.Id`. Protein quantities
are sample-level estimates repeated on each corresponding fraction/precursor report
row; `.pg_matrix.tsv` contains one row per upstream protein group, with
`Protein.Group` and `Protein.Ids` followed by sample columns. The accession membership
comes from the upstream group; protein names are not available in the current
OpenSWATH annotation mapping and are not fabricated. These are custom
estimates, not DIA-NN's native protein values. Both precursor and peptide matrices
include `Fraction.ID` as a row identifier; peptide sums stay within their fraction.
Blank upstream `ProteinId` values are allowed. Those precursors remain in the
precursor report and peptide matrices, subject to the route-specific measurement
acceptance policy and global peptide identity cutoff. They have blank `Protein.Group`/`Protein.Ids`, missing protein-group confidence
and quantities (empty TSV fields), and no protein-level reporting cutoff is applied. They are excluded
from protein-group inference, top-three sums, and MaxLFQ. No placeholder group is
created. Conflicting upstream assignments for the same precursor or modified
peptide remain an error.

The report contains these 25 columns in this order:

```text
Run
Protein.Group
Protein.Ids
Modified.Sequence
Stripped.Sequence
Precursor.Id
Precursor.Charge
Precursor.Quantity
Precursor.Normalised
PG.Quantity
PG.Normalised
PG.MaxLFQ
Q.Value
Peptide.Q.Value
PG.Q.Value
Global.Peptide.Q.Value
Global.PG.Q.Value
RT
RT.Start
RT.Stop
Fraction.ID
Run.ID
Feature.ID
Cohort.Feature.ID
Quantitation.Recovered
```

`Q.Value`, RT, and boundaries describe the actual acquired feature in that row.
`Run.ID` is the stable pipeline acquisition ID, matching `run_id` in
`acquisitions.tsv`; it is distinct from the merged OSW's sample-level `RUN.ID`.
`Feature.ID` is the original acquisition's feature ID, and `Cohort.Feature.ID`
links directly to the merged OSW's `FEATURE.ID`. IDs remain strings to preserve
64-bit precision. `Quantitation.Recovered` is true when TRIC accepted this particular
measurement despite failing direct confidence checks. Areas and q-values are not
reweighted. No representative-feature fields, cross-fraction precursor counts,
coverage flags, or constant method descriptions are included in the report.
Acquisition coverage and selection diagnostics remain separate files.

`Peptide.Q.Value` and `PG.Q.Value` carry sample-level native PyProphet
experiment-wide confidence, selecting evidence across that sample's fractions.
`Global.Peptide.Q.Value` and `Global.PG.Q.Value` carry global confidence for the
cohort. Sample confidence is consistent across fractions/charges for the same
sample/entity; global confidence is consistent across all samples. These values
come from native inference, not a minimum of fraction-specific q-values. Global
peptide and protein-group cutoffs apply to both selection routes. Sample-level
cutoffs are required for direct selection but remain descriptive for TRIC-selected
measurements. None of these q-values estimates uncertainty in the intensity itself.

Selection diagnostics are calculated on all selected targets and decoys before
final decoy removal. `Passing.Quantitation.Filters` and `Retained.Quantity` describe
rows passing identity, quantity, and route-specific acceptance checks, including
decoys for comparison. Final reports and matrices contain only targets. The counts
are diagnostic summaries, not new q-values or a calibrated final FDR estimate.

## Integration cases

`test-integration-OpenSWATH`, `test-integration-OpenSWATH-fractionated`, and
`test-integration-OpenSWATH-single` use the existing E. coli test data. Each has an
input CSV in its own directory and expands `$TEST_DATA_DIR` with the shared test
helper. Run them on the worker through `test/run-nftest.sh`; they have not been run locally.

The OpenSWATH integration configs explicitly select an uncalibrated full-RT search
and a 20 ppm extraction tolerance. They require the regenerated E. coli mzML
fixtures preprocessed with ProteoWizard's
`--filter "demultiplex optimization=overlap_only"`. The original acquisitions use
staggered 8 Th isolation windows offset by approximately 4 Th; demultiplexing
resolves the overlapping measurements before OpenSWATH extraction. Demultiplex
complete acquisitions before producing time-cropped fixtures so neighboring-cycle
information is available. The pipeline consumes the prepared mzML files at the
paths in the test CSVs and inherits OpenSwathWorkflow's native
`min_upper_edge_dist` default. No window-assignment workaround is applied.

The fractionated and single-acquisition CSVs use the regenerated E. coli filenames
without `_indexed` (`-10min-{3,4,5}.mzML` and `-30min-3.mzML`, respectively). For
this dataset, the older `_indexed-*` fixtures retain overlapping 8 Th windows;
the regenerated files record demultiplexing and approximately 4 Th windows.
