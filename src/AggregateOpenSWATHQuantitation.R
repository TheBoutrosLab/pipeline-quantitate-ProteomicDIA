#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(diann))


#' Parse the aggregation process arguments.
#'
#' @param arguments Command-line tokens.
#' @return Named list of input paths and reporting settings.
parse_arguments <- function(arguments) {
    flags <- c("--manifest", "--acquisitions", "--dataset-id", "--qvalue", "--normalization",
               "--peptide-qvalue", "--protein-qvalue")
    if (length(arguments) != 14L || !identical(arguments[seq(1, 13, 2)], flags)) {
        stop("Expected manifest, acquisitions, dataset-id, feature/peptide/protein cutoffs, and normalization")
    }
    list(
        manifest       = arguments[2],
        acquisitions   = arguments[4],
        dataset_id     = arguments[6],
        qvalue         = as.numeric(arguments[8]),
        normalization  = arguments[10],
        peptide_qvalue = as.numeric(arguments[12]),
        protein_qvalue = as.numeric(arguments[14])
    )
}


#' Read an identity-sensitive table without converting 64-bit feature IDs.
#'
#' @param path TSV/CSV path.
#' @param required Mandatory column names.
#' @return A character-valued data table.
read_table <- function(path, required) {
    result <- fread(path, colClasses = "character", na.strings = NULL)
    if (!all(required %in% names(result))) {
        stop(paste("Missing columns in", path, ":", paste(setdiff(required, names(result)), collapse = ", ")))
    }
    result
}


#' Read manifests and validate biological sample/acquisition mappings.
#'
#' @param options Parsed arguments.
#' @return Report manifest and acquisition data tables.
read_manifests <- function(options) {
    manifest <- read_table(options$manifest, c("fraction_id", "report_tsv", "assay_tsv"))
    acquisitions <- read_table(options$acquisitions, c("run_id", "sample_name", "fraction_id", "acquisition"))
    if (!nrow(manifest) || !nrow(acquisitions) || anyDuplicated(manifest$fraction_id) ||
            anyDuplicated(acquisitions$run_id) || anyDuplicated(acquisitions[, .(sample_name, fraction_id)])) {
        stop("Empty or ambiguous fraction/acquisition manifest")
    }
    if (!setequal(manifest$fraction_id, acquisitions$fraction_id)) {
        stop("Report and acquisition fractions differ")
    }
    reserved <- c("Run", "Protein.Group", "Protein.Ids", "Modified.Sequence", "Stripped.Sequence",
                  "Precursor.Id", "Precursor.Charge", "Fraction.ID")
    if (any(acquisitions$sample_name %in% reserved)) stop("Sample name conflicts with a matrix identifier column")
    list(manifest = manifest, acquisitions = acquisitions)
}


#' Attach assay and sample identity to one fraction's selected OpenSWATH observations.
#'
#' @param entry Manifest row describing this fraction.
#' @param acquisitions Validated acquisition mapping.
#' @param use_tric Whether this cohort requires TRIC-selected peak groups.
#' @return Joined observations; scores still describe individual acquired features.
read_fraction <- function(entry, acquisitions, use_tric) {
    features <- read_table(entry$report_tsv, c(
        "pipeline_run_id", "native_feature_id", "cohort_feature_id", "id", "transition_group_id",
        "Intensity", "m_score",
        "m_score_peptide_global", "m_score_protein_global",
        "m_score_peptide_experiment_wide", "m_score_protein_experiment_wide"
    ))
    features[, run_id := pipeline_run_id]
    assays <- read_table(entry$assay_tsv, c(
        "transition_group_id", "precursor_id", "modified_sequence", "stripped_sequence",
        "charge", "protein_group", "decoy", "transition_signature"
    ))
    if (anyDuplicated(assays$transition_group_id)) stop("Duplicate assay ID")
    # Cohort size determines the route; a missing TRIC marker must not imply direct selection.
    if (use_tric) {
        if (!"align_clusterid" %in% names(features)) stop("TRIC report lacks align_clusterid")
        features <- features[align_clusterid == "1"]
    }
    features[, Selection.Method := if (use_tric) "TRIC" else "direct"]
    if (anyDuplicated(features[, .(run_id, transition_group_id)])) {
        stop("Selected report contains more than one peak per acquisition/assay")
    }
    mapping <- acquisitions[fraction_id == entry$fraction_id]
    if (any(!features$run_id %in% mapping$run_id) ||
            any(!features$transition_group_id %in% assays$transition_group_id)) {
        stop("Selected report contains an unmapped run or assay")
    }
    # Reattach the validated manifest fields without creating .x/.y duplicates.
    features[, c("sample_name", "fraction_id", "acquisition") := NULL]
    # Take decoy status from the authoritative assay mapping.
    if ("decoy" %in% names(features)) features[, decoy := NULL]
    joined <- merge(features, assays, by = "transition_group_id", all.x = TRUE, sort = FALSE)
    joined <- merge(joined, mapping, by = "run_id", all.x = TRUE, sort = FALSE)
    joined[, Intensity := as.numeric(Intensity)]
    joined[, m_score               := as.numeric(m_score)]
    joined[, Peptide.Q.Value        := as.numeric(m_score_peptide_experiment_wide)]
    joined[, PG.Q.Value             := as.numeric(m_score_protein_experiment_wide)]
    joined[, Global.Peptide.Q.Value := as.numeric(m_score_peptide_global)]
    joined[, Global.PG.Q.Value      := as.numeric(m_score_protein_global)]
    if (any(!is.finite(joined$Intensity)) || any(joined$Intensity < 0) ||
            any(!is.finite(joined$m_score)) || any(joined$m_score < 0 | joined$m_score > 1)) {
        stop("Non-finite or invalid selected quantity/q-value")
    }
    peptide_qvalues <- c(joined$Peptide.Q.Value, joined$Global.Peptide.Q.Value)
    group_qvalues   <- c(joined$PG.Q.Value, joined$Global.PG.Q.Value)
    assigned        <- rep(joined$decoy == "0" & joined$protein_group != "", 2)
    if (any(!is.finite(peptide_qvalues)) || any(peptide_qvalues < 0 | peptide_qvalues > 1)) {
        stop("Missing or invalid sample/global peptide confidence")
    }
    # Unassigned peptides remain quantifiable without a protein-level estimate.
    if (any(!is.finite(group_qvalues[assigned])) ||
            any(group_qvalues < 0 | group_qvalues > 1, na.rm = TRUE)) {
        stop("Missing or invalid sample/global confidence for an assigned protein group")
    }

    joined
}


#' Require one cohort confidence estimate per peptide and fixed upstream group.
#'
#' @param observations Selected observations from all fraction reports.
#' @return Invisibly returns NULL; inconsistent confidence indicates mixed inference inputs.
validate_global_confidence <- function(observations) {
    peptide_conflicts <- observations[decoy == "0", .(Count = uniqueN(Global.Peptide.Q.Value)),
                                      by = .(modified_sequence, decoy)][Count != 1L]
    group_conflicts <- observations[decoy == "0" & protein_group != "",
                                    .(Count = uniqueN(Global.PG.Q.Value)),
                                    by = .(protein_group, decoy)][Count != 1L]
    if (nrow(peptide_conflicts) || nrow(group_conflicts)) {
        stop("Reports contain inconsistent global peptide/protein-group confidence")
    }
    invisible(NULL)
}


#' Require one confidence estimate per sample and peptide or fixed upstream group.
#'
#' @param observations Selected observations from all fraction reports.
#' @return Invisibly returns NULL; all fractions of a sample must share inference results.
validate_sample_confidence <- function(observations) {
    peptide_conflicts <- observations[decoy == "0", .(Count = uniqueN(Peptide.Q.Value)),
                                      by = .(sample_name, modified_sequence, decoy)][Count != 1L]
    group_conflicts <- observations[decoy == "0" & protein_group != "",
                                    .(Count = uniqueN(PG.Q.Value)),
                                    by = .(sample_name, protein_group, decoy)][Count != 1L]
    if (nrow(peptide_conflicts) || nrow(group_conflicts)) {
        stop("Reports contain inconsistent sample peptide/protein-group confidence")
    }
    invisible(NULL)
}


#' Evaluate identity confidence and measurement acceptance without removing decoys.
#'
#' TRIC has already selected RT-consistent observations using its seed and extension
#' criteria. Their original sample-level q-values remain descriptive; reapplying
#' the direct thresholds here would discard confidence-transfer measurements.
#'
#' @param observations Selected observations with native confidence and route labels.
#' @param options Aggregation cutoffs.
#' @return Observations annotated with filter decisions and recovery evidence.
evaluate_quantitation <- function(observations, options) {
    observations[, Global.Identity.Pass :=
                     is.finite(Global.Peptide.Q.Value) & Global.Peptide.Q.Value <= options$peptide_qvalue &
                     (protein_group == "" | (is.finite(Global.PG.Q.Value) &
                                             Global.PG.Q.Value <= options$protein_qvalue))]
    observations[, Direct.Confidence.Pass :=
                     m_score <= options$qvalue & Peptide.Q.Value <= options$peptide_qvalue &
                     (protein_group == "" | (is.finite(PG.Q.Value) & PG.Q.Value <= options$protein_qvalue))]
    # Recovery means TRIC accepted a measurement that would fail direct confidence checks.
    observations[, Quantitation.Recovered := Selection.Method == "TRIC" & !Direct.Confidence.Pass]
    observations[, Quantitation.Pass := Global.Identity.Pass & Intensity > 0 &
                     (Selection.Method == "TRIC" | Direct.Confidence.Pass)]
    observations
}


#' Count selected and retained observations before final target-only reporting.
#'
#' Counts describe the actual selection and reporting filters. They are diagnostics,
#' not recalculated q-values or a claim of a particular post-alignment FDR.
#'
#' @param observations Observations annotated by evaluate_quantitation().
#' @return Per-sample/fraction target and decoy selection counts and quantities.
summarize_selection <- function(observations) {
    summary <- observations[, .(
        Selected.Peakgroups            = .N,
        Direct.Confidence.Peakgroups    = sum(Direct.Confidence.Pass),
        Alignment.Supported.Peakgroups  = sum(Quantitation.Recovered),
        Passing.Global.Identity        = sum(Global.Identity.Pass),
        Passing.Quantitation.Filters   = sum(Quantitation.Pass),
        Retained.Alignment.Supported   = sum(Quantitation.Recovered & Quantitation.Pass),
        Selected.Quantity              = sum(Intensity),
        Retained.Quantity              = sum(Intensity[Quantitation.Pass])
    ), by = .(Run = sample_name, Fraction.ID = fraction_id, Selection.Method, Decoy = decoy)]
    setorder(summary, Run, Fraction.ID, Selection.Method, Decoy)
    summary
}


#' Check fixed protein membership while allowing fraction-specific fragment profiles.
#'
#' @param manifest Fraction-to-assay mappings.
#' @return Invisibly returns NULL after validating assay identities and membership.
validate_assays <- function(manifest) {
    assays <- rbindlist(lapply(seq_len(nrow(manifest)), function(index) {
        read_table(manifest$assay_tsv[index], c(
            "transition_group_id", "precursor_id", "decoy", "protein_group"
        ))
    }))
    if (anyDuplicated(assays$transition_group_id)) {
        stop("Precursor assay IDs must be unique across fractions")
    }
    conflicts <- assays[decoy == "0", .(Groups = uniqueN(protein_group)),
                        by = precursor_id][Groups != 1L]
    if (nrow(conflicts)) stop("Conflicting upstream protein groups across fraction assays")
    invisible(NULL)
}


#' Build one report row per sample, fraction, and chemical precursor.
#'
#' Fraction-specific measurements remain distinct even when sequence and charge
#' match. Feature coordinates and confidence describe the actual acquired peak.
#'
#' @param observations Accepted target features from direct selection or TRIC.
#' @return Fraction-specific report without normalization or protein quantities.
prepare_report <- function(observations) {
    if (anyDuplicated(observations[, .(sample_name, fraction_id, precursor_id)])) {
        stop("More than one accepted measurement per sample, fraction, and precursor")
    }
    # Optional native coordinates stay missing rather than borrowing another fraction's peak.
    observations <- copy(observations)
    for (column in c("RT", "leftWidth", "rightWidth")) {
        if (!column %in% names(observations)) observations[, (column) := NA_character_]
    }
    observations[, .(
        Run                      = sample_name,
        Fraction.ID              = fraction_id,
        Precursor.Id             = precursor_id,
        Protein.Group            = protein_group,
        Protein.Ids              = protein_group,
        Modified.Sequence        = modified_sequence,
        Stripped.Sequence        = stripped_sequence,
        Precursor.Charge         = as.integer(charge),
        Precursor.Quantity       = Intensity,
        Run.ID                   = run_id,
        Feature.ID               = native_feature_id,
        Cohort.Feature.ID        = cohort_feature_id,
        Q.Value                  = m_score,
        Peptide.Q.Value          = Peptide.Q.Value,
        PG.Q.Value               = PG.Q.Value,
        Global.Peptide.Q.Value   = Global.Peptide.Q.Value,
        Global.PG.Q.Value        = Global.PG.Q.Value,
        RT                       = as.numeric(RT),
        RT.Start                 = as.numeric(leftWidth),
        RT.Stop                  = as.numeric(rightWidth),
        Quantitation.Recovered   = Quantitation.Recovered
    )]
}


#' Normalize fraction-specific quantities with one factor per biological sample.
#'
#' @param report Fraction-specific precursor areas.
#' @param samples Complete biological-sample list.
#' @param method Either none or explicit median scaling across samples.
#' @return Report and recorded multiplicative factors.
normalize_quantities <- function(report, samples, method) {
    factors <- data.table(Run = samples, Method = method, Factor = 1.0)
    if (method == "median" && nrow(report)) {
        medians <- report[Precursor.Quantity > 0, .(Median = median(Precursor.Quantity)), by = Run]
        reference <- if (nrow(medians)) median(medians$Median) else NA_real_
        medians[, Factor := reference / Median]
        factors <- merge(factors[, .(Run, Method)], medians[, .(Run, Factor)], by = "Run", all.x = TRUE)
    }
    report <- merge(report, factors[, .(Run, Factor)], by = "Run", all.x = TRUE, sort = FALSE)
    report[, Precursor.Normalised := Precursor.Quantity * Factor]
    report[, Factor := NULL]
    list(report = report, factors = factors)
}


#' Calculate protein quantities independently of report writing.
#'
#' MaxLFQ compares matching fraction/precursor features across biological samples.
#' PG.Quantity/PG.Normalised sum the same top three fraction-specific features per
#' group, ranked by median normalized quantity across samples. These are custom
#' estimates; missing features are not filled or replaced by another fraction.
#'
#' @param report Fraction-specific precursor report.
#' @return Protein/sample table containing three protein quantity measures.
calculate_protein_quantities <- function(report) {
    input <- report[Protein.Group != "" & Precursor.Normalised > 0]
    if (!nrow(input)) {
        return(data.table(Protein.Group = character(), Run = character(), PG.Quantity = numeric(),
                          PG.Normalised = numeric(), PG.MaxLFQ = numeric()))
    }
    input <- copy(input)
    # An internal ID encodes the fraction/precursor pair without changing public Precursor.Id.
    input[, Quantitation.Feature.ID := as.character(.GRP), by = .(Fraction.ID, Precursor.Id)]
    rankings <- input[, .(Rank.Quantity = median(Precursor.Normalised)),
                      by = .(Protein.Group, Fraction.ID, Precursor.Id, Quantitation.Feature.ID)]
    setorder(rankings, Protein.Group, -Rank.Quantity, Fraction.ID, Precursor.Id)
    selected <- rankings[, head(.SD, 3), by = Protein.Group]
    top <- merge(input, selected[, .(Protein.Group, Quantitation.Feature.ID)],
                 by = c("Protein.Group", "Quantitation.Feature.ID"))
    sums <- top[, .(PG.Quantity = sum(Precursor.Quantity), PG.Normalised = sum(Precursor.Normalised)),
                by = .(Protein.Group, Run)]
    estimates <- diann_maxlfq(
        input,
        sample.header   = "Run",
        group.header    = "Protein.Group",
        id.header       = "Quantitation.Feature.ID",
        quantity.header = "Precursor.Normalised"
    )
    matrix <- as.data.table(estimates, keep.rownames = "Protein.Group")
    lfq <- melt(matrix, id.vars = "Protein.Group", variable.name = "Run", value.name = "PG.MaxLFQ")
    merge(sums, lfq, by = c("Protein.Group", "Run"), all = TRUE)
}


#' Summarize sample/fraction coverage without manufacturing missing intensities.
#'
#' @param observations Accepted target observations.
#' @param acquisitions Validated acquisition mapping.
#' @return Expected sample/fraction combinations with acquisition and precursor counts.
calculate_coverage <- function(observations, acquisitions) {
    coverage <- CJ(sample_name = sort(unique(acquisitions$sample_name)),
                   fraction_id = sort(unique(acquisitions$fraction_id)))
    coverage <- merge(coverage, acquisitions, by = c("sample_name", "fraction_id"), all.x = TRUE)
    counts <- observations[, .(Precursors.Observed = uniqueN(precursor_id), Quantity = sum(Intensity)), by = run_id]
    coverage <- merge(coverage, counts, by = "run_id", all.x = TRUE)
    coverage[, Acquisition.Present := !is.na(acquisition)]
    coverage[is.na(Precursors.Observed), Precursors.Observed := 0L]
    coverage
}


#' Write a matrix while retaining columns for samples with no quantified features.
#'
#' @param quantities Long table containing Run and the chosen value.
#' @param identifiers Identifier columns defining matrix rows.
#' @param value Quantity column name.
#' @param samples Complete biological-sample list.
#' @param path Output path.
#' @return Invisibly returns NULL.
write_matrix <- function(quantities, identifiers, value, samples, path) {
    if (nrow(quantities)) {
        formula <- as.formula(paste(paste(identifiers, collapse = " + "), "~ Run"))
        matrix <- dcast(quantities, formula, value.var = value, fill = NA_real_)
    } else {
        matrix <- unique(quantities[, ..identifiers])
    }
    for (sample in setdiff(samples, names(matrix))) matrix[, (sample) := NA_real_]
    setcolorder(matrix, c(identifiers, samples))
    fwrite(matrix, path, sep = "\t", na = "")
    invisible(NULL)
}


#' Write reports and matrices from already calculated quantities.
#'
#' @param result List containing report, proteins, factors, coverage, and selection diagnostics.
#' @param prefix Output filename prefix including the hardcoded -report suffix.
#' @param samples Complete biological-sample list.
#' @return Invisibly returns NULL.
write_outputs <- function(result, prefix, samples) {
    report <- result$report
    columns <- c(
        "Run", "Protein.Group", "Protein.Ids", "Modified.Sequence", "Stripped.Sequence",
        "Precursor.Id", "Precursor.Charge", "Precursor.Quantity", "Precursor.Normalised",
        "PG.Quantity", "PG.Normalised", "PG.MaxLFQ", "Q.Value", "Peptide.Q.Value", "PG.Q.Value",
        "Global.Peptide.Q.Value", "Global.PG.Q.Value", "RT", "RT.Start", "RT.Stop",
        "Fraction.ID", "Run.ID", "Feature.ID", "Cohort.Feature.ID", "Quantitation.Recovered"
    )
    setcolorder(report, columns)
    setorder(report, Run, Fraction.ID, Precursor.Id)
    fwrite(report, paste0(prefix, ".tsv"), sep = "\t", na = "")
    write_matrix(report, c("Protein.Group", "Protein.Ids", "Modified.Sequence", "Stripped.Sequence",
                           "Precursor.Id", "Precursor.Charge", "Fraction.ID"), "Precursor.Normalised", samples,
                 paste0(prefix, ".pr_matrix.tsv"))
    # Protein.Group already contains the fixed upstream accession membership.
    proteins <- copy(result$proteins)
    proteins[, Protein.Ids := Protein.Group]
    write_matrix(proteins, c("Protein.Group", "Protein.Ids"), "PG.MaxLFQ", samples,
                 paste0(prefix, ".pg_matrix.tsv"))
    for (sequence in c("Modified.Sequence", "Stripped.Sequence")) {
        peptides <- report[, .(Quantity = sum(Precursor.Normalised)), by = c("Run", "Fraction.ID", sequence)]
        suffix <- if (sequence == "Modified.Sequence") {
            ".modified_peptide_matrix.tsv"
        } else {
            ".stripped_peptide_matrix.tsv"
        }
        write_matrix(peptides, c(sequence, "Fraction.ID"), "Quantity", samples, paste0(prefix, suffix))
    }
    fwrite(result$factors, paste0(prefix, ".normalization.tsv"), sep = "\t", na = "")
    fwrite(result$coverage, paste0(prefix, ".fraction_coverage.tsv"), sep = "\t", na = "")
    fwrite(result$selection, paste0(prefix, ".selection_stats.tsv"), sep = "\t", na = "")
    invisible(NULL)
}


#' Retain fraction-specific measurements and calculate sample-level protein quantities.
#'
#' @return Invisibly returns NULL after writing the cohort outputs.
main <- function() {
    options <- parse_arguments(commandArgs(trailingOnly = TRUE))
    manifests <- read_manifests(options)
    validate_assays(manifests$manifest)
    use_tric <- uniqueN(manifests$acquisitions$sample_name) > 1L
    observations <- rbindlist(lapply(seq_len(nrow(manifests$manifest)), function(index) {
        read_fraction(manifests$manifest[index], manifests$acquisitions, use_tric)
    }), fill = TRUE)
    validate_global_confidence(observations)
    validate_sample_confidence(observations)
    observations <- evaluate_quantitation(observations, options)
    # Summarize both targets and decoys before producing target-only quantities.
    selection <- summarize_selection(observations)
    observations <- observations[decoy == "0" & Quantitation.Pass]
    samples <- sort(unique(manifests$acquisitions$sample_name))
    normalized <- normalize_quantities(prepare_report(observations), samples, options$normalization)
    proteins <- calculate_protein_quantities(normalized$report)
    report <- merge(normalized$report, proteins, by = c("Protein.Group", "Run"), all.x = TRUE, sort = FALSE)
    result <- list(report = report, proteins = proteins, factors = normalized$factors,
                   coverage = calculate_coverage(observations, manifests$acquisitions), selection = selection)
    write_outputs(result, file.path("results", paste0(options$dataset_id, "-report")), samples)
    cat(nrow(report), "sample/fraction/precursor rows written; normalization:", options$normalization, "\n")
    invisible(NULL)
}

main()
