#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(data.table))


#' Run the production aggregation CLI on two synthetic fraction reports.
#'
#' @param scenario Blank, mixed, or absent optional protein names.
#' @param fixtures Directory containing the fraction reports and manifests.
#' @param script Production aggregation script path.
#' @param workspace Parent directory for temporary case outputs.
#' @return Invisibly returns NULL after checking output identities and quantities.
run_case <- function(scenario, fixtures, script, workspace) {
    directory <- file.path(workspace, scenario)
    dir.create(directory)
    inputs <- list.files(fixtures, pattern = "[.](csv|tsv)$", full.names = TRUE)
    stopifnot(all(file.copy(inputs, directory)))
    if (scenario != "blank") {
        for (fraction in c("F1", "F2")) {
            path <- file.path(directory, paste0(fraction, "-report.tsv"))
            report <- fread(path, colClasses = "character")
            if (scenario == "mixed" && fraction == "F2") {
                # Numeric-looking names must also retain their leading zeros.
                report[, Protein.Names := fifelse(Protein.Group == "000123", "000045", "678")]
            }
            if (scenario == "absent") report[, Protein.Names := NULL]
            fwrite(report, path, sep = "\t", na = "")
        }
    }

    previous <- getwd()
    on.exit(setwd(previous))
    setwd(directory)
    output <- system2(
        file.path(R.home("bin"), "Rscript"),
        args = shQuote(c(script, "--manifest", "diann-reports.csv", "--acquisitions", "acquisitions.tsv",
                         "--dataset-id", "regression", "--qvalue", "0.01")),
        stdout = TRUE,
        stderr = TRUE
    )
    if (!is.null(attr(output, "status")) && attr(output, "status") != 0L) {
        stop(paste(c(paste("Aggregation failed:", scenario), output), collapse = "\n"))
    }

    proteins <- fread("regression-report.pg_matrix.tsv", colClasses = "character", na.strings = NULL)
    expected_groups <- c("000123", "123")
    stopifnot(nrow(proteins) == 2L, setequal(proteins$Protein.Group, expected_groups))
    proteins <- proteins[match(expected_groups, Protein.Group)]
    stopifnot(
        identical(proteins$Protein.Ids, expected_groups),
        isTRUE(all.equal(as.numeric(proteins[["001"]]), c(300, 100))),
        isTRUE(all.equal(as.numeric(proteins[["002"]]), c(450, 200)))
    )
    if (scenario == "absent") {
        stopifnot(!"Protein.Names" %in% names(proteins))
    } else {
        expected_names <- if (scenario == "blank") c("", "") else c("000045", "678")
        stopifnot(identical(proteins$Protein.Names, expected_names))
    }
    report <- fread("regression-report.tsv", colClasses = "character")
    coverage <- fread("regression-report.fraction_coverage.tsv", colClasses = "character")
    stopifnot(
        setequal(report$Protein.Group, expected_groups),
        setequal(report$Protein.Ids, expected_groups),
        setequal(report$Run, c("001", "002")),
        setequal(coverage$fraction_id, c("01", "02"))
    )
    cat("Passed annotation regression:", scenario, "\n")
    invisible(NULL)
}


#' Check blank, mixed, and absent protein names without running DIA-NN searches.
#'
#' @return Invisibly returns NULL after all regression cases pass.
main <- function() {
    invocation <- grep("^--file=", commandArgs(), value = TRUE)
    fixtures <- dirname(normalizePath(sub("^--file=", "", invocation)))
    script <- normalizePath(file.path(fixtures, "../../src/AggregateDIANNQuantitation.R"))
    workspace <- tempfile("diann-annotation-regression-")
    dir.create(workspace)
    on.exit(unlink(workspace, recursive = TRUE))
    for (scenario in c("blank", "mixed", "absent")) {
        run_case(scenario, fixtures, script, workspace)
    }
    invisible(NULL)
}

main()
