#!/usr/bin/env nextflow

import nextflow.splitter.CsvSplitter

nextflow.enable.dsl = 2

include { optionalParameter } from './module/quantitation_options.nf'

include { quantitate_DIANN } from './module/quantitate_DIANN.nf'
include { split_EasyPQPLibrary } from './module/split_EasyPQPLibrary.nf'
include { write_DIANNReportManifest } from './module/write_DIANNReportManifest.nf'
include { aggregate_DIANNQuantitation } from './module/aggregate_DIANNQuantitation.nf'

include { validate_EasyPQPLibrary } from './module/validate_EasyPQPLibrary.nf'
include { generate_OpenSWATHDecoys } from './module/generate_OpenSWATHDecoys.nf'
include { prepare_OpenSWATHAssayLibrary } from './module/prepare_OpenSWATHAssayLibrary.nf'
include { write_OpenSwathWorkflowINI } from './module/write_OpenSwathWorkflowINI.nf'
include { quantitate_OpenSWATH } from './module/quantitate_OpenSWATH.nf'
include { merge_OpenSWATHFeatures } from './module/merge_OpenSWATHFeatures.nf'
include { score_OpenSWATHPeakGroups } from './module/score_OpenSWATHPeakGroups.nf'
include { infer_OpenSWATHPeptide } from './module/infer_OpenSWATHPeptide.nf'
include { infer_OpenSWATHProtein } from './module/infer_OpenSWATHProtein.nf'
include { export_OpenSWATHCandidates } from './module/export_OpenSWATHCandidates.nf'
include { split_OpenSWATHCandidates } from './module/split_OpenSWATHCandidates.nf'
include { prepare_TRICInput } from './module/prepare_TRICInput.nf'
include { select_OpenSWATHFeatures } from './module/select_OpenSWATHFeatures.nf'
include { align_OpenSWATHFeatures } from './module/align_OpenSWATHFeatures.nf'
include { write_OpenSWATHReportManifest } from './module/write_OpenSWATHReportManifest.nf'
include { aggregate_OpenSWATHQuantitation } from './module/aggregate_OpenSWATHQuantitation.nf'

/** Stable run IDs keep paths and biological names out of tool-generated IDs. */
def acquisitionEntries(fraction, names, acquisitions) {
    (0..<names.size()).collect { i ->
        def identifier = UUID.nameUUIDFromBytes("${fraction}\t${names[i]}".getBytes('UTF-8'))
        [run_id: 'run_' + identifier.toString().replace('-', ''),
         sample_name: names[i], fraction_id: fraction,
         acquisition: acquisitions[i].toRealPath().toString()]
    }
}

/** Read and validate the complete cohort before constructing workflow channels. */
def readSamples(String inputCsv) {
    def csv = file(inputCsv)
    def rows = new CsvSplitter().target(csv).options(header: true, quote: '"').list()
    if (!rows) error "Input CSV has no samples: ${csv}"
    if (!rows[0].containsKey('sample_name') || !rows[0].containsKey('path')) {
        error "${csv} must contain sample_name and path columns"
    }
    def fractionated = rows[0].containsKey('fraction_id')
    if (fractionated != params.library_has_fractions) {
        error 'fraction_id must be present in both the input CSV and EasyPQP library, or neither'
    }
    def pairs = [] as Set
    def names = [] as Set
    def paths = [] as Set
    def entries = rows.collect { row ->
        def sample = row.sample_name?.trim()
        def fraction = fractionated ? row.fraction_id?.trim() : 'unfractionated'
        if (!(sample ==~ /[A-Za-z0-9][A-Za-z0-9._-]*/) || sample in ['.', '..'] ||
            !(fraction ==~ /[A-Za-z0-9][A-Za-z0-9._-]*/) || fraction in ['.', '..']) {
            error "Invalid sample_name or fraction_id in ${csv}: ${sample}, ${fraction}"
        }
        if (!pairs.add("${sample}\t${fraction}")) error "Duplicate sample/fraction pair: ${sample}, ${fraction}"
        def rawPath = row.path?.trim()
        if (!rawPath) error "Missing acquisition path for ${sample}, ${fraction}"
        def acquisition = file(rawPath.startsWith('/') ? rawPath : "${csv.parent}/${rawPath}")
        if (!((acquisition.isFile() && acquisition.name.toLowerCase().endsWith('.mzml')) ||
              (acquisition.isDirectory() && acquisition.name.toLowerCase().endsWith('.d')))) {
            error "Input must be an existing mzML file or Bruker .d directory: ${acquisition}"
        }
        if (params.quantitation_method == 'OpenSWATH' && acquisition.isDirectory() &&
            !params.openswath_supports_bruker) {
            error 'The default OpenMS image cannot read Bruker .d: supply mzML, or override the image and openswath_supports_bruker for an OpenTIMS build'
        }
        if (!(acquisition.name ==~ /[A-Za-z0-9][^\t\r\n\/]*\.([mM][zZ][mM][lL]|[dD])/)) {
            error "Invalid acquisition name: ${acquisition.name}"
        }
        if (!names.add(acquisition.name.toLowerCase()) || !paths.add(acquisition.toRealPath().toString())) {
            error "Duplicate acquisition name or path: ${acquisition}"
        }
        [sample: sample, fraction: fraction, acquisition: acquisition]
    }
    def fractionsBySample = entries.groupBy { it.sample }.collectEntries { sample, records ->
        [(sample): records.collect { it.fraction }.toSet()]
    }
    def expectedFractions = entries.collect { it.fraction }.toSet()
    fractionsBySample.each { sample, fractions ->
        def missing = expectedFractions - fractions
        if (missing) {
            error "All samples must have the same fraction IDs; ${sample} is missing: ${missing.sort()}"
        }
    }
    def fastaPath = optionalParameter(params, 'fasta')
    def references = [file(params.library)] + (fastaPath ? [file(fastaPath)] : [])
    def groups = entries.groupBy { it.fraction }.collect { fraction, group ->
        def ordered = group.sort { a, b -> a.sample <=> b.sample }
        tuple(fraction, params.dataset_id, references, ordered*.sample, ordered*.acquisition)
    }.sort { it[0] }
    [sample_count: fractionsBySample.size(), groups: groups]
}

log.info """\
        ===============================================
        Q U A N T I T A T E   P R O T E O M I C   D I A
        ===============================================
        Boutros Lab
        Pipeline: ${workflow.manifest.name} ${workflow.manifest.version}
        Library: ${params.library}
        FASTA: ${optionalParameter(params, 'fasta') ?: 'none'}
        Samples: ${params.input_csv}
        Output: ${params.output_dir_base}
        Quantitation method: ${params.quantitation_method}
        """.stripIndent()

workflow {
    def cohort = readSamples(params.input_csv)
    def samples = Channel.fromList(cohort.groups)
    if (params.library.toString().toLowerCase().endsWith('.tsv')) {
        def librarySource = Channel.value(file(params.library))
        if (params.quantitation_method == 'OpenSWATH') {
            validate_EasyPQPLibrary(librarySource)
            librarySource = validate_EasyPQPLibrary.out.validated
        }
        def libraries = samples.map { fraction, dataset, references, names, acquisitions ->
            fraction
        }.combine(librarySource)
        split_EasyPQPLibrary(libraries)
        samples = samples.join(split_EasyPQPLibrary.out.prepared)
            .map { fraction, dataset, references, names, acquisitions, library ->
                tuple(fraction, dataset, [library] + references.drop(1), names, acquisitions)
            }
    }
    if (params.quantitation_method == 'DIA-NN') {
        quantitate_DIANN(samples)
        if (params.library_has_fractions) {
            write_DIANNReportManifest(quantitate_DIANN.out.report_manifest.collect(flat: false),
                                      quantitate_DIANN.out.acquisition_manifest.collect(flat: false))
            aggregate_DIANNQuantitation(write_DIANNReportManifest.out.manifest)
        }
    }
    if (params.quantitation_method == 'OpenSWATH') {
        def libraries = split_EasyPQPLibrary.out.prepared
        def mappings = samples.map { fraction, dataset, references, names, acquisitions ->
            tuple(fraction, acquisitionEntries(fraction, names, acquisitions))
        }
        def auxiliary = ['openswath_calibrants', 'openswath_rt_norm', 'openswath_windows']
            .findAll { optionalParameter(params, it) }
            .collect { file(params[it]) }
        def workflowINI = Channel.value([])
        def iniDiagnostics = Channel.empty()
        if (optionalParameter(params, 'openswath_ini') || optionalParameter(params, 'OpenSwathWorkflow')) {
            write_OpenSwathWorkflowINI(
                groovy.json.JsonOutput.toJson(optionalParameter(params, 'OpenSwathWorkflow') ?: [:]),
                optionalParameter(params, 'openswath_ini') ? file(params.openswath_ini) : []
            )
            workflowINI = write_OpenSwathWorkflowINI.out.ini
            iniDiagnostics = write_OpenSwathWorkflowINI.out.ini
        }
        prepare_OpenSWATHAssayLibrary(libraries)
        generate_OpenSWATHDecoys(prepare_OpenSWATHAssayLibrary.out.targets)
        def extraction = samples.join(generate_OpenSWATHDecoys.out.assays).flatMap {
            fraction, dataset, references, names, acquisitions, assays, library ->
                def entries = acquisitionEntries(fraction, names, acquisitions)
                (0..<entries.size()).collect { i ->
                    tuple(fraction, entries[i].run_id, acquisitions[i], assays, auxiliary)
                }
        }
        quantitate_OpenSWATH(extraction, workflowINI)
        def merging = quantitate_OpenSWATH.out.features.groupTuple()
            .join(generate_OpenSWATHDecoys.out.assays).join(mappings)
            .collect(flat: false).map { rows ->
                def entries = rows.collect { fraction, features, assays, library, acquisitions ->
                    [fraction_id: fraction, library: "source-libraries/${library.name}",
                     acquisitions: acquisitions.collect { acquisition ->
                         acquisition + [osw: "features/${acquisition.run_id}.osw"]
                     }]
                }
                tuple(entries, rows.collectMany { it[1] }, rows.collect { it[3] })
            }
        merge_OpenSWATHFeatures(merging)
        def cohortFeatures = merge_OpenSWATHFeatures.out.merged
        score_OpenSWATHPeakGroups(cohortFeatures)
        infer_OpenSWATHPeptide(score_OpenSWATHPeakGroups.out.scored)
        infer_OpenSWATHProtein(infer_OpenSWATHPeptide.out.inferred)
        export_OpenSWATHCandidates(infer_OpenSWATHProtein.out.inferred)
        split_OpenSWATHCandidates(
            export_OpenSWATHCandidates.out.candidates,
            merge_OpenSWATHFeatures.out.metadata
        )
        def candidates = split_OpenSWATHCandidates.out.fractions.flatMap { directory ->
            cohort.groups.collect { group ->
                def fraction = group[0]
                tuple(fraction, directory.resolve("${fraction}-candidates.tsv"),
                      directory.resolve("${fraction}-assays.tsv"),
                      directory.resolve("${fraction}-acquisitions.json"))
            }
        }
        def selectedReports
        def alignmentDiagnostics = Channel.empty()
        if (cohort.sample_count > 1) {
            if (params.AggregateOpenSWATHQuantitation.qvalue > params['TRIC'].max_fdr_quality) {
                error 'TRIC candidate cutoff must cover the reporting cutoff for multi-sample alignment'
            }
            prepare_TRICInput(candidates)
            align_OpenSWATHFeatures(prepare_TRICInput.out.prepared)
            selectedReports = align_OpenSWATHFeatures.out.aligned
            alignmentDiagnostics = align_OpenSWATHFeatures.out.diagnostics
        } else {
            select_OpenSWATHFeatures(candidates)
            selectedReports = select_OpenSWATHFeatures.out.selected
        }
        def diagnostics = iniDiagnostics
            .mix(score_OpenSWATHPeakGroups.out.qc, infer_OpenSWATHPeptide.out.qc,
                 infer_OpenSWATHProtein.out.qc, alignmentDiagnostics)
            .flatten().collect()
        def acquisitions = mappings.map { fraction, entries -> entries }.flatten().collect()
        def collected = selectedReports.collect(flat: false).map { [it] }
            .combine(acquisitions.map { [it] }).combine(diagnostics.map { [it] }).map { reports, mapping, artifacts ->
                def entries = reports.collect { fraction, report, assay ->
                    [fraction_id: fraction, report_tsv: report.name, assay_tsv: assay.name]
                }
                tuple(entries, reports.collect { it[1] }, reports.collect { it[2] }, mapping, artifacts)
            }
        write_OpenSWATHReportManifest(collected)
        aggregate_OpenSWATHQuantitation(write_OpenSWATHReportManifest.out.manifest)
    }
}
