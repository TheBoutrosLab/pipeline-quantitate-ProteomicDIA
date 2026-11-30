include { quoteArgument } from './quantitation_options.nf'

/** Stage fraction results and provenance with a portable relative-path manifest. */
process write_OpenSWATHReportManifest {
    container params.docker_image_pyprophet
    containerOptions params.project_script_mount_options

    input:
        tuple(
            val(entries),
            path(reports),
            path(assays),
            val(acquisition_entries),
            path(diagnostics, stageAs: 'diagnostics/*')
        )

    output:
        tuple(
            path('openswath-reports.csv'),
            path(reports),
            path(assays),
            path('acquisitions.tsv'),
            path('diagnostics'),
            emit: manifest
        )

    script:
        def reportJson = quoteArgument(groovy.json.JsonOutput.toJson(entries))
        def acquisitionJson = quoteArgument(groovy.json.JsonOutput.toJson(acquisition_entries))
        """
        set -euo pipefail
        mkdir -p diagnostics
        printf '%s' ${reportJson} > reports.json
        printf '%s' ${acquisitionJson} > acquisitions.json
        python3 ${projectDir}/src/WriteOpenSWATHReportManifest.py \\
          --entries reports.json \\
          --acquisitions acquisitions.json
        """
}
