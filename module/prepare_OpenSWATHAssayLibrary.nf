include { optionalParameter; toolOptions } from './quantitation_options.nf'

/** Select target transitions and write one target-only assay library per fraction. */
process prepare_OpenSWATHAssayLibrary {
    container params.docker_image_openms

    input:
        tuple(
            val(fraction_id),
            path(library, stageAs: 'library.tsv')
        )

    output:
        tuple(
            val(fraction_id),
            path("${fraction_id}-targets.pqp"),
            path("${fraction_id}-library.tsv"),
            emit: targets
        )

    script:
        def options = toolOptions(optionalParameter(params, 'OpenSwathAssayGenerator') ?: [:], '-')
        """
        set -euo pipefail
        ln -s ${library} ${fraction_id}-library.tsv
        OpenSwathAssayGenerator \\
            -in ${library} \\
            -out ${fraction_id}-targets.pqp \\
            ${options} \\
            -threads ${task.cpus}
        """
}
