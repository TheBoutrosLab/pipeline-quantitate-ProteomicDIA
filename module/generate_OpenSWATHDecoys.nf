include { optionalParameter; toolOptions } from './quantitation_options.nf'

/** Generate native target/decoy assays independently for each fraction. */
process generate_OpenSWATHDecoys {
    container params.docker_image_openms

    input:
        tuple(
            val(fraction_id),
            path(targets),
            path(library)
        )

    output:
        tuple(
            val(fraction_id),
            path("${fraction_id}-assays.pqp"),
            path(library),
            emit: assays
        )

    script:
        def options = toolOptions(optionalParameter(params, 'OpenSwathDecoyGenerator') ?: [:], '-')
        """
        set -euo pipefail
        OpenSwathDecoyGenerator \\
            -in ${targets} \\
            -out ${fraction_id}-assays.pqp \\
            ${options} \\
            -threads ${task.cpus}
        """
}
