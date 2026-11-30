include { pyprophetOptions } from './quantitation_options.nf'

/** Train one peak-group scoring model across every sample and fraction. */
process score_OpenSWATHPeakGroups {
    container params.docker_image_pyprophet

    input:
        path(features)

    output:
        path('cohort-scored.osw'), emit: scored
        path('*.pdf'), optional: true, emit: qc

    script:
        def options = pyprophetOptions(params['PyProphet'].get('score') ?: [:])
        """
        set -euo pipefail
        pyprophet score \\
            --in ${features} \\
            --out cohort-scored.osw \\
            --level ms2 \\
            --threads ${task.cpus} \\
            ${options}
        """
}
