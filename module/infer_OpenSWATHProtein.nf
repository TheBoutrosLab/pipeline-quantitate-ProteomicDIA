include { pyprophetOptions } from './quantitation_options.nf'

/** Estimate sample-level and global protein confidence once across the complete cohort. */
process infer_OpenSWATHProtein {
    container params.docker_image_pyprophet

    input:
        path(features)

    output:
        path('cohort-protein.osw'), emit: inferred
        path('*.pdf'), optional: true, emit: qc

    script:
        def options = pyprophetOptions(params['PyProphet'].get('infer-protein') ?: [:])
        """
        set -euo pipefail
        pyprophet infer protein \\
            --in ${features} \\
            --out cohort-protein-sample.osw \\
            --context experiment-wide ${options}

        pyprophet infer protein \\
            --in cohort-protein-sample.osw \\
            --out cohort-protein.osw \\
            --context global ${options}
        """
}
