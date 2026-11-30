include { pyprophetOptions } from './quantitation_options.nf'

/** Estimate sample-level and global peptide confidence once across the complete cohort. */
process infer_OpenSWATHPeptide {
    container params.docker_image_pyprophet

    input:
        path(features)

    output:
        path('cohort-peptide.osw'), emit: inferred
        path('*.pdf'), optional: true, emit: qc

    script:
        def options = pyprophetOptions(params['PyProphet'].get('infer-peptide') ?: [:])
        """
        set -euo pipefail

        pyprophet infer peptide \\
            --in ${features} \\
            --out cohort-peptide-sample.osw \\
            --context experiment-wide ${options}

        pyprophet infer peptide \\
            --in cohort-peptide-sample.osw \\
            --out cohort-peptide.osw \\
            --context global ${options}
        """
}
