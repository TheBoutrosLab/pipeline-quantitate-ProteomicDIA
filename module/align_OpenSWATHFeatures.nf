include { toolOptions } from './quantitation_options.nf'

/** Align candidate peak groups across multiple acquisitions within a fraction. */
process align_OpenSWATHFeatures {
    container params.docker_image_msproteomicstools

    input:
        tuple(
            val(fraction_id),
            path(candidates),
            path(assays)
        )

    output:
        tuple(
            val(fraction_id),
            path("${fraction_id}-aligned.tsv"),
            path(assays),
            emit: aligned
        )
        path("${fraction_id}-tric.yaml"), emit: diagnostics

    script:
        def options = toolOptions(params['TRIC'], '--')
        """
        set -euo pipefail
        feature_alignment.py \\
            --in ${candidates}/*.tsv \\
            --out ${fraction_id}-aligned.tsv \\
            --out_meta ${fraction_id}-tric.yaml \\
            --readmethod minimal \\
            --file_format openswath \\
            ${options}
        test -s ${fraction_id}-aligned.tsv
        """
}
