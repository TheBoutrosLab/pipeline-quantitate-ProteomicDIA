include { optionalParameter; quoteArgument } from './quantitation_options.nf'

/** Merge every acquisition with sample runs and distinct fraction assay IDs. */
process merge_OpenSWATHFeatures {
    container params.docker_image_pyprophet
    containerOptions params.project_script_mount_options

    input:
        tuple(
            val(entries),
            path(features, stageAs: 'features/*', arity: '1..*'),
            path(libraries, stageAs: 'source-libraries/*')
        )

    output:
        path('cohort-merged.osw'), emit: merged
        path('assay-metadata'), emit: metadata

    script:
        def settings = quoteArgument(groovy.json.JsonOutput.toJson(entries))
        def decoyOptions = optionalParameter(params, 'OpenSwathDecoyGenerator') ?: [:]
        def decoyTag = quoteArgument(decoyOptions.get('decoy_tag') ?: 'DECOY_')
        """
        set -euo pipefail
        printf '%s' ${settings} > acquisition-inputs.json
        python3 ${projectDir}/src/MergeOpenSWATHFeatures.py \\
            --entries acquisition-inputs.json \\
            --output cohort-merged.osw \\
            --metadata assay-metadata \\
            --decoy-tag ${decoyTag}
        """
}
