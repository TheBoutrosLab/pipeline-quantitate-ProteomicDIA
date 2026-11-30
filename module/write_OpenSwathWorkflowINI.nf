include { quoteArgument } from './quantitation_options.nf'

/** Write only explicit overrides; the quantitation executable supplies defaults. */
process write_OpenSwathWorkflowINI {
    container params.docker_image_pyopenms
    containerOptions params.project_script_mount_options

    input:
        val(options_json)
        path(base_ini, stageAs: 'base/*')

    output:
        path('OpenSwathWorkflow.ini'), emit: ini

    script:
        def settings = quoteArgument(options_json)
        def baseOption = base_ini ? "--base-ini ${quoteArgument(base_ini)}" : ''
        """
        set -euo pipefail
        printf '%s' ${settings} > OpenSwathWorkflow.json
        python3 ${projectDir}/src/WriteOpenMSINI.py \\
            --tool OpenSwathWorkflow \\
            --parameters OpenSwathWorkflow.json \\
            ${baseOption} \\
            --output OpenSwathWorkflow.ini
        """
}
