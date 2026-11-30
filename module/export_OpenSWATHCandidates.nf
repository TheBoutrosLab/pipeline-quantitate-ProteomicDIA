include { pyprophetOptions } from './quantitation_options.nf'

/** Export native candidates with global confidence, including protein-unassigned peptides. */
process export_OpenSWATHCandidates {
    container params.docker_image_pyprophet
    containerOptions params.project_script_mount_options

    input:
        path(features)

    output:
        path('cohort-candidates.tsv'), emit: candidates

    script:
        def options = pyprophetOptions(params['PyProphet'].get('export') ?: [:])
        """
        set -euo pipefail
        python3 ${projectDir}/src/ExportOpenSWATHCandidates.py \\
            --in ${features} \\
            --out cohort-candidates.tsv \\
            ${options}
        """
}
