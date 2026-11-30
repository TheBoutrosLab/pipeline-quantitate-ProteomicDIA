/** Split candidates by acquisition metadata after sample/cohort inference. */
process split_OpenSWATHCandidates {
    container params.docker_image_pyprophet
    containerOptions params.project_script_mount_options

    input:
        path(candidates)
        path(metadata)

    output:
        path('fraction-candidates'), emit: fractions

    script:
        """
        set -euo pipefail
        python3 ${projectDir}/src/SplitOpenSWATHCandidates.py \\
            --input ${candidates} \\
            --metadata ${metadata} \\
            --output fraction-candidates
        """
}
