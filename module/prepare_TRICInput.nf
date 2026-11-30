/** Adapt candidate identities and split runs only for the multi-sample TRIC route. */
process prepare_TRICInput {
    container params.docker_image_pyprophet
    containerOptions params.project_script_mount_options

    input:
        tuple(
            val(fraction_id),
            path(candidates),
            path(assays),
            path(acquisitions)
        )

    output:
        tuple(
            val(fraction_id),
            path('tric-input'),
            path(assays),
            emit: prepared
        )

    script:
        """
        set -euo pipefail
        python3 ${projectDir}/src/PrepareTRICInput.py \\
            --input ${candidates} \\
            --mapping ${acquisitions} \\
            --output tric-input
        """
}
