/** Select confident native peak groups for a single acquisition without alignment. */
process select_OpenSWATHFeatures {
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
            path("${fraction_id}-selected.tsv"),
            path(assays),
            emit: selected
        )

    script:
        """
        set -euo pipefail
        python3 ${projectDir}/src/SelectOpenSWATHFeatures.py \\
            --input ${candidates} \\
            --mapping ${acquisitions} \\
            --output ${fraction_id}-selected.tsv \\
            --qvalue ${params.AggregateOpenSWATHQuantitation.qvalue}
        test -s ${fraction_id}-selected.tsv
        """
}
