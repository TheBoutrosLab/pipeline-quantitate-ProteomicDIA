/** Reject decoys in the complete upstream library before OpenSWATH preparation. */
process validate_EasyPQPLibrary {
    container params.docker_image_pyopenms
    containerOptions params.project_script_mount_options

    input:
        path(library, stageAs: 'library.tsv')

    output:
        path(library), emit: validated

    script:
        """
        set -euo pipefail
        python3 ${projectDir}/src/ValidateEasyPQPLibrary.py \\
            --input ${library}
        """
}
