/** Produce cohort-level precursor, peptide, and protein-group quantities. */
process aggregate_OpenSWATHQuantitation {
    container params.docker_image_diann_rpackage
    containerOptions params.project_script_mount_options
    publishDir path: "${params.output_dir_base}/output/OpenSWATH", mode: 'copy', saveAs: { name -> name.replaceFirst('^results/', '') }

    input:
        tuple(
            path(manifest),
            path(reports),
            path(assays),
            path(acquisitions),
            path(diagnostics)
        )

    output:
        path('results/*'), emit: results

    script:
        """
        set -euo pipefail
        mkdir results
        cp -Lr ${diagnostics} results/diagnostics
        cp ${acquisitions} results/acquisitions.tsv
        Rscript ${projectDir}/src/AggregateOpenSWATHQuantitation.R \\
            --manifest ${manifest} \\
            --acquisitions ${acquisitions} \\
            --dataset-id ${params.dataset_id} \\
            --qvalue ${params.AggregateOpenSWATHQuantitation.qvalue} \\
            --normalization ${params.AggregateOpenSWATHQuantitation.normalization} \\
            --peptide-qvalue ${params.AggregateOpenSWATHQuantitation.peptide_qvalue} \\
            --protein-qvalue ${params.AggregateOpenSWATHQuantitation.protein_qvalue}

        cd results
        find . -type f ! -name output.sha512 -print0 | sort -z | xargs -0 -r sha512sum > output.sha512
        """
}
