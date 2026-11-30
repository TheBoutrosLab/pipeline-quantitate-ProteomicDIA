include { optionalParameter; quoteArgument } from './quantitation_options.nf'

/** Extract and score candidate peak groups for one acquisition. */
process quantitate_OpenSWATH {
    container params.docker_image_openms
    stageInMode params.copy_inputs_to_work ? 'copy' : 'symlink'

    input:
        tuple(
            val(fraction_id),
            val(run_id),
            path(acquisition, stageAs: 'input/*'),
            path(assays),
            path(auxiliary, stageAs: 'auxiliary/*')
        )
        path(workflow_ini)

    output:
        tuple(
            val(fraction_id),
            path("${run_id}.osw"),
            emit: features
        )
        path("${run_id}.sqMass"), optional: true, emit: chromatograms

    script:
        def quote = { value -> quoteArgument(value) }
        def iniOption = workflow_ini ? "-ini ${quote(workflow_ini)}" : ''
        def staged = auxiliary.collectEntries { [(it.name): it] }
        def optional = ['openswath_calibrants': '-Calibration:files:linear_irt_file',
                        'openswath_rt_norm': '-Calibration:rt_norm',
                        'openswath_windows': '-swath_windows_file'].collect { key, flag ->
            optionalParameter(params, key) ? "${flag} ${quote(staged[new File(params[key].toString()).name])}" : ''
        }.join(' ')
        def suffix = acquisition.name.toLowerCase().endsWith('.d') ? '.d' : '.mzML'
        def chromatograms = params.openswath_save_chromatograms ? "-out_chrom ${run_id}.sqMass" : ''
        """
        set -euo pipefail
        ln -s ${quote(acquisition)} ${run_id}${suffix}
        OpenSwathWorkflow ${iniOption} ${optional} \\
            -in ${run_id}${suffix} \\
            -tr ${quote(assays)} \\
            -out_features ${run_id}.osw \\
            ${chromatograms} \\
            -threads ${task.cpus}
        test -s ${run_id}.osw
        """
}
