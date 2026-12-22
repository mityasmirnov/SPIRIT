process SPIRITQC_DNAPROT_FIT {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/mityasmirnov/spiritqc:0.2.0"

    input:
    tuple val(meta), path(prepared), path(cv)

    output:
    tuple val(meta), path("${prefix}.model"), emit: model
    tuple val("${task.process}"), val("spiritqc"), eval("spiritqc --version"), topic: versions, emit: versions_spiritqc

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} MKL_NUM_THREADS=${task.cpus}
    spiritqc dnaprot-fit --prepared ${prepared} --cv ${cv}/pair_scores.parquet --thresholds ${cv}/thresholds.json \\
        --out ${prefix}.model ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir ${prefix}.model
    touch ${prefix}.model/model.json
    """
}
