process SPIRITQC_DNAPROT_CV {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/mityasmirnov/spiritqc:0.2.0"

    input:
    tuple val(meta), path(prepared)

    output:
    tuple val(meta), path("${prefix}.cv"), emit: cv
    tuple val("${task.process}"), val("spiritqc"), eval("spiritqc --version"), topic: versions, emit: versions_spiritqc

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} MKL_NUM_THREADS=${task.cpus}
    spiritqc dnaprot-cv --prepared ${prepared} --out ${prefix}.cv ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir ${prefix}.cv
    touch ${prefix}.cv/pair_scores.parquet ${prefix}.cv/routes_summary.csv ${prefix}.cv/three_way_cv_heldout.csv ${prefix}.cv/thresholds.json
    """
}
