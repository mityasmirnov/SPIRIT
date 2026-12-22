process SPIRITQC_DNAPROT {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/mityasmirnov/spiritqc:0.2.0"

    input:
    tuple val(meta), path(prepared), path(model)
    path samplesheet

    output:
    tuple val(meta), path("${prefix}.pairs.tsv")  , emit: pairs
    tuple val(meta), path("${prefix}.calls.tsv")  , emit: calls
    tuple val("${task.process}"), val("spiritqc"), eval("spiritqc --version"), topic: versions, emit: versions_spiritqc

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    export OMP_NUM_THREADS=${task.cpus} OPENBLAS_NUM_THREADS=${task.cpus} MKL_NUM_THREADS=${task.cpus}
    spiritqc dnaprot-score --prepared ${prepared} --model ${model} --samplesheet ${samplesheet} \\
        --out ${prefix}.parquet ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.pairs.tsv ${prefix}.calls.tsv
    """
}
