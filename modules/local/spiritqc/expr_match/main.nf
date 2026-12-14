process SPIRITQC_EXPR_MATCH {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/spiritqc:0.1.0dev"

    input:
    tuple val(meta), path(matrix_a, stageAs: 'a/*'), path(matrix_b, stageAs: 'b/*')
    path samplesheet

    output:
    tuple val(meta), path("${prefix}.expr_pairs.tsv"), emit: pairs
    tuple val("${task.process}"), val("spiritqc"), eval("spiritqc --version"), topic: versions, emit: versions_spiritqc

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    spiritqc expr-match \\
        --samplesheet ${samplesheet} \\
        --matrix-a ${matrix_a} \\
        --matrix-b ${matrix_b} \\
        --modality-a ${meta.modality_a} \\
        --modality-b ${meta.modality_b} \\
        --out ${prefix}.expr_pairs.tsv \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.expr_pairs.tsv
    """
}
