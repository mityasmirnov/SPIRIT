process SPIRITQC_EXPR_SEX {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/spiritqc:0.1.0dev"

    input:
    tuple val(meta), path(matrix)
    path samplesheet

    output:
    tuple val(meta), path("${prefix}.expr_sex.tsv"), emit: sex
    tuple val("${task.process}"), val("spiritqc"), eval("spiritqc --version"), topic: versions, emit: versions_spiritqc

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    spiritqc expr-sex \\
        --samplesheet ${samplesheet} \\
        --matrix ${matrix} \\
        --modality ${meta.modality} \\
        --out ${prefix}.expr_sex.tsv \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.expr_sex.tsv
    """
}
