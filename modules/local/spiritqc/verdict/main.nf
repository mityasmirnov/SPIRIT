process SPIRITQC_VERDICT {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    // ponytail: image built locally from docker/Dockerfile until it is published to a registry
    container "ghcr.io/mityasmirnov/spiritqc:0.1.0dev"

    input:
    tuple val(meta), path(pairs, stageAs: 'pairs/*'), path(sex, stageAs: 'sex/*'), path(ancestry), path(freemix, stageAs: 'freemix/*')
    path samplesheet

    output:
    tuple val(meta), path("${prefix}.pairs.tsv")      , emit: pairs
    tuple val(meta), path("${prefix}.samples.tsv")    , emit: samples
    tuple val(meta), path("${prefix}.*_mqc.tsv")      , emit: mqc
    tuple val("${task.process}"), val("spiritqc"), eval("spiritqc --version"), topic: versions, emit: versions_spiritqc

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    spiritqc verdict \\
        --samplesheet ${samplesheet} \\
        --pairs ${pairs} \\
        --sex ${sex} \\
        ${ancestry ? "--ancestry ${ancestry}" : ""} \\
        ${freemix ? "--freemix ${freemix}" : ""} \\
        --prefix ${prefix} \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.pairs.tsv ${prefix}.samples.tsv ${prefix}.samples_mqc.tsv
    """
}
