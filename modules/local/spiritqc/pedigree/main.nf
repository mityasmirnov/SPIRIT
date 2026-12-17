process SPIRITQC_PEDIGREE {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/mityasmirnov/spiritqc:0.1.1dev-c818d6c"

    input:
    tuple val(meta), path(pairs), path(sex, stageAs: 'sex/*')
    path samplesheet

    output:
    tuple val(meta), path("${prefix}.ped")                    , emit: ped
    tuple val(meta), path("${prefix}.pedigree_review.tsv")    , emit: review
    tuple val(meta), path("${prefix}.pedigree_review_mqc.tsv"), emit: mqc
    tuple val("${task.process}"), val("spiritqc"), eval("spiritqc --version"), topic: versions, emit: versions_spiritqc

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    spiritqc pedigree \\
        --samplesheet ${samplesheet} \\
        --pairs ${pairs} \\
        --sex ${sex} \\
        --prefix ${prefix} \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.ped ${prefix}.pedigree_review.tsv ${prefix}.pedigree_review_mqc.tsv
    """
}
