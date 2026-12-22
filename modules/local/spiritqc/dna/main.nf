process SPIRITQC_DNA {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/mityasmirnov/spiritqc:0.1.1dev-f3d2e03"

    input:
    tuple val(meta), path(pairs), path(samples), path(ancestry)
    path samplesheet

    output:
    tuple val(meta), path("${prefix}.dna_pairs.tsv"), emit: pairs
    tuple val(meta), path("${prefix}.dna_sex.tsv")  , emit: sex
    tuple val(meta), path("${prefix}.ancestry.tsv") , emit: ancestry, optional: true
    tuple val("${task.process}"), val("spiritqc"), eval("spiritqc --version"), topic: versions, emit: versions_spiritqc

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    spiritqc dna \\
        --samplesheet ${samplesheet} \\
        --pairs ${pairs} \\
        --samples ${samples} \\
        ${ancestry ? "--ancestry ${ancestry}" : ""} \\
        --prefix ${prefix} \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.dna_pairs.tsv ${prefix}.dna_sex.tsv
    """
}
