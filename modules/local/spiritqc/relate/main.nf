process SPIRITQC_RELATE {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/mityasmirnov/spiritqc:0.1.1dev-c818d6c"

    input:
    tuple val(meta), path(result), path(somalier_pairs)
    val tool
    path samplesheet

    output:
    tuple val(meta), path("${prefix}.pairs.tsv"), emit: pairs
    tuple val("${task.process}"), val("spiritqc"), eval("spiritqc --version"), topic: versions, emit: versions_spiritqc

    script:
    prefix = task.ext.prefix ?: "${meta.id}.${tool}"
    """
    spiritqc relate --tool ${tool} --input ${result} --somalier ${somalier_pairs} --samplesheet ${samplesheet} \\
        --out ${prefix}.pairs.tsv
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.${tool}"
    """
    touch ${prefix}.pairs.tsv
    """
}
