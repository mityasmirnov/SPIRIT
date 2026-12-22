process SPIRITQC_DNA_RNA {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/mityasmirnov/spiritqc:0.2.0"

    input:
    tuple val(meta), path(dna_vcf), path(rna_vcfs, stageAs: 'rna/*')
    path samplesheet

    output:
    tuple val(meta), path("${prefix}.pairs.tsv"), emit: pairs
    tuple val("${task.process}"), val("spiritqc"), eval("spiritqc --version"), topic: versions, emit: versions_spiritqc

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}.dna_rna"
    """
    spiritqc dna-rna --samplesheet ${samplesheet} --dna-vcf ${dna_vcf} --rna-dir rna \\
        --out ${prefix}.pairs.tsv ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.dna_rna"
    """
    touch ${prefix}.pairs.tsv
    """
}
