process SPIRITQC_DNAPROT_PREPARE {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "ghcr.io/mityasmirnov/spiritqc:0.2.0"

    input:
    tuple val(meta), path(vcf), path(site_gene), path(gene_z), path(peptide_z), path(lof), path(persons), path(proteomes)

    output:
    tuple val(meta), path("${prefix}.prepared"), emit: prepared
    tuple val("${task.process}"), val("spiritqc"), eval("spiritqc --version"), topic: versions, emit: versions_spiritqc

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    spiritqc dnaprot-prepare \\
        --vcf ${vcf} \\
        --site-gene ${site_gene} \\
        --gene-z ${gene_z} \\
        ${peptide_z ? "--peptide-z ${peptide_z}" : ""} \\
        ${lof ? "--lof ${lof}" : ""} \\
        --persons ${persons} \\
        --proteomes ${proteomes} \\
        --out ${prefix}.prepared \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir ${prefix}.prepared
    """
}
