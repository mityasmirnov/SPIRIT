process PLINK2_KING {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d0/d0745d58f97f7ada3bad4ece2d69f97922da71c47cb4530cce8d7264b8142990/data' :
        'community.wave.seqera.io/library/plink2:2.0.0a7.post13--1df32678f52384f3' }"

    input:
    tuple val(meta), path(vcf), path(index)

    output:
    tuple val(meta), path("${prefix}.kin0.zst"), emit: kin0
    tuple val("${task.process}"), val('plink2'), eval("plink2 --version 2>&1 | sed 's/^PLINK v//; s/ .*//'"), topic: versions, emit: versions_plink2

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    // every pair is written (compressed): the SPIRIT IBS0 rule needs the unrelated pairs as its baseline
    """
    plink2 \\
        --vcf ${vcf} \\
        --double-id \\
        --allow-extra-chr \\
        --chr 1-22 \\
        --set-all-var-ids @:# \\
        --max-alleles 2 \\
        --make-king-table zs \\
        --threads ${task.cpus} \\
        --out ${prefix} \\
        ${args}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | zstd -q > ${prefix}.kin0.zst
    """
}
