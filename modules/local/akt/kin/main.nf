process AKT_KIN {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/akt:0.3.3--h5ca1c30_7' :
        'quay.io/biocontainers/akt:0.3.3--h5ca1c30_7' }"

    input:
    tuple val(meta), path(vcf), path(index)

    output:
    tuple val(meta), path("${prefix}.kin"), emit: kin
    tuple val("${task.process}"), val('akt'), eval("akt 2>&1 | sed -n 's/^Version:\\s*//p'"), topic: versions, emit: versions_akt

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    // KING-robust estimator; every pair (the SPIRIT IBS0 rule needs the unrelated pairs); autosomal input expected
    """
    akt kin -M 1 --force -@ ${task.cpus} ${args} ${vcf} > ${prefix}.kin
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.kin
    """
}
