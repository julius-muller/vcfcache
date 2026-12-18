process VCFCACHE_MERGE {
    tag "${meta.id}:${meta.recipe}"
    label 'process_medium'
    container 'ghcr.io/julius-muller/vcfcache:0.7.0'

    input:
    tuple val(meta), path(bundle, stageAs: 'lookup'), path(annotated, stageAs: 'external/*')

    output:
    tuple val(meta), path("${prefix}.vcf.gz"), path("${prefix}.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("${prefix}.lookup.json"), path("${prefix}.vcf.gz.statistics.json"), emit: stats
    tuple val("${task.process}"), val('vcfcache'), eval('vcfcache --version'), topic: versions, emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}.${meta.recipe}"
    def input = annotated ? "-i '${annotated}'" : ''
    def args = task.ext.args ?: ''
    """
    vcfcache merge -d lookup ${input} -o '${prefix}.vcf.gz' --threads ${task.cpus} ${args}
    cp lookup/statistics.json '${prefix}.lookup.json'
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}.${meta.recipe}"
    """
    touch '${prefix}.vcf.gz' '${prefix}.vcf.gz.tbi' '${prefix}.lookup.json' '${prefix}.vcf.gz.statistics.json'
    """
}
