process VCFCACHE_LOOKUP {
    tag "${meta.id}:${meta.recipe}"
    label 'process_medium'
    container 'ghcr.io/julius-muller/vcfcache:0.7.0'

    input:
    tuple val(meta), path(sample), path(index), path(cache, stageAs: 'annotation_cache')

    output:
    tuple val(meta), path('lookup'), eval("bcftools index -n lookup/misses.vcf.gz"), emit: bundle
    tuple val("${task.process}"), val('vcfcache'), eval('vcfcache --version'), topic: versions, emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    if (!meta.id || !meta.recipe || ![meta.id, meta.recipe].every { it ==~ /[A-Za-z0-9_][A-Za-z0-9._-]*/ })
        error 'Supply filename-safe meta.id and meta.recipe'
    if (!(index.name in [sample.name + '.tbi', sample.name + '.csi']))
        error 'Stage a matching input index'
    """
    vcfcache lookup -a annotation_cache -i '${sample}' -o lookup --threads ${task.cpus}
    """

    stub:
    """
    mkdir lookup
    bcftools view -Oz --write-index=tbi -o lookup/misses.vcf.gz '${sample}'
    echo '{}' > lookup/statistics.json
    touch lookup/manifest.json
    """
}
