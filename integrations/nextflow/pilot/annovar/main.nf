include { VCFCACHE_ROUTE; VCFCACHE_RESTORE } from '../../subworkflows/routing'

process ANNOVAR_REFGENE {
    tag "${meta.id}:${meta.recipe}"

    input:
    tuple val(meta), path(vcf), path(tbi)
    path runner

    output:
    tuple val(meta), path('misses.bcf'), path('misses.bcf.csi'), emit: annotated

    script:
    """
    bash '${runner}' '${vcf}' misses.bcf
    """
}

workflow {
    def input = file(params.input, checkIfExists: true)
    samples = channel.of(tuple([id: 'sample', recipe: 'refgene'], input,
        file("${input}.tbi", checkIfExists: true), file(params.cache, checkIfExists: true)))
    VCFCACHE_ROUTE(samples)
    ANNOVAR_REFGENE(VCFCACHE_ROUTE.out.misses, file("${projectDir}/annotate.sh"))
    VCFCACHE_RESTORE(VCFCACHE_ROUTE.out.waiting, VCFCACHE_ROUTE.out.bypass, ANNOVAR_REFGENE.out.annotated)
}
