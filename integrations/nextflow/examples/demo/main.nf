include { VCFCACHE_ROUTE; VCFCACHE_RESTORE } from '../../subworkflows/routing'

process EXTERNAL_ANNOTATOR {
    tag "${meta.id}:${meta.recipe}"
    container 'quay.io/biocontainers/bcftools:1.21--h8b25389_0'
    input:
    tuple val(meta), path(vcf), path(tbi)
    tuple path(reference), path(csi)
    output:
    tuple val(meta), path('annotated.vcf.gz'), path('annotated.vcf.gz.tbi'), emit: annotated
    script:
    """
    test "\$(bcftools index -n '${vcf}')" -gt 0
    bcftools annotate -a '${reference}' -c INFO/CLNVAR --pair-logic exact \\
        -Oz --write-index=tbi -o annotated.vcf.gz '${vcf}'
    """
    stub:
    """
    touch annotated.vcf.gz annotated.vcf.gz.tbi
    """
}

workflow {
    def dir = file(params.data)
    samples = channel.of('mixed', 'allhits').map { sample ->
        tuple([id: params.same_id ? 'shared' : sample, recipe: params.two_recipes ? sample : 'identifiers'], dir.resolve("${sample}.vcf.gz"),
              dir.resolve("${sample}.vcf.gz.tbi"), dir.resolve('sites/cache/identifiers'))
    }
    VCFCACHE_ROUTE(samples)
    EXTERNAL_ANNOTATOR(VCFCACHE_ROUTE.out.misses, tuple(dir.resolve('reference.bcf'), dir.resolve('reference.bcf.csi')))
    VCFCACHE_RESTORE(VCFCACHE_ROUTE.out.waiting, VCFCACHE_ROUTE.out.bypass, EXTERNAL_ANNOTATOR.out.annotated)
    VCFCACHE_RESTORE.out.vcf.view { meta, vcf, tbi -> "Complete: ${meta.id} -> ${vcf}" }
}
