include { VCFCACHE_ROUTE; VCFCACHE_RESTORE } from '../../subworkflows/routing'

process ANNOTATE {
    tag "${meta.id}:${meta.recipe}"
    publishDir params.outdir, mode: 'copy', enabled: !params.cached
    input:
    tuple val(meta), path(sample), path(index)
    output:
    tuple val(meta), path('direct.vcf.gz'), path('direct.vcf.gz.tbi'), emit: annotated
    script:
    """
    bcftools view --no-version -Ov '${sample}' | \\
      bash '${projectDir}/stream.sh' '${meta.recipe}' '${meta.id}' '${params.cached}' | \\
      bcftools view --no-version -Oz -W=tbi --threads ${task.cpus} -o direct.vcf.gz
    """
}

workflow {
    def sample = file(params.input,checkIfExists:true)
    def meta = [id:params.assay,recipe:params.recipe]
    def tbi = file(params.input+'.tbi',checkIfExists:true)
    if (params.cached) {
        VCFCACHE_ROUTE(channel.of(tuple(meta,sample,tbi,file(params.cache,checkIfExists:true))))
        to_run = VCFCACHE_ROUTE.out.misses
    } else {
        to_run = channel.of(tuple(meta,sample,tbi))
    }
    ANNOTATE(to_run)
    if (params.cached)
        VCFCACHE_RESTORE(VCFCACHE_ROUTE.out.waiting,VCFCACHE_ROUTE.out.bypass,ANNOTATE.out.annotated)
}
