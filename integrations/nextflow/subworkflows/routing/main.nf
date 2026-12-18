include { VCFCACHE_LOOKUP } from '../../modules/vcfcache/lookup'
include { VCFCACHE_MERGE  } from '../../modules/vcfcache/merge'

workflow VCFCACHE_ROUTE {
    take:
    samples  // [meta, indexed VCF.gz/BCF, index, recipe cache directory]

    main:
    routed = VCFCACHE_LOOKUP(samples).bundle.branch {
        meta, bundle, count ->
        misses: count.toLong() > 0
        all_hits: true
    }
    external = routed.misses.map { meta, bundle, count ->
        tuple(meta, bundle.resolve('misses.vcf.gz'), bundle.resolve('misses.vcf.gz.tbi'))
    }
    pending = routed.misses.mix(routed.all_hits).map { meta, bundle, count -> tuple(meta, bundle) }
    complete = routed.all_hits.map { meta, bundle, count -> tuple(meta, [], []) }

    emit:
    misses = external
    waiting = pending
    bypass = complete
}

workflow VCFCACHE_RESTORE {
    take:
    waiting
    bypass
    annotated  // [meta, VCF/BCF, index] from the existing module

    main:
    // The sample ID alone is not unique across recipes. Reject missing,
    // extra or duplicate results, including duplicates on the bypass path.
    returned = annotated.mix(bypass).map { meta, vcf, idx -> tuple([meta.id, meta.recipe], vcf) }
    ready = waiting.map { meta, bundle -> tuple([meta.id, meta.recipe], meta, bundle) }
        .join(returned, failOnDuplicate: true, failOnMismatch: true)
        .map { key, meta, bundle, vcf -> tuple(meta, bundle, vcf) }
    VCFCACHE_MERGE(ready)

    emit:
    vcf = VCFCACHE_MERGE.out.vcf
    stats = VCFCACHE_MERGE.out.stats
}
