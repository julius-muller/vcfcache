include { VCFCACHE_LOOKUP } from '../../modules/vcfcache/lookup'
include { VCFCACHE_MERGE  } from '../../modules/vcfcache/merge'

workflow VCFCACHE_ROUTE {
    take:
    samples  // [meta, indexed VCF.gz/BCF, index, recipe cache directory]

    main:
    // Nextflow hides stderr for successful tasks. Surface partial mismatches
    // here too, including on resume. Older lookup bundles lack this field.
    routed = VCFCACHE_LOOKUP(samples).bundle.map { meta, bundle, count ->
        def stats = new groovy.json.JsonSlurper().parseText(bundle.resolve('statistics.json').text)
        if (stats.contig_warning)
            log.warn "${meta.id}:${meta.recipe}: ${stats.contig_warning}"
        tuple(meta, bundle, count)
    }.branch {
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

// Single recipe only: put the caller's exact metadata back on the VCF tuple.
// Never strip recipe globally: the original map may itself have a recipe key.
workflow VCFCACHE_ORIGINAL_META {
    take:
    samples    // [original meta, sample, index], unique meta.id
    merged     // VCFCACHE_RESTORE.out.vcf

    main:
    originals = samples.map { meta, sample, idx -> tuple(meta.id, meta) }
    complete = merged.map { meta, vcf, tbi -> tuple(meta.id, vcf, tbi) }
        .join(originals, failOnDuplicate: true, failOnMismatch: true)
        .map { id, vcf, tbi, meta -> tuple(meta, vcf, tbi) }

    emit:
    vcf = complete
}
