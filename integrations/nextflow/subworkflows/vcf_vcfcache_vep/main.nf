include { VCFCACHE_ROUTE; VCFCACHE_RESTORE } from '../routing'
include { ENSEMBLVEP_VEP } from '../../modules/nf-core/ensemblvep/vep'

workflow VCF_VCFCACHE_VEP {
    take:
    samples    // [meta, sample, index, vcfcache directory]
    assembly
    species
    release
    cache      // [meta, Ensembl offline data directory]
    fasta      // [meta, reference FASTA]
    extras     // shared plugin resources
    gtf        // [[], []] for cache-based VEP

    main:
    VCFCACHE_ROUTE(samples)
    // nf-core's third item is custom data, NOT the input index used by DKFZ.
    input_vcf = VCFCACHE_ROUTE.out.misses.map { meta, vcf, tbi -> tuple(meta, vcf, []) }
    ENSEMBLVEP_VEP(input_vcf, assembly, species, release, cache, fasta, extras, gtf)
    results = ENSEMBLVEP_VEP.out.vcf.join(ENSEMBLVEP_VEP.out.tbi, failOnDuplicate: true, failOnMismatch: true)
    VCFCACHE_RESTORE(VCFCACHE_ROUTE.out.waiting, VCFCACHE_ROUTE.out.bypass, results)

    emit:
    vcf = VCFCACHE_RESTORE.out.vcf
    stats = VCFCACHE_RESTORE.out.stats
}
