include { VCF_VCFCACHE_VEP } from '../../subworkflows/vcf_vcfcache_vep'
include { ENSEMBLVEP_VEP as DIRECT_VEP } from '../../modules/nf-core/ensemblvep/vep'

workflow {
    def rows = file(params.samples, checkIfExists:true).readLines().drop(1)
    def ids = rows.collect { it.tokenize('\t')[0] }
    if (!ids || ids.unique(false).size() != rows.size()) error 'Missing or duplicate sample IDs'
    samples = channel.fromList(rows).map { row ->
        def (id, path, count) = row.tokenize('\t')
        if (!(id ==~ /[A-Za-z0-9_][A-Za-z0-9._-]*/) || !(count as long)) error 'Invalid input row'
        tuple([id:id, recipe:'af001'], file(path, checkIfExists:true))
    }
    def reference = tuple([:], file(params.vep_cache, checkIfExists:true))
    def fasta = tuple([:], [])
    def gtf = tuple([], [])
    if (params.use_vcfcache) {
        indexed = samples.map { meta, sample ->
            tuple(meta, sample, file(sample.toString()+'.tbi', checkIfExists:true), file(params.cache,checkIfExists:true))
        }
        VCF_VCFCACHE_VEP(indexed, params.assembly, params.species, params.release, reference, fasta, [], gtf)
    } else {
        DIRECT_VEP(samples.map { meta, sample -> tuple(meta, sample, []) },
            params.assembly, params.species, params.release, reference, fasta, [], gtf)
    }
}
