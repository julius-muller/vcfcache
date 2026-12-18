include { VCF_VCFCACHE_VEP } from '../../subworkflows/vcf_vcfcache_vep'
include { ENSEMBLVEP_VEP as DIRECT_VEP } from '../../modules/nf-core/ensemblvep/vep'

workflow {
    def meta = [id: params.id, recipe: params.recipe]
    def sample = file(params.input, checkIfExists: true)
    def data = tuple([:], params.vep_cache ? file(params.vep_cache, checkIfExists: true) : [])
    def fasta = tuple([:], params.fasta ? file(params.fasta, checkIfExists: true) : [])
    def gtf = params.gtf ? tuple(file(params.gtf), file(params.gtf + '.tbi')) : tuple([], [])
    if (!!params.gtf == !!params.vep_cache) error 'Provide either --vep_cache or --gtf'
    if (params.use_vcfcache) {
        def index = file(params.input + (params.input.endsWith('.bcf') ? '.csi' : '.tbi'), checkIfExists: true)
        samples = channel.of(tuple(meta, sample, index, file(params.cache, checkIfExists: true)))
        VCF_VCFCACHE_VEP(samples, params.assembly, params.species, params.release, data, fasta, [], gtf)
    } else {
        DIRECT_VEP(channel.of(tuple(meta, sample, [])), params.assembly, params.species, params.release, data, fasta, [], gtf)
    }
}
