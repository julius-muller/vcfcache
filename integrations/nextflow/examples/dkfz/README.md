# DKFZ: cache VEP first

Integration sketch for the SNV and indel pipelines described in [#37](https://github.com/julius-muller/vcfcache/issues/37#issuecomment-7844106243).
It does not replace the private modules. Use a matching GRCh37/hg19 cache built
with the actual VEP 110 recipe, offline release 110 data, FASTA and plugins.
Keep the existing `ensemblorg/ensembl-vep:release_110.1` image and flags
(`--everything --offline --force_overwrite --no_stats --no_escape`, VCF output).
A GRCh37 blueprint does not pin the recipe. Check contig naming as well.

## Nextflow 23.10.1 or local modules

Keep the original `meta` throughout for one recipe per run. Use your own
processes around the [stable v0.7 CLI and directory contract](../../../../docs/guides/nextflow.md#stable-interface-for-07x).
The CLI has no Nextflow dependency. Stage the whole lookup directory, send
only its indexed misses to VEP and skip VEP on zero misses. Join each
result back to the right lookup using a unique sample key, rejecting missing
and duplicate results. Only the complete output replaces the old VEP result.

## Using the supplied modules (Nextflow ≥25.04)

**Do not pass enriched metadata into downstream joins.** The original
tumour BAM and raw VCF channels still carry the original map. Adding a
`recipe` field changes the key and can silently drop samples. This example
keeps it internal and restores the exact original map on both the mixed
and all-hit paths. It requires unique `meta.id` values and one recipe per
run. Keep the composite key instead when running multiple recipes per ID.

Copy the VCFcache modules and routing subworkflow into the same relative
locations in your pipeline. Keep its existing VEP include, resources and
plugin tuples (including `[[], []]` for disabled pairs). Use a single value
for each shared resource, not a second sample queue. Example for one recipe:

```groovy
include { VCFCACHE_ROUTE; VCFCACHE_RESTORE; VCFCACHE_ORIGINAL_META } from './subworkflows/routing'

workflow {
    if (params.use_vcfcache) {
        jobs = samples.map { meta, vcf, tbi ->
            tuple(meta + [recipe: params.recipe], vcf, tbi, file(params.vcfcache_dir))
        }
        VCFCACHE_ROUTE(jobs)
        vep_input = VCFCACHE_ROUTE.out.misses
    } else {
        vep_input = samples
    }

    // Use the existing module's actual argument order and channel names.
    ENSEMBLVEP_VEP(vep_input, vep_cache, fasta_fai, spliceai_snv, spliceai_indel, cadd)
    vep_output = ENSEMBLVEP_VEP.out.vcf  // [meta, *.vep.vcf.gz, *.tbi]
    if (params.use_vcfcache) {
        VCFCACHE_RESTORE(VCFCACHE_ROUTE.out.waiting, VCFCACHE_ROUTE.out.bypass, vep_output)
        VCFCACHE_ORIGINAL_META(samples, VCFCACHE_RESTORE.out.vcf)
        complete = VCFCACHE_ORIGINAL_META.out.vcf
    } else {
        complete = vep_output
    }
    // Use complete in place of the old VEP output for ANNOTATE_VCF.
}
```

Set `params.use_vcfcache = false` by default. In the cached path **disable
VEP's publishDir** for `*.vep.vcf.gz{,.tbi}`; it contains only misses.
Move that rule to VCFCACHE_MERGE and set its `ext.prefix = { "${meta.id}.vep" }`
when running one recipe per output directory. Apply the container configuration
from [nextflow.config](../../nextflow.config). The public nf-core module takes
custom files, not a TBI, in its third tuple slot; don't substitute it here.

**First check:** run one approved sample with and without caching, compare the
complete records, CSQ header and downstream parsing. Check the sample count
and metadata after each downstream join, then test all hits and
`-resume`. Use different caches if SNVs and indels select different CADD or
SpliceAI inputs. Measure actual pre-filter hit rates; do not assume germline rates
for private somatic variants. Share only aggregate results.

**ANNOVAR stays unchanged.** ANNOTATE_VCF adds columns and `vcf_to_annovar.pl`
produces a matching `*.ForAnnovar.bed`. A later adapter would have to preserve
those columns, regenerate the BED from misses, map `ANNOVAR_FUNCTION`, `GENE`,
`EXONIC_CLASSIFICATION`, `ANNOVAR_TRANSCRIPTS`, `SEGDUP` and `CYTOBAND` into
typed INFO fields, and reconstruct the exact `newCols2vcf.pl` layout. This
requires its own recipe and validation. Don't send the augmented table to merge.

## Independent validation handover

1. Confirm local approval and run the [public demo](../../README.md) first.
   Use VCFcache ≥0.7.0 in both stages, with either local modules or a matching DSL2 checkout.
2. Build the matching VEP 110 cache once. The hg19 1% blueprint is available via
   `vcfcache blueprint-init --doi 10.5281/zenodo.18190442 -o blueprints`.
   The sites use names such as `chr1` and `chr2`. For hs37d5 (`1`, `2`, …),
   [rename a copy and verify REF against your FASTA](../../../../docs/reference/caches.md#grch37-on-b37-or-hs37d5)
   before building. Use a **newly annotated** recipe directory.
3. On one approved input, use separate output directories and fresh work for
   each timed path. Run the existing workflow with caching off and then on.
   Record the VEP flags, data versions, threads, hit counts and elapsed time.
   Keep the same downstream steps. Check that the final output parses, that
   indexed counts match, and compare every ordered record and header definition.
   Investigate differences locally before expanding to 10–20 inputs.
4. Test restart separately, outside the timer. Keep logs, traces and detailed
   comparisons on site. Share only approved aggregate results; no IDs,
   variant examples, paths, command lines or private workflow files.

Record one row per assay, filtering stage and recipe. Calculate speedup per
input (direct / cached) **before** taking the median. Count and describe any
differences by field; do not silently ignore them.

| Assay / stage / recipe | n | Median hit % | Median direct / cached min | Median speedup | Records compared | Differences by field | Downstream check |
|---|---:|---:|---:|---:|---:|---|---|
| | | | | | | | |

For reporting, distinguish VEP-stage time from end-to-end workflow time.
Include the one-time build cost separately. The [public ANNOVAR control](../../pilot/annovar/README.md)
is a different test, not validation of the DKFZ adapter.
