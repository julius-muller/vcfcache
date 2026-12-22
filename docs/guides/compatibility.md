# Is my pipeline a good fit?

**Use a cache when the same allele gets the same INFO annotations for every sample.**
The cache key is chromosome, position, REF and ALT. It does not include genotype, read depth,
other variants, sample identity or the date a database was queried.

| Question | What to do |
|---|---|
| My pipeline adds consequences, scores or population frequencies. | Cache the allele-specific INFO fields. Use a reliable annotation tag such as `CSQ` as the hit indicator. |
| It uses genotypes, phasing, other samples or nearby variants. | Run these steps separately **after** VCFcache. A deterministic calculation can still be sample-dependent. |
| It changes ID, QUAL, FILTER, FORMAT, allele order or record count. | Keep that step outside the recipe. A recipe must preserve the input and add INFO only. |
| The input already has annotations. | Unrelated INFO fields stay with the sample. A pre-existing tag does not make a hit. Overlapping names can be overwritten or retain stale values if the recipe supplies none. Start from an unannotated file or explicitly remove only the old annotations on a copy. |
| The VCF is multiallelic or uses another indel representation. | These records can miss; the original representation goes to the annotator. No sample normalization is required. |
| My sample has mostly private or somatic variants. | Measure a representative sample first. The germline benchmark hit rate is not a prediction for these inputs. |

## Prepare input

Use **sorted, indexed BCF or BGZF-compressed VCF** with matching assemblies and contig names.
Plain VCF, ordinary gzip and stdin are not indexed inputs. For example, write a new BCF:

```bash
bcftools sort -Ob -o sample.bcf input.vcf
bcftools index sample.bcf
bcftools index -s sample.bcf
```

Check reference metadata separately. Renaming `1` to `chr1` is not a genome-build conversion.
VCFcache checks the two declared builds and contig overlap, not the underlying reference sequence.
Compare `bcftools index -s sample.bcf` with `bcftools index -s path/to/cache/vcfcache_annotated.bcf`.
Only contigs with records count. For a naming difference on a confirmed matching assembly,
consider renaming a **copy** of the blueprint sites with `bcftools annotate --rename-chrs`
before initializing a new blueprint and building the cache. Check mitochondrial labels
(`chrM` vs `MT`) separately. This keeps the original samples unchanged.

## When to rebuild

- **Rebuild** after changing the annotator, flags, transcripts, reference, plugins, ClinVar,
  gnomAD or any other annotation data. A path can stay the same while its contents change.
  Keep a versioned cache name, recipe, source releases and checksums. Tool version checks
  cannot establish data identity.
- **Reuse** after moving identical resources or changing machine paths. Verify output after
  changing parallelism: some tools are [order-sensitive](../background/annotator-notes.md).
- **Extend** the blueprint to increase coverage, then build a new cache. Existing recipes
  do not automatically acquire the new sites. Keep the old copy until you
  [verify the replacement](verify-output.md).

## Storage and payback

The public GRCh38 downloads are **4.8 GB for VEP** and **2.5 GB for fastVEP**. Allow space
for both the archive and extracted directory at once, plus reference data, output, temporary
shards and logs. In 0.6.1 the archive goes to the system temporary directory; in 0.6.2
it is staged under the download destination. Check free space there, in the output directory
and on scratch. Measure a representative run before multiplying by concurrent jobs.

For a custom cache, divide **build time by time saved per sample**, using the same units
and comparable hardware. If caching is slower there is no break-even. For example, the
11-source VEP build used 10.12 node-hours and saved a median 222 minutes per genome:
about three genomes to repay the build. A downloaded matching cache needs no local build.
For an upgrade from an existing cache, count only the *additional* saving.

[Build costs by recipe](https://github.com/julius-muller/vcfcache/blob/main/benchmarks/results/builds_table.md)
· [Measured speedups](../background/performance.md) · [Limitations](../background/limitations.md)
