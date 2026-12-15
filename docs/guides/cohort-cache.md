# Cohort caches

!!! abstract "In short"
    Add the sites of a few genomes from your own cohort to the gnomAD blueprint and build a cache
    from it. Your samples then have fewer misses. Worth it when you annotate many samples from a
    population that gnomAD's common sites cover less well.

## Why

With the gnomAD AF ≥ 1% cache, a typical genome has about 7.6% misses; genomes of African ancestry
in our benchmark had up to 21%. Adding six genomes of the same cohorts lowered the median to 5.1%,
and the Ensembl VEP speed-up rose from 12.2x to 15.8x ([benchmark](../background/performance.md)).

## How

Start from an indexed site list, or follow [the blueprint download instructions](own-pipeline.md#3-build-the-cache)
and skip the local initialization. Use [your recipe and parameters](own-pipeline.md). Do not
publish cohort-derived sites without appropriate permission; removing genotypes is not anonymization.

```bash
# ROOT is a private working copy, not the public download directory.
ROOT=my_cohort_root
vcfcache blueprint-init -i gnomad_sites.bcf -o "$ROOT" -y params.yaml
vcfcache blueprint-extend -d $ROOT -i cohort_genome1.bcf -y params.yaml
vcfcache blueprint-extend -d $ROOT -i cohort_genome2.bcf -y params.yaml
vcfcache cache-build -d $ROOT -n my_vep -a annotation.yaml -y params.yaml
```

`blueprint-extend` adds sites to the blueprint only. A cache built earlier from the same blueprint is
not updated: run `cache-build` again (it annotates every site of the extended blueprint).

## Is it worth it?

The extra cost is one `cache-build` over the extended blueprint. [Estimate the payback](compatibility.md#storage-and-payback). Each later genome then saves the time its extra
hits would have cost. Rules of thumb:

- Many samples (hundreds) from one population, especially one less represented in gnomAD: yes.
- A few dozen samples, or a mixed population: the public gnomAD cache is usually enough.
- Pick the added genomes from the population you will annotate; a handful already captures most
  shared variants.
