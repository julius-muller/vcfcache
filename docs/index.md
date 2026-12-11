---
hide:
  - navigation
---

# VCFcache

**Annotate once, reuse everywhere.** Most variants in a sample are common and have been annotated
many times before. VCFcache keeps their annotations in a cache and runs your annotator only on the
rest. The output is the same as running the annotator on the whole file.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="vcfcache_speedup_dark.png">
  <img alt="Annotation time per sample without and with vcfcache for Ensembl VEP, SnpEff, vep-rs and fastVEP on a gene panel, an exome and a whole genome. Whole genome: Ensembl VEP 4 h to 19 min (12x), SnpEff 1.7 h to 13 min (8x), vep-rs 47 to 6.8 min (6.9x), fastVEP 12 to 3.2 min (3.6x)." src="vcfcache_speedup.png">
</picture>

## Where do you want to start?

<div class="grid cards" markdown>

-   **Annotate a sample now**

    ---

    Install, download the public Ensembl VEP 116.3 cache and annotate your first VCF.

    [Quick start](get-started/quickstart.md)

-   **Use your own pipeline**

    ---

    Turn the annotation command you already run into a cache, for VEP, SnpEff, fastVEP, vep-rs or
    anything that runs as a shell command.

    [Your own pipeline](guides/own-pipeline.md)

-   **Look something up**

    ---

    Every command and option, the configuration files, the published caches and the files vcfcache
    writes.

    [Reference](reference/cli.md)

-   **Understand the speed-up**

    ---

    How vcfcache works, what decides the gain, and the benchmark behind the figure above.

    [Background](background/how-it-works.md)

</div>

## In one minute

- **Same output as direct annotation**: every record, in input order, with samples and genotypes.
  Every value comes from your annotator, either in this run or when the cache was built.
- **Any annotator**: the annotation step is your own shell command, stored with the cache.
- **Ready-made caches**: gnomAD-based caches for Ensembl VEP and fastVEP on Zenodo
  ([list](reference/caches.md)), or build your own from gnomAD sites or your cohort.
- **Try it without installing an annotator**: `vcfcache demo` runs the whole workflow on bundled data
  in a few seconds and checks that cached and direct output agree.

AI agents: start with [For agents](agents.md) or the plain-text index [`llms.txt`](llms.txt).
