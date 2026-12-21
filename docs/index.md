---
hide:
  - navigation
---

# VCFcache

**VCFcache reuses annotations for variants you’ve seen before.** Your annotator runs only
on the remaining variants. In our 40-genome benchmark, this cut median annotation time
from **4 hours to 19 minutes** with Ensembl VEP and from **47 to 6.8 minutes** with vep-rs.

## Where do I start?

| I want to… | Start here |
|---|---|
| Choose a setup | [Compare Docker, PyPI, Apptainer and Git](get-started/install.md) |
| Run without installing Python | [Docker demo and mounted files](guides/containers-hpc.md#docker) |
| Try a complete example without downloading a database | [Five-minute tutorial](get-started/tutorial.md) |
| Use a ready-made GRCh38 cache | [Ensembl VEP](get-started/quickstart.md) or [fastVEP](get-started/fastvep.md) |
| Keep my annotation module in Nextflow | [Run lookup and merge in separate containers](guides/nextflow.md) |
| Keep my plugins, tracks or custom command | [Build a cache for my pipeline](guides/own-pipeline.md) |
| Reuse more variants from my population | [Add cohort sites](guides/cohort-cache.md) |
| Decide whether caching is worthwhile | [Estimate the benefit and maintenance cost](guides/compatibility.md) |

## What changes?

A **blueprint** lists sites. A **cache** stores their INFO annotations for one recipe.
Your sorted, indexed file stays untouched. The output preserves input records, order and
genotypes. Reuse requires allele-specific results independent of other variants or samples.
[Check one run](guides/verify-output.md) before scaling up.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="vcfcache_speedup_dark.png">
  <img alt="Annotation time per sample without and with vcfcache, for Ensembl VEP, SnpEff, vep-rs and fastVEP on a gene panel, an exome and a whole genome. Whole genome: Ensembl VEP 4 h to 19 min (12x), SnpEff 1.7 h to 13 min (8x), vep-rs 47 to 6.8 min (6.9x), fastVEP 12 to 3.2 min (3.6x)." src="vcfcache_speedup.png">
</picture>

These are [multi-source benchmark pipelines](background/performance.md), not the
[ready-made recipes](reference/caches.md). Speed depends on your pipeline, hardware
and fraction of exact matches.

[Concepts](get-started/concepts.md) · [Command line](reference/cli.md) ·
[Troubleshooting](guides/troubleshooting.md) · [For agents](agents.md) · [llms.txt](llms.txt)
