# Performance

!!! abstract "In short"
    With **custom multi-source recipes**, median whole-genome speedups were 3.55× to 12.15×.
    The public gnomAD ≥1% **blueprint** supplies the sites; it does not supply these pipelines.
    [Ready-made caches](../reference/caches.md) contain different recipes.

## Which fastVEP result applies to me?

| Whole-genome configuration | Median speedup |
|---|---:|
| Core, no supplementary sources (closest to the public recipe) | 2.00× |
| 11 sources, standard 65 kb blocks | 1.95× |
| Same 11 sources, 1 kb copies for misses only | 3.55× |

The direct runs used the standard source layout. Extra sources can increase **minutes saved**
without increasing the speedup ratio. [Compare all scenarios](https://github.com/julius-muller/vcfcache/blob/main/benchmarks/results/scenarios_table.md).

## Measured with custom pipelines

Medians of 40 genomes (20 KPGP, 20 SGDP; 4.5-6.2 M variants each), also cut to the Twist core exome
(about 82 k variants) and the ACMG SF v3.3 genes (about 270 variants); 11 annotation sources (SnpEff
8), one 16-core node; vcfcache 0.6.0. Panel and exome inputs are subsets of the same genomes.
Times exclude one-time setup. Speedups are medians of paired ratios, not ratios of rounded times.

| Annotator | Gene panel | Exome | Genome |
|---|---|---|---|
| Ensembl VEP 116.3 | 48 s → 20 s (2.3x) | 9.3 → 3.2 min (2.9x) | 4.0 h → 19 min (12x) |
| SnpEff 5.4c | 111 s → 92 s (1.2x) | 6.3 → 3.3 min (1.9x) | 100 → 13 min (8.0x) |
| vep-rs 0.5.0 | 14 s → 13 s (1.1x) | 2.5 min → 35 s (4.3x) | 47 → 6.8 min (6.9x) |
| fastVEP 0.5.0 | 6.5 s → 6.0 s (1.1x) | 4.1 min → 64 s (3.9x) | 11.5 → 3.2 min (3.6x) |

fastVEP with a 1 kb copy of its sources for the misses of exomes and genomes
([recipe tip](../guides/own-pipeline.md)). With a cache that also holds six genomes of the same
cohorts the genome speed-ups rise (VEP 15.8x, vep-rs 8.6x, SnpEff 9.3x), and a sample already in the
cache runs 11× (fastVEP) to 243× (VEP) faster. All-hit reruns are controls, not new samples.
Every output was compared with direct annotation; [known differences](annotator-notes.md) include VEP HGNC_ID.
Data, scripts and more results (pipeline sizes, a second CPU type, scaling with cores and memory):
[`benchmarks/`](https://github.com/julius-muller/vcfcache/tree/main/benchmarks).

## What decides the gain

A cached run costs vcfcache's own work **R** plus the annotator's work on the misses. With direct
time **D** and miss fraction **m**, a useful reference assuming equal per-variant cost is

```text
ideal speed-up = D / (R + m × D)
```

- **R** is small and nearly fixed: about 1 minute for a genome on 16 cores, 15 s for an exome,
  5-8 s for a panel (SnpEff: about 90 s, since it loads its database on every run).
- **m** is about 7.6% for a typical genome with the gnomAD AF ≥ 1% cache (5-21%; highest for
  genomes of African ancestry) and lower with a cohort cache.
- **D** grows with the pipeline: more transcripts, HGVS, more sources.

How close an annotator gets to the ideal depends on how it pays for the misses. Ensembl VEP pays per
variant and reaches 97% of the ideal. fastVEP reads its sources in blocks, so a few misses spread over
the genome still open most blocks (58% of the ideal with 1 kb blocks for the misses).

## When the gain is small

- **Small inputs.** A gene panel has a few hundred variants; the annotator's start-up dominates.
- **Fast annotators with few sources.** fastVEP or vep-rs alone annotate a genome in under 2
  minutes; there vcfcache's own minute limits the speed-up to about 2x.
- **Many misses.** Inputs from populations less represented in gnomAD; a [cohort
  cache](../guides/cohort-cache.md) helps.

Cache size and storage speed can matter. For sparse input VCFcache restricts reads to indexed windows;
for dense input it can scan whole contigs. [Estimate your own break-even](../guides/compatibility.md#storage-and-payback).
