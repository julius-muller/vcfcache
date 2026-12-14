# Alternative manuscript figures · VCFcache 0.6.0

[Review the six figures in one PDF](Review.pdf) · [Individual panels](panels/)

For a short technical note, I would lead with Figures 1–3. Figure 4 is useful
if local cache construction is central to the paper; otherwise it can move to
the supplement. S1A can stand alone if the main text needs a view of all 40 genomes.

## Proposed legends

![Workflow and observed times](Fig1_workflow.png)

**Figure 1. Reusing variant annotations reduces time per genome.**
**A**, A blueprint lists variants to annotate once with a specified tool, settings
and sources. Alternatively, users can download a compatible prebuilt cache.
Each square represents an input record. VCFcache copies annotations for matches
(teal), runs the same recipe on misses (orange) and restores input order. The
ten records illustrate the workflow, not an observed hit rate. VCF, Variant Call
Format; BCF, its binary counterpart. **B**, Median wall times in minutes for
40 GRCh38 genomes (20 Korean Personal Genome Project, KPGP; 20 Simons Genome
Diversity Project, SGDP) using the full recipes and caches built from the
gnomAD v4.1 joint allele frequency (AF) ≥1% blueprint. Grey, direct annotation;
teal, cached annotation. Savings and speed-up are the medians of the paired
differences and ratios, respectively, not differences or ratios of column
medians. Each annotator has its own direct baseline. Both fastVEP rows use the
same cache and direct baseline (65 kb source blocks); only the block size
used to annotate misses changes. One-time setup is excluded.

![Miss fraction and cache extension](Fig2_misses.png)

**Figure 2. Fewer misses do not always translate into shorter runs.**
**A**, Each point is one of 40 genomes annotated with the full recipe using
the gnomAD AF ≥1% cache (circles) or the same cache extended with three KPGP
and three SGDP genomes excluded from evaluation (squares). Median miss rates
were 7.59% and 5.11%, respectively. Speed-up is direct time divided by cached
time (log scale). Dashed lines show the proportional-cost reference
$D/(R+mD)$, where $D$ and $R$ are median direct and all-hit rerun times
and $m$ is the miss fraction. This assumes constant annotation cost per
variant; it is not a fitted curve or a bound. fastVEP used 1 kb blocks for
misses. **B**, The effect of adding the six genomes at fixed block size,
expressed as 100 × (1 − extended time / original cached time). Each point
compares two runs of the same genome. Positive values indicate faster runs
(teal); negative values indicate slower runs (orange). Diamonds and bars
show medians and interquartile ranges. Counts indicate how often the extended
cache was faster. With fastVEP the count rose from 9/40 at 65 kb to 33/40 at 1 kb.

![Source complexity and assay](Fig3_recipes.png)

**Figure 3. Annotation sources and assay size change the benefit of caching.**
**A**, Median direct and cached times per whole genome (log scale; 40 genomes)
for the annotator alone (base), a light recipe with five sources and the full
recipe with eleven sources (SnpEff with SnpSift: three and eight, respectively).
Lines connect times for the same recipe. The fastVEP 1 kb option applies only
when supplementary sources are present. **B**, Median paired speed-up over
direct annotation with the gnomAD AF ≥1% cache. Left, the recipes in A; right,
the full recipe applied to matched panel, exome and genome inputs (medians:
270, 81,805 and 4,825,714 variants). Full-genome values are repeated for
reference. Teal indicates acceleration and orange a slowdown (logarithmic shading relative to 1×). The dash denotes an
inapplicable setting. The panel and exome were subsets of each genome, not
independent sequencing experiments. Panel times are medians of three runs
per condition before computing ratios. Both subsets were warmed up before timing.

![Cache payback](Fig4_payback.png)

**Figure 4. Projected return on building a recipe-specific cache.**
**A**, Measured node-hours to annotate the 18,869,857 blueprint variants,
summed over build partitions. Dividing by the median paired time saved per
genome gives the break-even estimate; the last column gives the first whole
number of genomes with a positive projected saving. **B**, Net node-hours
at selected cohort sizes: number of genomes times median saving minus the
one-time build cost. Teal indicates a saving and orange a cost; shading uses an inverse hyperbolic sine scale. Estimates
use full-recipe times for 40 genomes, assume the same saving for each new genome
and exclude data staging, source preparation (including fastVEP's additional
1 kb copy), queue time and cache refreshes. Node-hours are not elapsed time
on a parallel cluster. The two fastVEP rows are alternatives using one cache.

![Individual genomes and reruns](FigS1_genomes.png)

**Figure S1. Variation across genomes and the all-hit control.**
**A**, Full-recipe speed-up with the gnomAD AF ≥1% cache. Each column
represents the same genome in every row, ordered by miss rate within KPGP
and SGDP. The colour scale shows the fraction absent from the cache.
The rightmost SGDP genome had a 21.0% miss rate. **B**, A separate control
using a cache that already contains every variant in the input. Points
represent 40 genomes per tool; diamonds and numbers show median speed-up.
These are repeat annotations, not expected gains on new samples. Both panels
use logarithmic speed-up axes.

![Cluster and core comparisons](FigS2_hardware.png)

**Figure S2. Hardware and parallelism affect the measured gain.**
**A**, Paired speed-ups for six genomes on two clusters, with eight annotator
threads or forks and the full recipe. The dashed line indicates equal speed-up,
not equal wall time. Each point compares the same genome, pipeline and cache
setting; cluster differences cannot be attributed to processor model alone.
**B**, On the EPYC cluster, processes were restricted to the indicated cores,
with thread counts adjusted accordingly. Each point is the ratio of mean direct
to mean cached time at that allocation (two runs per condition for KPGP-00128,
one for LP6005592-DNA_C05). Only tested allocations without additional memory
limits are shown. Both panels use the gnomAD AF ≥1% cache and logarithmic axes.

## Reproduction and interpretation

Run `Rscript --vanilla benchmarks/ggplot2/render.R` from the repository root.
Tested with R 4.5.2, ggplot2 3.5.2, dplyr 1.1.4, tidyr 1.3.1, Lato and Cairo.
All artwork including the workflow uses ggplot2. Grid arranges the panels at
180 mm width; each has a vector PDF and a 600 dpi PNG. The script regenerates
only this alternative set. No cluster access or Python plotting is required.

- Source snapshot: `manuscript-0.6` at `158ddfd97`. [Study design, versions,
  sources and output checks](../README.md) · [Raw tables](../data/) ·
  [Original figures and reference tables](../results/).
- [Data preparation](data.R) checks matched jobs, genome counts, repetitions,
  medians and quartiles against both reference tables. [Rendering](render.R)
  also checks build costs, projected returns and scaling ratios. For the
  original comparison checks without writing any files, run
  `python3 -B -c 'import sys; sys.path.insert(0,"benchmarks"); import analyze as a; u=a.units(); print(a.direct_digests(u))'`.
- Full recipes use fastVEP 0.5.0, vep-rs 0.5.0, Ensembl VEP 116.3 and
  SnpEff 5.4c with SnpSift. Output comparisons matched for fastVEP and vep-rs
  after INFO-tag ordering; SnpEff differed only in INFO-tag order. Ensembl
  VEP had the known HGNC_ID differences described in the benchmark notes.
  Do not describe the campaign as byte-identical.
- These are paired descriptive comparisons. Direct annotation ran last on
  each node. A difference in observed wall time is not a randomized estimate
  of the effect of changing one parameter. Comparisons are within pipelines,
  not a ranking of equivalent annotations across tools.
