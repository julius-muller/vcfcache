# vcfcache benchmarks

This folder holds the manuscript benchmark of vcfcache 0.6.0 on whole genomes (and on exomes and
panels cut from them), and nothing else.

The question is how much faster annotating a whole genome gets when vcfcache supplies the variants it
has already seen, with output identical to direct annotation. Four annotators are measured, each run
as its authors ship or recommend it:

- fastVEP 0.5.0
- vep-rs 0.5.0
- Ensembl VEP 116.3
- SnpEff 5.4c with SnpSift

Earlier benchmarks were made with older versions and setups. They were removed on 2026-12-04 and
remain in the git history: the last commit that holds them is `cac6639bc`.

## Layout

| Path | What it is |
|---|---|
| `data/runs.tsv` | One row per timed run: the raw measurements. |
| `data/compare.tsv` | One row per cached run and comparison category (cached against direct output). |
| `data/genomes.tsv` | The genomes and how many of their variants miss each cache. |
| `results/` | Tables (`.md`, `.tsv`) and figures (`.png`, `.pdf`), all made by `analyze.py`. |
| `harvest.py` | Fetches the per-genome result files from both clusters, read only over ssh, and writes `data/`. |
| `analyze.py` | Checks `data/` and writes `results/`. It needs matplotlib for the figures (`--no-figure` skips them). |
| `readme_figure.R` | Run `Rscript --vanilla benchmarks/readme_figure.R` with ggplot2 to draw both README themes from `results/assays_table.tsv`. |
| `campaign/` | The scripts that ran the benchmark on the Slurm clusters (see [Reproducing](#reproducing)). |

To refresh everything after new runs finish:

```bash
python benchmarks/harvest.py
python benchmarks/analyze.py
```

`harvest.py` writes a campaign scenario (or the exomes, or the panels) only once all 160 genome
runs are complete. `--partial`
writes unfinished ones too. `analyze.py` needs Python with matplotlib (e.g. the system
`python3`); the PDFs carry no creation date, so an unchanged input gives byte-identical files.

## Status (2026-12-08)

| Experiment | Cluster | State |
|---|---|---|
| Campaign, full scenario | ITCCprod | Done: 40 genomes, 4 annotators, 720 timed runs. |
| Campaign, light scenario | ITCCprod | Done: 40 genomes, 4 annotators. |
| Campaign, vanilla scenario | ITCCprod | Done: 40 genomes, 4 annotators. |
| Exomes and panels | ITCCprod | Done: 40 genomes, 4 annotators, jobs 4448-4607; panels 3 repeats. |
| CPU calibration | ITCCdev | Done: 6 genomes, 4 annotators. |
| Scaling with cores and memory | ITCCdev | Done: 2 genomes, 1-16 cores, 4-16 GB limits. |

## What was measured

### Arms

Every genome runs one direct (uncached) annotation and several cached ones. All arms of a genome run
in one job on one exclusive node: the cached arms first, the direct run last.

| Arm | Cache | Misses |
|---|---|---|
| `uncached` | none: direct annotation, the baseline D | all |
| `af001` | the public gnomAD v4.1 joint blueprint, AF ≥ 1% (18.9 M sites) | 5.3-21% of a genome, median 7.6% |
| `cohort` | the blueprint plus 6 training genomes (3 KPGP, 3 SGDP, not among the 40) | median 5.1% |
| `rerun` | the cohort cache plus the genome itself, so vcfcache's own cost R | none |
| `af001_n10`, `cohort_n10` | fastVEP only: as above, with the misses annotated from 1 kb copies of the same sources | as above |

fastVEP reads its sources in blocks of genome and pays per block opened. The direct run always uses
the advised 65 kb blocks. Only the miss step of a cached run may read a second copy of the same
sources in 1 kb blocks; it reads the same data and gives identical output.

### Experiments

1. **Campaign** on ITCCprod (Intel Xeon Broadwell, 16 cores and 30 GB per node).
   - Genomes: 40 whole GRCh38 genomes, 20 KPGP (Korean) and 20 SGDP (worldwide), 4.5-6.2 M variants
     each.
   - Settings: annotators and bcftools run with 8 threads or forks; one run per arm.
   - Scenarios:
     - **full**: the reference pipeline. ClinVar, gnomAD v4.1 exomes, dbSNP 156, SpliceAI and PhyloP
       (taken from the gnomAD exomes files), REVEL 1.3, AlphaMissense, pLI, LoFtool and the GWAS
       Catalog, plus two mock custom tracks of about 95 M rows standing in for in-house predictions.
       fastVEP reads its own source set (also OMIM and RepeatMasker). SnpEff takes the 8 VCF sources
       of the VEP stack through SnpSift.
     - **light**: ClinVar, gnomAD, dbSNP, REVEL and AlphaMissense. SnpEff takes the first three.
     - **vanilla**: the annotator alone with the same flags (`--hgvs`; SnpEff with its database).
   - **Exomes and panels** (full scenario): each genome cut to the Twist core exome targets padded by
     125 bp (78 Mb) and to the ACMG SF v3.3 genes' MANE Select CDS padded by 20 bp (0.42 Mb), with the
     same caches and arms. One job per annotator and genome runs both assays. Before an assay's
     first timed run, untimed warm-up runs (the direct run; fastVEP also its 1 kb arm) and a read of
     the cache files fill the page cache, since short runs would otherwise mostly measure cold
     reads. Panels run 3 times (the analysis takes the median), exomes once. Results go to
     `wes_<sample>` and `panel_<sample>_r<n>` next to the genomes' `wgs_<sample>`.
2. **Calibration** on ITCCdev (AMD EPYC Rome, 16 cores and 31 GB per node).
   - What runs: the full scenario on 6 of the 40 genomes, spanning the miss rates (KPGP-00086,
     KPGP-00128, LP6005442-DNA_B03, LP6005443-DNA_A07, LP6005677-DNA_G01, LP6005592-DNA_C05).
   - Question: do the speedups hold on another CPU generation?
3. **Scaling** on ITCCdev.
   - Genomes: KPGP-00128 (8.2% misses) and LP6005592-DNA_C05 (21% misses).
   - Cores: every process of a run is confined to the first n cores (`taskset`), with n annotator
     threads or forks and n bcftools threads. n is 1-16 for fastVEP and vep-rs, 4-16 for VEP
     (1-2 cores exceed the 12 h job limit) and 2-16 for SnpEff.
   - Memory: Slurm cgroup limits of 4, 8 and 16 GB at 16 cores; not for SnpEff, which needs about
     28 GB.
   - Repeats: KPGP-00128 ran twice at every core count; the two runs agree within 3%.

### Output checks (`analyze.py` stops if one fails)

- **fastVEP and vep-rs:** every cached output has the same digest as the direct one, with INFO tags
  sorted.
- **Ensembl VEP:** identical except `HGNC_ID` in a few hundred records per genome. This is a known
  VEP bug ([ensembl-vep#1959](https://github.com/Ensembl/ensembl-vep/issues/1959)): the field depends
  on which variants share a fork, so VEP's own direct output also changes with the number of forks.
  `campaign/vep116_compare.py` compares record by record.
- **SnpEff:** identical up to the order of INFO tags (`campaign/snpeff_compare.py`).
- **Across clusters and core counts:** the direct output of a genome is the same everywhere. For VEP
  this holds among runs with the same number of forks.

## Results

Full tables are in `results/*.md`. Speedup is D / C, the median over the 40 genomes, full scenario:

| Annotator | Direct (median) | AF ≥ 1% cache | cohort cache | rerun |
|---|---|---|---|---|
| fastVEP 0.5.0, misses at 65 kb | 692 s | 1.95x | 1.80x | 11.1x |
| fastVEP 0.5.0, misses at 1 kb | 692 s | 3.55x | 3.64x | – |
| vep-rs 0.5.0 | 2,818 s | 6.85x | 8.58x | 56x |
| Ensembl VEP 116.3 | 14,558 s | 12.2x (97% of ideal) | 15.8x | 243x |
| SnpEff 5.4c | 5,984 s | 8.00x | 9.27x | 54x |

- **Campaign** (`campaign_full_table.md`, `campaign_full_figure.png`):
  - The slower an annotator is per variant, the closer the speedup comes to the ideal D / (R + m·D),
    where every miss costs what it costs in the direct run.
  - The genomes with the most misses (African, up to 21%) gain least.
- **Scenarios** (`scenarios_table.md`, `scenarios_figure.png`; per genome:
  `campaign_{vanilla,light,full}_table.md`): the same 40 genomes with 0, 5 and 11 sources (SnpEff 0, 3,
  8). Medians over the genomes, vanilla / light / full:

  | Annotator | Direct, min | AF ≥ 1% cache | Rerun |
  |---|---|---|---|
  | fastVEP, misses at 65 kb | 1.9 / 9.6 / 11.5 | 2.00x / 1.92x / 1.95x | 2.3x / 9.7x / 11.1x |
  | fastVEP, misses at 1 kb | – / 9.6 / 11.5 | – / 3.87x / 3.55x | – |
  | vep-rs | 1.6 / 41.7 / 47.0 | 2.06x / 6.46x / 6.85x | 3.0x / 63x / 56x |
  | Ensembl VEP | 137 / 193 / 243 | 12.4x / 11.8x / 12.2x | 218x / 222x / 243x |
  | SnpEff | 95 / 100 / 100 | 8.53x / 8.51x / 8.00x | 61x / 56x / 54x |

  - Ensembl VEP and SnpEff spend most of their time on their own work (consequences, HGVS), so
    vcfcache gives them the same speedup with or without sources.
  - fastVEP and vep-rs annotate a bare genome in under 2 minutes; there vcfcache's own step (30-60 s
    per genome) bounds the speedup to 2-3x. Their sources are what makes them slow, and vcfcache saves
    most of that time: vep-rs 40 of 47 minutes per genome in the full scenario.
- **Exomes and panels** (`assays_table.md`, `assays_figure.png`; per genome:
  `assay_{wes,panel}_table.md`): each genome cut to the Twist core exome (74-109 k variants) and to
  the ACMG SF v3.3 CDS (205-345 variants), full scenario. Medians over the genomes, panel / exome /
  genome:

  | Annotator | Direct | AF ≥ 1% cache | Cohort cache | Rerun |
  |---|---|---|---|---|
  | fastVEP, misses at 65 kb | 7 s / 4 min / 12 min | 1.07x / 2.62x / 1.95x | 1.08x / 2.86x / 1.80x | 1.2x / 18x / 11x |
  | fastVEP, misses at 1 kb | 7 s / 4 min / 12 min | 0.43x / 3.86x / 3.55x | 0.43x / 4.22x / 3.64x | – |
  | vep-rs | 14 s / 3 min / 47 min | 1.11x / 4.31x / 6.85x | 1.15x / 4.82x / 8.58x | 1.7x / 9.9x / 56x |
  | Ensembl VEP | 48 s / 9 min / 243 min | 2.34x / 2.90x / 12.2x | 2.39x / 2.93x / 15.8x | 8.8x / 47x / 243x |
  | SnpEff | 111 s / 6 min / 100 min | 1.22x / 1.92x / 8.00x | 1.21x / 2.09x / 9.27x | 1.3x / 4.0x / 54x |

  - Exome misses: median 6.4% against the AF ≥ 1% cache, up to 29% in African genomes.
  - On exomes every annotator gains 2-4x, fastVEP most with 1 kb miss sources. Ensembl VEP reaches
    only 25% of the ideal there: a cached run takes about 190 s, of which 12 s is vcfcache, for some
    5,000 misses spread over the exome (cost per miss 4.9x a direct variant). On panels its start-up
    (direct 48 s for 270 variants) is what vcfcache saves, 2.3x.
  - Panels: the annotators' fixed start-up dominates (SnpEff loads its database for about 85 s on
    every run), so the cache gains little: 1.1-1.2x for fastVEP, vep-rs and SnpEff. fastVEP's 1 kb
    miss sources cost about 10 s of index loading and make panels slower (0.43x); panels and single
    chromosomes need the 65 kb sources.
  - All 2,240 cached exome and panel runs (560 exome, 1,680 panel) pass the output checks (fastVEP and vep-rs identical, VEP
    only HGNC_ID, SnpEff only INFO tag order).
- **Calibration** (`calibration_table.md`, `calibration_figure.png`):
  - The newer AMD EPYC runs every annotator 1.8-2.6x faster.
  - Ensembl VEP and SnpEff keep their speedups.
  - fastVEP and vep-rs lose a quarter to a third: the EPYC speeds them up about 2.5x, vcfcache's own
    step only about 1.8x.
- **Scaling** (`scaling_table.md`, `scaling_figure.png`):
  - vcfcache's own work scales almost linearly with cores: a rerun takes about 10x less time on 16
    cores than on 1.
  - Direct fastVEP and vep-rs gain only 2-3x from 1 to 16 cores, so their speedups grow with cores.
    fastVEP's 1 kb arm goes from 1.6x to 2.6x, vep-rs's AF ≥ 1% cache from 3.5x to 5.2x.
  - Ensembl VEP and SnpEff scale about as well as vcfcache, so their speedups stay flat.
  - Memory limits of 8-16 GB cost no time. At 4 GB the direct fastVEP and vep-rs runs are killed,
    while Ensembl VEP and every rerun still fit.

## Reproducing

### On ITCCprod (`/results` on the workers = `/mnt/data/slurm-results` on the head node)

The scripts are deployed in `/results/fastvep05/cost_model` and run as `appuser`. The deployment
`/results/deployment/vcfcache-0.6.0` is vcfcache 0.6.0.

1. `cohort40_prep.sh`: the 40 genomes, the cohort cache input and the miss rates
   (`/results/cohort40/prep`).
2. `[STACK=light|vanilla] cohort40_submit.sh <deployment>`: annotates the cache parts, then submits
   one measurement job per annotator and genome (`cohort40.sh <deployment> <annotator> measure
   <sample>`). `ASSAYS="wes panel" cohort40_submit.sh <deployment>` submits the exomes and panels
   (full scenario; its cache parts must exist).
3. `cohort40.sh` sources `vep116_stack.sh` and `snpeff_stack.sh` for the two annotators' command
   lines and compares outputs with `vep116_compare.py` and `snpeff_compare.py`. Results go to
   `/results/cohort40/<annotator>[_<scenario>]/wgs_<sample>/{runs,compare}.tsv`.

### On ITCCdev

1. `stage_dev.sh` (run on the ITCCprod head node) copies the inputs and scripts to ITCCdev.
2. `dev_calib_submit.sh` first sets up every node with `dev_node_setup.sh`. It installs the same
   annotator builds as on ITCCprod and checks them against ITCCprod's checksums; for fastVEP's
   transcript cache it uses ITCCprod's file. Then it submits the calibration jobs.
3. `[REP=n] [CORESET=..] [MEMS=..] scale_submit.sh <deployment> [sample] [annotators]` submits the
   scaling jobs. Results go to `/results/scale/<annotator>/c<cores>[_m<GB>][_r<repeat>]/wgs_<sample>`.

### Inputs built before the campaign

The sources, template caches and the cache parts that the full scenario reuses were built earlier.
Their builders are in the git history (`git show cac6639bc:<path>`):

| Input (cluster path) | Builder at `cac6639bc` |
|---|---|
| fastVEP sources at 65 kb and 1 kb (`/results/fastvep05/mission{,10}`) | `benchmarks/gather_engine/cost_model/wgs_mission_stack.sh` (1 kb with `NB=10`); mock tracks: `build_tracks1.sh` |
| Downloads behind them (`/results/fastvep05/acmg/sources`) | `benchmarks/gather_engine/acmg_probe/download.sh` |
| vep-rs tables (`/results/veprs05/mission`) | `benchmarks/gather_engine/cost_model/veprs_mission_stack.sh`, `veprs_mission_join.sh` |
| Ensembl VEP custom VCFs (`/results/vep116/mission/custom`) | `benchmarks/gather_engine/cost_model/vep116_custom.sh` |
| SnpSift sources (`/results/snpeff/mission/src`) | `benchmarks/gather_engine/cost_model/snpeff_sources_rebuild.sh`, `snpeff_dbsnp_split.sh` |
| VEP and SnpEff cache parts `bp`, `new` (`/results/{vep116,snpeff}/mission/parts`) | `benchmarks/gather_engine/cost_model/wgs_mission_vep116.sh`, `wgs_mission_snpeff.sh` (part mode) |
| Template caches (`/results/fastvep05/caches`, `/results/veprs05/caches`) | `benchmarks/gather_engine/prep/build_fastvep_cache.sh`; vep-rs: `/results/veprs05/build_cache.sh` on the cluster |
| Annotator installs | `benchmarks/gather_engine/prep/{dl,install}_{fastvep,vep}.sh` |
| Exome and panel regions (`/results/fastvep05/cost_model/regions`; md5 `f75e8443…` exome, `766f0534…` panel) | `benchmarks/prepare_assay_data.py` (Twist core exome targets hg38; ACMG SF v3.3 genes on Ensembl 115 MANE Select CDS) |

The gnomAD AF ≥ 1% blueprint is vcfcache's public Zenodo blueprint
(`resources/zenodo/blueprints/metadata_bp_gnomad_v4.1_GRCh38_joint_af001.yaml`).
