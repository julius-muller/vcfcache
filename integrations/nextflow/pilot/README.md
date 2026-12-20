# Does running VCFcache through Nextflow change elapsed time?

This pilot isolates workflow overhead, **not** the speedup over uncached VEP.
It is separate from the manuscript benchmark. All three timed paths deliver
an indexed bgzip VCF from the same input and prebuilt cache.

| Arm | What runs inside the timer |
|---|---|
| A · standalone | Host VCFcache `annotate`, streamed VEP in Apptainer, BCF → VCF.gz + TBI |
| B · split Bash | Apptainer lookup → VEP → tabix → merge, then copy published files |
| C · split Nextflow | Fresh Nextflow process, local executor, same split tools in Apptainer with the bundled nf-core VEP module and output publication |
| D · control only | Standalone `--uncached` with the same output conversion as A |

B/A measures changing to separate tools and intermediate files. C/B estimates
workflow overhead, including JVM startup, task launch and staging for **one**
sample per invocation, without `-resume`. C/A is the end-to-end change. Ratios
above 1 mean slower. An existing multi-sample pipeline can share startup costs.
Queue delay, input extraction, environment checks and concordance are untimed.

## Design

- KPGP-00128, KPGP-00086 and LP6005443-DNA_A07 on each cluster. Whole GRCh38
  genomes, Twist exome regions (125 bp padding) and ACMG SF v3.3 CDS (20 bp
  padding) from those genomes. Region subsets are not independent patients.
- VEP 116.3, eight forks, manuscript [full stack](../../../benchmarks/campaign/vep116_stack.sh),
  local VEP annotations of the 1% gnomAD blueprint, VCFcache development
  revision `246d1f2ca`, Nextflow 25.10.2, Java 21. No build time included.
- One exclusive 16-CPU allocation per sample and assay. Rotate ABC, BCA,
  CAB across samples and rounds; three rounds on panel and exome, one on
  genome. Nine allocations per cluster, 21 paired observations each. Exclude
  the atypical production worker sl-w5. Never pool dev and prod.
- Use medians within each sample, then the median across samples. Pilot
  targets: genome C/B ≤ 1.05 and C/A ≤ 1.15; exome C/A ≤ 1.20. Report panel
  differences in seconds. These are engineering targets, not equivalence tests.
- Require identical input/output record counts, equal nontrivial miss counts,
  CSQ schema and sample header, fixed fields, record order, FORMAT and INFO
  values. Count INFO ordering separately; report only known VEP HGNC_ID
  changes or CLIN_SIG list ordering as exceptions. Each round tests B and C
  against A; only the panel control tests A, B and C against uncached D.
  See `jobs/<id>/*.comparison.json`. A failed round excludes the entire job.

## First deployment · nf07-246d1f2ca-20261219

Single 289-record panel controls (257 hits, 32 misses). All three cached
paths matched all 289 uncached records exactly on both clusters.

| Cluster | Control / validation | A (s) | B (s) | C (s) | D (s) | Timed jobs | Report |
|---|---|---:|---:|---:|---:|---|---|
| dev | 140 / 145 | 11.90 | 12.69 | 18.30 | 27.03 | 146–154 | 156 |
| prod | 4641 / 4642 | 30.34 | 29.70 | 41.58 | 53.64 | 4643–4651 | 4653 |

These controls are **not** estimates for exomes or genomes. A separate dev
Slurm-executor check (coordinator 141, tasks 142–144) ran lookup, VEP and
merge as three jobs in 64.1 s including scheduling. This tests deployment
only and is excluded from all ratios.

## Validated single-sample results

All 18 timed jobs passed. In 42 paired rounds, both split paths matched
standalone cached VEP for all 29,879,230 input records (59,758,460 comparisons;
no HGNC_ID or ordering exceptions needed). This does **not** compare whole
genomes with uncached VEP. The [Slurm batch study](batch/README.md) does.

| Assay | Dev: C/B | Dev: C/A | Prod: C/B | Prod: C/A |
|---|---:|---:|---:|---:|
| Panel | +51.9% | +62.7% | +44.7% | +52.8% |
| Exome | +4.5% | +7.6% | +7.2% | +7.9% |
| Genome | +4.5% | +3.6% | +2.6% | +6.6% |

[Elapsed time](evidence/runtime.png) · [Overhead](evidence/overhead.png) ·
[Paired observations](evidence/paired.tsv) · [Summary](evidence/summary.tsv)
· [Resources](evidence/resources.tsv). Recreate the plots with
`Rscript --vanilla plot.R evidence` from this directory.

## Collect or refresh

From the repository root with SSH access to the two heads, rsync, Python ≥3.10,
R and ggplot2:

```bash
bash integrations/nextflow/pilot/collect.sh integrations/nextflow/pilot/output
```

This downloads the manifest, logs and job metadata, not variant files. Use
a fresh output directory for a different run ID (optional second argument).
`paired.tsv` contains all validated rounds, `summary.tsv` the paired ratios,
and `runtime.png` and `overhead.png` the per-sample medians. `resources.tsv`
reports lookup/merge internal timers, retained work-directory bytes (not
peak disk usage) and maximum sampled whole-node memory in KiB at 1 s intervals
(not process RSS; unavailable on the initial controls). Nextflow task durations
are in `raw/<cluster>/jobs/<id>/C*.trace`. Check pending/failed IDs on refresh.

## Repeating on the same infrastructure

This is a site-specific harness, not a prerequisite for the [portable demo](../README.md).
Stage a fresh shared run directory under `/mnt/data/slurm-results` on each head,
mounted at `/results/<run>` on workers. Include the repository code,
`release07.sif` built from that revision, the Nextflow executable and offline
`framework/25.10.2`, `regions/acmg*.bed`, `regions/twist*.bed` (one each),
and an empty `log/`. Workers need the cohort40 inputs, bcftools, Python with
PyYAML and the existing VEP stack, cache, reference and plugin files at the
paths in `run.sh`. Keep ≥30 GB free in local scratch; the per-job scratch
path is logged for inspection. Use the benchmark account from the run directory:

```bash
pilot=integrations/nextflow/pilot
root=/results/${PWD##*/}
gate=$(sbatch --parsable -p benchmark --exclusive -N1 -c16 -t 00:30:00 \
    -D "$root" -o "$root/log/%j.txt" "$pilot/run.sh" KPGP-00128 smoke 0)
bash "$pilot/submit.sh" "$gate"
ids=$(cut -f1 campaign.tsv | paste -sd:)
sbatch -p benchmark -N1 -c1 -t 00:05:00 -J nf-report --dependency="afterany:$ids" \
    -D "$root" -o "$root/log/summary-%j.txt" "$pilot/finish.sh" "$root" dev
```

Use `prod` instead of `dev` on production and exclude `sl-w5` there. The
current smoke script validates inline. To test the Slurm executor separately,
export `PILOT_TARGET` pointing to an available worker and submit a small
coordinator with `scheduler` instead of `smoke`; this requires nested sbatch
and shared scratch. The final job writes cluster-only TSVs under `report/`
even on partial completion, returning failure unless all 22 rows are present.

## Other annotators

The [multi-assay study](matrix/README.md) compares cached and direct Nextflow
with cached standalone annotation on the same worker for each input.

See the [fastVEP and vep-rs timing check](rust/README.md) for a single exome with shared storage and local merge scratch.

### ANNOVAR compatibility

The separate [ANNOVAR pilot](annovar/README.md) passed for biallelic hg38
RefGene panel and exome controls. It uses a small dedicated cache and a local
executor. Do not pool these timings with the Slurm campaign. The DKFZ
custom-column step still runs downstream of cached VEP.
