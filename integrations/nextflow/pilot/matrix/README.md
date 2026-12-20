# Paired Nextflow benchmark across assays

This is a site-specific validation of the v0.7 candidate, separate from the
[cohort study](../../../../benchmarks/README.md) and [shared-storage pilot](../rust/README.md).
It does not modify the paper. Do **not** infer a Nextflow advantage from a
comparison of cached versus direct annotation.

- Six different evaluation genomes (3 KPGP, 3 SGDP) including the high-miss
  LP6005592-DNA_C05. Each contributes the full GRCh38 genome, a Twist Core
  exome subset (+125 bp) and an ACMG SF v3.3 MANE CDS subset (+20 bp).
  Derived regions are not separately sequenced specimens or independent donors.
- Four full recipes: Ensembl VEP 116.3, SnpEff 5.4c + SnpSift, fastVEP 0.5.0
  and vep-rs 0.5.0. Same 18,869,857-site gnomAD ≥1% blueprint, annotated
  separately per recipe. Direct fastVEP uses 65 kb blocks; both cached
  paths use 1 kb copies of the same sources for WGS/WES, 65 kb for panels.
  The ANNOVAR RefGene control is a [different experiment](../annovar/README.md).
- Each job runs **D** (Nextflow direct), **C** (Nextflow lookup → external
  annotation → merge) and **S** (standalone cached CLI) once, rotating all six
  orders across donors. No resume. All three execute on the same exclusive
  16-CPU worker using node-local scratch, 8 configured threads/forks where
  supported, the original multi-JVM SnpEff stack, and identical sample bytes.
  Nextflow 25.10.2 uses the local executor inside Slurm; lookup/merge use
  Apptainer, VEP uses its own image and other annotators run on the host.
  Three donors per cluster, different donors per site. The atypical prod
  worker sl-w5 is excluded. Do not estimate a cluster effect from this design.
- Times include fresh invocation, conversion, compression, TBI and publication.
  Input extraction, cache staging/build, queueing and comparison are outside.
  D/C is the within-Nextflow speedup. C/S measures relative cost of these
  two complete cached paths, **not** pure scheduler overhead: S writes an
  intermediate BCF, C exchanges indexed VCFs between tasks. D − C is time saved.
  These are single-input latencies, not batched throughput or tool rankings.

## Reproduce

Use the [batch staging procedure](../batch/README.md) on both clusters.
Stage a new private run directory at `/mnt/data/slurm-results/<run>` on each
head (mounted on workers at `/results/<run>`), with `jobs/`, `log/`,
`benchmarks/campaign`, `integrations/nextflow`, matching VCFcache 0.7.0
wheel extracted here (including dist-info), and its `release07.sif`.
The December run linked the SIF, offline Nextflow binary and framework,
and BEDs from `nf07-batch-ae4a76c18-20261220`. Both release version
checks must pass. The local worker resources and paths are specified in
`run.sh` and `stream.sh`. Keep ≥26 GB available on worker scratch.

As the benchmark user, from the staged run directory (replace dev with prod):

```bash
pilot=integrations/nextflow/pilot/matrix
bash "$pilot/snpeff-cache.sh"
bash "$pilot/submit.sh" dev all
```

Submission uses the first panel per recipe as an afterok prerequisite;
`pilot` instead of `all` submits just these. Never edit the job ledger
while submitting. Failed jobs retain scratch; successful jobs retain timing,
trace, comparison, input digest and recipe evidence on shared storage.
A job is accepted only with PASS, correct counts, no task reuse, matching
schema and ordered records. INFO tag order is counted separately; the only
permitted value differences are the campaign's VEP HGNC_ID and CLIN_SIG
order exceptions and SnpEff's specific multiple-stop-codons ANN warning.
No ClinVar string differences are allowed.

## SnpEff cache provenance

The initial dev panel (job 255) failed at record 46: the pre-existing
annotation cache encoded a ClinVar trait name with '?' instead of 'é'.
The source VCF and direct SnpSift output retained UTF-8. Both cached paths
returned the stored string. The comparator caught it; do not normalize it
away. The setup script reconstructs a private BCF from the original 12
blueprint parts, restores only exact-allele CV_CLNDN values from the original
ClinVar resource, and verifies the changes at affected positions. It does
not use sample outputs, edit the original caches or change any variant keys.
The benchmark pins the SnpEff locale to C.UTF-8. Supersede both original
SnpEff pilot cells so all SnpEff runs use this same cache preparation.

## Collect locally

```bash
bash integrations/nextflow/pilot/matrix/collect.sh drafts/v07-nextflow-matrix
```

Pass a second argument to select another run directory. Exit 75 means
active jobs or unavailable SSH, 1 means incomplete or rejected evidence.
Only aggregate job evidence is retrieved; no VCFs. When all 72 triplets
pass, R/ggplot2 writes paired data, medians, a standalone supplement,
and combined and individual PDF and 600 dpi PNG panels. The two site
TSVs are sufficient to rerender offline with `Rscript figure.R <directory>`.
