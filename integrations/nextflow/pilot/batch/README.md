# Paired Nextflow / Slurm validation

This is a **site-specific experiment**, not an installation requirement. For a
portable example see [Nextflow](../../README.md). The [first pilot](../README.md)
compares three *cached* paths on one worker. This study asks a different question:
how much faster is a multi-input Nextflow workflow using VCFcache than the same
Nextflow workflow running VEP on every record?

## Design and acceptance criteria

- Two independent clusters, five eligible workers each. One reserved coordinator
  per site (dev-sl-w6 or sl-w5); the atypical production worker sl-w5 never
  executes measured tasks. Tasks request exclusive workers, eight CPUs, 24 GB.
  Matched by sample and site, not necessarily by physical worker.
- Three public GRCh38 genomes and six Twist exome subsets (125 bp padding)
  from six genomes, including the same three WGS inputs. Two KPGP, four SGDP.
  Count neither the subsets nor the second deployment as independent donors.
  The two ACMG panels are deployment checks only.
- Same nf-core VEP module, VEP 116.3 full recipe, eight forks, Apptainer,
  Nextflow 25.10.2. The prebuilt 1% gnomAD blueprint cache is annotated with
  that recipe at each site. Local cache headers can differ. Check cross-site
  counts, not binary equality of the compressed files.
- One invocation per arm per cluster: 9 direct tasks vs 27 cached tasks
  (lookup, VEP, merge). Dev cached first, prod direct first. No timed repeats.
  Use separate launch and work directories. Both publish indexed VCF.gz.
  Exclude setup, resume and comparison from first-run timers.
- Require valid indexes, equal ordered records and schema, nontrivial hit and
  miss counts and no unexplained changes. Report INFO tag order, VEP HGNC_ID
  and CLIN_SIG list order separately. Require all 36 tasks per cluster to
  reuse the original hashes on an unchanged resume. Never substitute resume
  times for first-run measurements.
- Report median paired speedup by cluster and assay. Review targets: ≥8× WGS
  and ≥2× exome; ≤15% WGS and ≤20% exome additional task time relative to
  matched earlier standalone cached runs. The latter is descriptive, not a
  paired estimate of Nextflow overhead: workers, storage and timers differ.
  A missed target calls for review, not sample exclusion.

## Site procedure

Start with the [first pilot staging prerequisites](../README.md#repeating-on-the-same-infrastructure)
in a fresh private shared directory. Include the harness, validator, comparator,
VEP stack script and shared resources. Copy the verified full recipe snapshot
from the corresponding first pilot (dev job 146 or prod job 4643) as
`reference.yaml`. Check mounts and permissions on all workers. The coordinator
needs nested sbatch, the pinned Java and Python paths in run.sh, and shared
storage with at least 60 GB free. From the staged directory on the head:

```bash
site=dev
headnode=dev-sl-w6  # prod: site=prod, headnode=sl-w5
pilot=integrations/nextflow/pilot/batch
root=/results/${PWD##*/}
submit=(sbatch --parsable -p benchmark --exclusive -N1 -D "$root")
prep=$("${submit[@]}" -c8 -t 00:45:00 -o "$root/log/prep-%j.txt" "$pilot/prepare.sh")
smoke=$("${submit[@]}" -c4 -t 00:45:00 -w "$headnode" --dependency="afterok:$prep" \
    -o "$root/log/smoke-%j.txt" "$pilot/run.sh" "$site" smoke)
"${submit[@]}" -c4 -w "$headnode" -t 11:40:00 --dependency="afterok:$smoke" \
    -o "$root/log/batch-%j.txt" "$pilot/run.sh" "$site" batch
```

Preparation produces a tab-separated manifest (`id`, absolute `vcf`, `records`),
adjacent TBI indexes, recipe, argument and checksum snapshots. Use unique IDs
prefixed with the assay. Only use this benchmark with mixed hits and misses.

For the December run, paired panel checks (dev 160, prod 4675) each matched
496/496 direct records and reused 8/8 tasks before the full cohort (169 and
4684). Both sites had identical input VCF.gz checksums, VEP arguments and
container checksums. The cache BCFs had different build timestamps but the
same 18,869,857 records (SHA-256 of decompressed BCF after the header:
`3a33024fc8a7aae376e31516a7d4f36df70c5c6533240802fd1d474d21000bc1`).

The initial default resume check reran tasks on prod. The full dev run
also reran tasks with default hashing. The **benchmark only** now uses
[immutable.config](immutable.config) on both clusters:
ignore timestamps for Nextflow caching and check the staged inputs against
SHA-256 before the unchanged resume. Keep reference mounts read-only and
versioned. Do not copy this setting for mutable data; same-size changes can be
missed. Cache mode is not part of the production modules.

## Results (20 December 2026)

| Site | WGS median | Exome median | Direct batch | Cached batch | Batch speedup | Resume reused |
|---|---:|---:|---:|---:|---:|---:|
| Dev | 9.50× | 2.17× | 151.8 min | 17.6 min | 8.63× | 18/36 |
| Prod | 9.71× | 2.50× | 241.5 min | 28.1 min | 8.58× | 36/36 |

Per site, 14,750,442 of 14,751,230 comparisons were identical. The other
788 differed only in HGNC_ID ([Ensembl #1959](https://github.com/Ensembl/ensembl-vep/issues/1959)).
Dev exome execution time vs the earlier standalone pilot missed the +20%
target (+42.3%). Joining eight shards on the shared mount took ~24 s alone.
The [Rust timing control](../rust/README.md) tests local merge scratch separately.

Dev 169 finished all 36 timed tasks. On resume, two lookups, seven VEP tasks
and nine merges ran again. Job 225 rechecked the original work directories via
the **first** traces and produced the timing report. Its nonzero exit preserves
the failed resume gate. The logs do not establish exactly why hashes changed.
Dev 230 with the frozen-input profile passed both panels (496 records, 8/8
tasks reused). This is a separate smoke test, not a repeat of the full batch.

## Review and recovery

Inspect `batch/attempt-<job>/status`, the Slurm log and traces. Keep the work
trees, .nextflow directories and symlink targets together. If interrupted,
ensure previous workers have stopped, correct the cause and resubmit the same
coordinator command with `batch recover` and no stale dependency. This records
a new attempt. A recovered first run is not eligible for whole-workflow timing.
To obtain clean timings rerun in a new directory. For a synthetic local failure,
lost merge file and single-input replacement test, run `bash recovery.sh` here
with the [demo prerequisites](../../README.md#five-minute-smoke-test).

From the repository root with SSH access to both heads and R with ggplot2:

```bash
bash integrations/nextflow/pilot/batch/collect.sh drafts/v07-nextflow
```

The optional second argument is the run directory name. Use a fresh destination
for each campaign. Exit 75 means pending or unavailable. The collector downloads
only timings, comparisons in aggregate, traces and status, not logs or variants.
It normally requires both PASS markers. The report rejects recovered timings.
For the original December pair, explicitly select the independently validated
dev results. This **does not** turn the failed resume into a pass:

```bash
bash integrations/nextflow/pilot/batch/collect.sh drafts/v07-nextflow \
    nf07-batch-ae4a76c18-20261220 audit-169-225
```

To audit a completed run after an unexpected resume, submit `reaudit.sh dev 169`
from the staged root on a worker (substitute site and original job). It needs
the original work directories and immutable input hashes, not the annotator.
It writes a fresh audit directory and returns failure on an unsuccessful resume.

- `tasks.tsv`: raw Nextflow realtime, elapsed duration and difference (includes
  scheduling and detection, not pure queue time), sampled peak RSS, CPU estimate,
  and retained work bytes, not peak disk.
- `samples.tsv`: direct task seconds divided by summed lookup + miss VEP + merge
  seconds. Median ratios are not ratios of medians.
- `workflow.tsv`: measured invocation wall time including startup, publication
  and scheduler delay. Tasks overlap, so do not sum them to estimate throughput.
- `Supplement.md`, `S_NF` figures, summary tables and `Release-readiness.md`
  are standalone review material. No automatic edits to the manuscript,
  release, merge, or external submission.
## Follow-up resume audit (21 December 2026)

[resume-audit.sh](resume-audit.sh) is a dev-only diagnostic on the retained
batch. Run from the same staged directory on a separate coordinator, e.g.:

```bash
sbatch -p benchmark --exclusive -N1 -w dev-sl-w6 -c4 -t 01:20:00 \
  -o log/audit-%j.txt integrations/nextflow/pilot/batch/resume-audit.sh 169 default
```

- `default` (299) and `frozen` (369) use the first 12 Mb of chr1 in all nine
  inputs. They run direct and split workflows from scratch, then resume both.
- `full` (300) repeats only the 27 split tasks on the original nine inputs
  using the frozen profile. It compares with the retained original direct
  outputs and checks those original direct traces; it does not retime VEP
  on all variants. The full and small checks are outside the timing study.
- In the default small control, all nine output pairs passed comparison,
  but only 1/9 direct and 21/27 split tasks were reused. The Nextflow hash
  dumps show different file-input hashes at unchanged VCF paths for eight
  direct VEP and three miss VEP tasks; the three corresponding merges also
  reran. This does not isolate a particular filesystem or timestamp cause.
- For each attempt, inspect `recheck-<job>/<small|full>/log/`. Require
  `OUTPUTS_VALIDATED` for record comparisons and `PASS` for full reuse.
  Keep hash dumps private; they include paths and task configuration.
  Never enable timestamp-independent hashing by default.
