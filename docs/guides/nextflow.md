# Nextflow and separate containers

**Keep your existing annotator image.** From v0.7, two VCFcache processes wrap
your annotation module. You do not need a combined VCFcache + VEP image. For a single job, [standalone annotation](own-pipeline.md)
can overlap lookup and annotation and avoids writing the portable handoff.

```text
sample + cache → lookup ┬─ indexed misses → existing VEP ─┐
                        └─ saved hits and order ──────────┴→ merge → complete sample
```

With no misses the workflow skips VEP. Only the complete sample goes to downstream
processing. VEP statistics, if enabled, describe the misses alone.

**Contig names (development version, after 0.7.0).** If nonempty input and
cache share no contigs with records, lookup stops before launching the annotator.
With partial overlap, the routing subworkflow shows a warning for likely naming
differences such as `1` vs `chr1`. The lookup statistics include `contig_warning`
when present. No labels are changed. With the **0.7.0 image**, check
[names and assembly](compatibility.md#prepare-input) yourself: a mismatch can
send every record to the annotator.

## Which Nextflow version?

The supplied DSL2 modules require **Nextflow ≥25.04**. They use
[eval outputs](https://docs.seqera.io/nextflow/process#eval-output-eval)
(introduced in 24.04) and [topic channels](https://docs.seqera.io/nextflow/reference/channel#topic)
(stable in 25.04). We tested 25.10.2 with Java 21.

**Older workflow, e.g. 23.10.1?** Keep your local processes and call the
[split CLI](#try-it-without-nextflow) directly. Neither command depends on
Nextflow or requires `eval` or `topic:`. For one recipe per run, keep the
original metadata unchanged throughout.

## Five-minute Nextflow tutorial

Use Bash with the [Git installation](../get-started/install.md#git) activated,
bcftools, bgzip, tabix and Nextflow (tested with 25.10.2 and Java 21).
Start at the repository root. The CLI and container do not install the DSL2
examples. This tiny test uses bundled records and bcftools in place of VEP.

```bash
NF="$PWD/integrations/nextflow"
mkdir nf-check
cd nf-check
bash "$NF/examples/demo/prepare.sh" fixtures
nextflow run "$NF/examples/demo" -with-trace first.tsv
bash "$NF/examples/demo/verify.sh" fixtures results first.tsv
```

You should see seven records in the mixed sample (one hit, six misses)
and one in the all-hit sample. The external process runs **once**, for the
mixed sample only. The verification script compares both merged outputs with
standalone VCFcache. Check the statistics in `results/mixed.identifiers.lookup.json`.

```bash
nextflow run "$NF/examples/demo" -resume -with-trace resumed.tsv
grep -c CACHED resumed.tsv  # 5: two lookups, one annotation and two merges
```

These are two different kinds of reuse. VCFcache reuses allele annotations
across **different samples**. Nextflow's `-resume` reuses **unchanged tasks**
from an earlier execution. The first run above needs no task cache.

### Use containers

After preparing the fixtures on the host, choose one of the following.
The two images must be accessible to your workers. To build a local image instead, follow the
[checkout instructions](https://github.com/julius-muller/vcfcache/tree/main/integrations/nextflow)
and override `--vcfcache_image`.

=== "Docker"

    ```bash
    nextflow run "$NF/examples/demo" -profile docker \
      --outdir docker-results -with-trace docker.tsv
    bash "$NF/examples/demo/verify.sh" fixtures docker-results docker.tsv
    ```

=== "Apptainer"

    ```bash
    apptainer pull vcfcache.sif docker://ghcr.io/julius-muller/vcfcache:0.7.0
    nextflow run "$NF/examples/demo" -profile apptainer \
      --vcfcache_image "$PWD/vcfcache.sif" --outdir hpc-results -with-trace hpc.tsv
    bash "$NF/examples/demo/verify.sh" fixtures hpc-results hpc.tsv
    ```

For offline clusters, stage the bcftools image too and set the
`EXTERNAL_ANNOTATOR` container to its SIF path in your site configuration.

## Try it without Nextflow

Build or download a [matching cache](../reference/caches.md) once with
`cache-build`. Setup is unchanged. The cache's recipe, assembly, tool **and data**
versions, plugin configuration and field order must match the external process.
For example, build a **new** cache for VEP 110; do not use a VEP 115 cache with it.

After [the offline tutorial](../get-started/tutorial.md), in the same shell:

```bash
vcfcache lookup -a "$CACHE" -i sample.bcf -o lookup --threads 2
bcftools index -n lookup/misses.vcf.gz
# Only this step needs the annotator and its resources:
bcftools annotate -a reference.bcf -c INFO/CLNVAR --pair-logic exact \
    -Oz -o external.vcf.gz lookup/misses.vcf.gz
vcfcache merge -d lookup -i external.vcf.gz -o complete.vcf.gz --threads 2
diff -u cached.records <(bcftools view -H complete.vcf.gz)
```

For a **different lookup with zero misses**, omit both the annotation task and `-i`:

```bash
vcfcache merge -d all-hit-lookup -o complete.bcf
```

## Stable interface for 0.7.x

Across 0.7.x patch releases, we will preserve the documented `lookup` and
`merge` flags, defaults, handoff names below and zero-miss behaviour.
Newer 0.7.x merges will read intact schema-1 bundles written by earlier
0.7.x lookups. Pin both stages to the same release where possible; this
is not a promise that an older reader can read a newer bundle.

Use `statistics.json` for `input_variants`, `missing_variants`, `hits`,
`hit_rate` and `lookup_seconds`. Merge statistics include the same counts
and rate, plus `output_variants` and `merge_seconds` instead of lookup time.
Ignore additional JSON fields. Keep `manifest.json` and `state/` intact;
do not parse shard files or rely on their internal layout. An unsupported
schema fails before publishing output.

## Handoff contract

| Stage | What to provide | What to keep |
| --- | --- | --- |
| Lookup | Sorted indexed VCF.gz or BCF; local recipe directory with `annotation.yaml`, annotated BCF and CSI | Entire new directory: `misses.vcf.gz` + TBI, `manifest.json`, `statistics.json`, `state/` |
| External module | Just the misses and index, plus its ordinary references | VCF, VCF.gz or BCF with annotations in INFO. No index required by merge. |
| Merge | Unmodified lookup directory and annotated misses | New `.vcf.gz` + TBI or `.bcf` + CSI, and `<output>.statistics.json` |

- Lookup also accepts `--format bcf` (CSI) and `--format vcf` (plain, no index).
  Prefer BCF for coordinates outside TBI's range. The supplied DSL2 modules use VCF.gz.
- Merge works in fresh scratch space on the output filesystem. It does not need
  the original input, cache, recipe executable or network. Keep the directory
  together when moving or resuming; never edit it. Use a new output name per run.
  Treat the bundle as sensitive sample data. Keep it in private work storage.
- The manifest records a schema version, recipe SHA-256, assembly, expected tool
  version, INFO definitions, counts and file checksums. These detect accidental
  changes, not malicious replacements. Neither command executes the recipe or
  its version probe. Optional `merge --tool-version 110.1` compares a caller-reported
  string with the recipe pin, not an independently measured version.
- Keep every record, even those with no annotation. Preserve order, alleles,
  ID, QUAL, FILTER, samples, genotypes, FORMAT and unrelated INFO. Do not normalize,
  sort ties, split, filter or add custom columns between lookup and merge.
  Merge checks counts and ordered identity including FORMAT, INFO declarations
  (Number/Type and exact CSQ declaration), and the final count. It cannot verify
  the correctness of INFO values or distinguish recipes with identical headers.
  [Check against direct annotation](verify-output.md) before scaling up.
- On a CSQ mismatch check plugin order, versions and flags. On missing records,
  check filters, unsupported contigs and truncated output. Correct the external
  step and rerun merge. On a checksum failure recreate the lookup.
- Statistics use record counts, fractional hit rate (null for empty input) and
  seconds per VCFcache stage. Use Nextflow `-with-trace` for the external stage,
  or wall time around the complete workflow. These JSON files are not standalone
  `vcfcache compare` directories.

## Connect your VEP module

The [DSL2 examples and tests](https://github.com/julius-muller/vcfcache/tree/main/integrations/nextflow)
include a small offline example, an nf-core VEP subworkflow and wiring for
[a VEP-first pipeline](https://github.com/julius-muller/vcfcache/tree/main/integrations/nextflow/examples/dkfz).
These are local components, not an upstream nf-core release.

For an existing workflow, connect the `misses` channel from `VCFCACHE_ROUTE`
to your module. Pass its annotated records and the unchanged `waiting` and
`bypass` channels to `VCFCACHE_RESTORE`. Publish only the merged sample.
The VEP subworkflow handles the pinned nf-core module's separate VCF and TBI
channels for you.

To try the supplied VEP example, replace the paths below. **Two caches are
required:** `--cache` points to the VCFcache recipe, `--vep_cache` to Ensembl's
directory containing `homo_sapiens/`. This example assumes a GRCh38 recipe
built for VEP 116.3 with exactly the flags shown, not the public quick-start
recipe. Use the same references, plugin data and flags in both runs.

```bash
args=(--id example --recipe vep116 --input /data/example.vcf.gz
      --cache /data/sites/cache/vep116 --vep_cache /data/vep
      --assembly GRCh38 --release 116 --fasta /data/GRCh38.fa
      --vep_args='--everything --no_escape')
nextflow run "$NF/examples/vep" -profile docker "${args[@]}" \
  --use_vcfcache false --outdir direct -with-trace direct.tsv
nextflow run "$NF/examples/vep" -profile docker "${args[@]}" \
  --use_vcfcache true --outdir complete -with-trace complete.tsv
```

Check the indexed outputs in `direct/` and `complete/` against one another
with the [verification guide](verify-output.md), including the exact CSQ
header, genotypes and record order. If your pipeline adds nonstandard
columns after VEP, keep that step downstream of merge.

Use `[meta, sample, index, cache]` with a unique `[meta.id, meta.recipe]` per
invocation. Keep that key intact through VEP. Results join by key, not arrival
order. If you added `recipe` to an existing metadata map, joining it later
with the original map can silently drop samples. For one recipe and unique
sample IDs use `VCFCACHE_ORIGINAL_META(samples, VCFCACHE_RESTORE.out.vcf)`
with the original `[meta, sample, index]` channel, then join its `out.vcf`
downstream. For multiple recipes retain the composite key.
Use different recipe IDs and caches for different plugin combinations.
The examples publish only final outputs and statistics, not hits or annotated misses.
Use the same work directory and `-resume` after an interrupted run.

## Moving to Slurm

Use your existing Slurm profile with the appropriate queue, CPU and memory
requests for each process. The Apptainer profile alone does not submit jobs.

1. Start with one sample and your usual VEP flags, image, references and CPU
   allocation. Compare direct VEP with the **merged** output, including CSQ,
   sample columns and the index. Then try two inputs together, one with no misses.
2. Keep the sample tuples on one queue channel. Supply shared references as
   values. Mount the cache and references read-only at paths accessible to every
   worker. Reserve private, shared, writable storage for work and final output.
   Never publish intermediate VEP results as complete samples.
3. Keep the launch directory, `.nextflow/` and `work/` until validation is complete.
   On unchanged inputs, check that `-resume -with-trace resumed.tsv` reuses
   completed tasks. If tasks unexpectedly repeat, check paths, file timestamps
   and mount consistency. Use new, versioned paths when resources change.
4. Time the entire workflow for throughput. For per-sample execution time, add
   lookup, VEP on misses and merge from the trace. Don't count tasks reused by
   Nextflow as fast annotation. Startup can dominate a short, single-sample run.

If merge is slow on network storage, try running just that process on
worker-local scratch. Keep the work directory on shared storage for resume.
Provide enough space for intermediate files and make the scratch directory
accessible inside your container. Compare complete outputs and elapsed time
including stage-out. See `integrations/nextflow/pilot/rust/local-merge.config`
for a site-specific example. Do not ignore timestamps on mutable inputs.

The checkout includes a multi-sample example and Slurm validation procedure
under `integrations/nextflow/pilot/batch/`. Its partitions, resource paths and
worker exclusions are site-specific.

Standard INFO-only annotators can use the same split. A tool that appends extra
columns or needs a separate per-sample table needs an adapter; keep it downstream
until then. Only [sample-independent annotations](compatibility.md) belong in a cache.
