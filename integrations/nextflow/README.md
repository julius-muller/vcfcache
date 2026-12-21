# Nextflow DSL2 · VCFcache 0.7.0

Reuse your annotator container: **lookup → annotate only misses → merge**.
All hits? Only lookup and merge run. See the [CLI contract](../../docs/guides/nextflow.md)
and [DKFZ VEP-first wiring](examples/dkfz/README.md). These are local components,
not an upstream nf-core release. No changes to the cache format or one-time build.

For [four annotators across three assays](pilot/matrix/README.md), compare
cached and direct workflows separately from standalone overhead.
For the VEP 116 timing comparison, see the [single-input pilot](pilot/README.md)
and [multi-input Slurm workflow](pilot/batch/README.md).

## Nextflow versions

The supplied DSL2 modules require **Nextflow ≥25.04** (tested on 25.10.2,
Java 21). They use [eval outputs](https://docs.seqera.io/nextflow/process#eval-output-eval)
and [topic channels](https://docs.seqera.io/nextflow/reference/channel#topic).
For older pipelines such as 23.10.1, keep local modules and call the
[stable v0.7 CLI](../../docs/guides/nextflow.md#stable-interface-for-07x)
directly. The CLI itself does not depend on Nextflow.

## Five-minute smoke test

From the repository root with this branch installed in an active virtual environment,
bcftools ≥1.20, bgzip, tabix and Nextflow (tested: 25.10.2, Java 21):

```bash
NF="$PWD/integrations/nextflow"
docker build --target final -f docker/Dockerfile.vcfcache -t vcfcache:split-test .
mkdir nf-check
cd nf-check
bash "$NF/examples/demo/prepare.sh" fixtures
nextflow run "$NF/examples/demo" -with-trace local.tsv
bash "$NF/examples/demo/verify.sh" fixtures results local.tsv
nextflow run "$NF/examples/demo" -resume -with-trace resumed.tsv
nextflow run "$NF/examples/demo" -profile docker --vcfcache_image vcfcache:split-test \
    --outdir docker-results -with-trace docker.tsv
bash "$NF/examples/demo/verify.sh" fixtures docker-results docker.tsv
```

Skip Docker commands for a local-only run. The demo builds the tutorial cache,
uses a separate bcftools process and compares both complete outputs to standalone
annotation. Expect one mixed sample (1/7 hits), one all-hit (1/1), **one**
external annotation task and five cached tasks on resume. The examples default to
the 0.7.0 image; use the local build when testing a candidate before publication.

For Apptainer, build a SIF from the local Docker image on a machine with both tools,
then provide its absolute path on shared storage. Allow the external bcftools image
to be pulled, or override `process.withName: EXTERNAL_ANNOTATOR` with its local SIF
in a site config. Keep work, reference and sample paths accessible via bind mounts.

```bash
apptainer build vcfcache.sif docker-daemon://vcfcache:split-test
nextflow run "$NF/examples/demo" -profile apptainer --vcfcache_image "$PWD/vcfcache.sif" \
    --outdir apptainer-results -with-trace apptainer.tsv
bash "$NF/examples/demo/verify.sh" fixtures apptainer-results apptainer.tsv
```

## Ensembl VEP

Run the tiny **Docker integration test** from the same scratch directory:

```bash
bash "$NF/examples/vep/test.sh"
```

This runs VEP 115.2 with synthetic GTF/FASTA and networking disabled, takes one
hit from the three direct records as a test-only cache, then checks every record
and the CSQ header after merging. It is a correctness test, not a speed benchmark.

For your own data use a real cache built from the **same** recipe as VEP.
`--cache` is the VCFcache recipe directory, whereas `--vep_cache` is the
Ensembl data directory containing `homo_sapiens/`. This example uses the pinned
nf-core module (VEP 116.3) and defaults to `--everything --no_escape`, VCF
output, offline mode, no stats. Override `--vep_args='...'` to match your recipe.
Do not assume it matches any particular published cache. Provide the same
indexed FASTA and plugin resources needed in the direct run; stage extra files
via the subworkflow's `extras` input as needed.

```bash
nextflow run "$NF/examples/vep" -profile docker --vcfcache_image vcfcache:split-test \
  --id example --recipe vep116 --input /data/example.vcf.gz \
  --cache /data/sites/cache/vep116 --vep_cache /data/vep \
  --assembly GRCh38 --release 116 --fasta /data/GRCh38.fa \
  --outdir complete -with-trace vep.tsv
```

The example expects an adjacent TBI for a VCF.gz or CSI for BCF (cached path).
Use VCF.gz for direct VEP. Run the same command with `--use_vcfcache false`,
a separate output directory and trace for an uncached control. Compare records
and headers before production. No sample-level reports are generated.

## Reuse the components

- [VCFCACHE_LOOKUP](modules/vcfcache/lookup/main.nf) takes
  `[meta, sample, index, cache]` and returns `[meta, lookup, miss_count]`.
- [VCFCACHE_ROUTE and VCFCACHE_RESTORE](subworkflows/routing/main.nf) wrap
  your own module. Feed `misses` into it, then give restore the `waiting`,
  `bypass` and returned `[meta, VCF/BCF, index or []]` channels. Keep
  `meta.id` and `meta.recipe` unique together. Use filename-safe IDs and distinct
  output prefixes. The join fails on unmatched or duplicate keys.
- If you add `meta.recipe` for one recipe per run, use
  `VCFCACHE_ORIGINAL_META(samples, VCFCACHE_RESTORE.out.vcf)` before
  joining the output with channels keyed on the original metadata.
  This helper takes the original `[meta, sample, index]` channel and requires
  unique sample IDs. See the [single-recipe example](examples/dkfz/README.md).
  Do not drop recipe keys when multiple recipes share an ID.
- [VCFCACHE_MERGE](modules/vcfcache/merge/main.nf) takes
  `[meta, lookup, annotated or []]` and emits `vcf` (meta, VCF.gz, TBI) and
  `stats` (meta, lookup JSON, merge JSON). Set `task.ext.prefix` for naming
  or `task.ext.args` for a caller-reported `--tool-version`. Both modules emit
  versions and use `task.cpus`. Copy the Docker entrypoint override from
  [nextflow.config](nextflow.config). Publish **only merge** in the cached path.
- [VCF_VCFCACHE_VEP](subworkflows/vcf_vcfcache_vep/main.nf) adapts the
  [nf-core module at 12fe9138](https://github.com/nf-core/modules/tree/12fe9138165c76cf76cdb0a6df99518a9dc76a56/modules/nf-core/ensemblvep/vep)
  (vendored source, environment and metadata under its [MIT license](modules/nf-core/ensemblvep/vep/LICENSE)).
  That module takes custom files instead of TBI and emits separate VCF and TBI
  channels. Use one configured VEP recipe per subworkflow invocation.

## Developer checks

```bash
export VCFCACHE_TEST_DATA="$PWD/fixtures"
(cd "$NF" && nf-test test)
mkdir measure
(cd measure && bash "$NF/examples/demo/measure.sh")
bash "$NF/pilot/batch/recovery.sh"
```

Tested with nf-test 0.9.5. The measure script takes an optional `BASELINE`
executable and prints mode, iteration and elapsed nanoseconds. On one local
machine (bcftools 1.22, two threads, temporary filesystem, 100,000 synthetic
records, 90% hits, five interleaved rounds) medians were 1.09 s for standalone
at 82a561a88, 1.00 s for standalone here and 1.46 s for the split CLI. All
outputs matched. These short measurements include process startup, not scheduler
time; the difference between standalone versions is within run-to-run variation.
The split materializes files, verifies checksums and loses streaming overlap.
Measure the actual WGS recipe on target storage before drawing throughput conclusions.

The recovery check uses a fresh temporary directory. It intentionally fails
the external task, resumes it, simulates a lost merge file, then replaces one
sample and checks which tasks rerun. The all-hit sample must remain unchanged.

## Before proposing an nf-core contribution

Keep lookup and merge independent of VEP. Propose the two modules first, then
the VEP subworkflow using the upstream VEP module. The local metadata and
nf-test fixtures are a starting point. Before submission, pin a published
VCFcache environment, port the synthetic data to a public test fixture, and
run the target repository's lint, module and subworkflow tests for each
supported profile. Exclude site settings, patient data and licensed ANNOVAR
assets. No upstream submission is part of this release candidate.
