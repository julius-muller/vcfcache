# Use your own pipeline

!!! abstract "In short"
    Put the annotation command you already run into an `annotation.yaml`: read `${INPUT_BCF}`, write
    `${OUTPUT_BCF}`, and take machine-specific paths from `${params.*}`. Annotate a blueprint once
    with `cache-build`, then use the cache for every sample.

## 1. From your command to a recipe

Start from the command you run today, for example:

```bash
vep --offline --cache --dir_cache /data/vep/cache --assembly GRCh38 --everything \
    --vcf -i sample.vcf.gz -o sample_annotated.vcf
```

Turn it into a pipe from BCF to BCF, and replace what differs between machines by parameters:

```yaml title="annotation.yaml"
genome_build: "GRCh38"
annotation_cmd: |
  ${params.bcftools_cmd} view ${INPUT_BCF} | \
  ${params.annotation_tool_cmd} --offline --cache --dir_cache ${params.vep_cache} \
    --assembly GRCh38 --everything --format vcf --vcf -i stdin -o stdout \
    --stats_file ${AUXILIARY_DIR}/vep_stats.html | \
  ${params.bcftools_cmd} view -Ob -W -o ${OUTPUT_BCF}
must_contain_info_tag: CSQ          # the INFO tag your annotator adds
required_tool_version: "116.3"
```

```yaml title="params.yaml"
genome_build: "GRCh38"
annotation_tool_cmd: "vep"
tool_version_command: "vep | awk '/ensembl-vep/ {print $NF}'"   # optional
bcftools_cmd: "bcftools"
vep_cache: "/data/vep/cache"
threads: 8
temp_dir: "/tmp"
```

Before building, [check compatibility](compatibility.md). Cache only allele-specific INFO
annotations, independent of sample, genotype and neighbouring records.

- **Keep every record.** The command may add INFO fields but must not drop, split, merge or reorder
  records; vcfcache stops if the record count changes.
- **Put annotation logic in `annotation.yaml`** (flags, plugins, sources) and only machine details in
  `params.yaml` (paths, threads, wrappers). The recipe is frozen into the cache; parameters can be
  changed on every run with `-y`.
- **Extra outputs** (reports, warnings, stderr) survive only if written to `${AUXILIARY_DIR}`.

## 2. Recipes for common annotators

These are **recipe fragments**. Add `genome_build: "GRCh38"` to each `annotation.yaml`,
set all referenced parameters and adapt the version command to your tool. Do not reuse
the VEP version command for another annotator.

=== "Ensembl VEP"

    ```yaml
    annotation_cmd: |
      ${params.bcftools_cmd} view ${INPUT_BCF} | \
      ${params.annotation_tool_cmd} --offline --cache --dir_cache ${params.vep_cache} \
        --fork ${params.vep_forks} --buffer_size ${params.vep_buffer} \
        --format vcf --vcf --force_overwrite -i stdin -o stdout -a ${params.genome_build} \
        --everything --hgvsg \
        --stats_file ${AUXILIARY_DIR}/vep_stats.html 2> ${AUXILIARY_DIR}/vep_stderr.txt | \
      ${params.bcftools_cmd} view -Ob -W --threads ${params.threads} -o ${OUTPUT_BCF}
    must_contain_info_tag: CSQ
    required_tool_version: "116.3"
    ```

    This follows the settings of the [public VEP 116.3 cache](../reference/caches.md). Sources go in as
    `--custom` or `--plugin` options inside the command.

=== "SnpEff / SnpSift"

    ```yaml
    annotation_cmd: |
      ${params.bcftools_cmd} view ${INPUT_BCF} | \
      java -Xmx6g -jar ${params.snpeff_jar} -noLog -noStats -nodownload ${params.snpeff_db} - | \
      java -Xmx2g -jar ${params.snpsift_jar} annotate -noLog -noId ${params.clinvar_vcf} - | \
      ${params.bcftools_cmd} view -Ob -W -o ${OUTPUT_BCF}
    must_contain_info_tag: ANN
    required_tool_version: "5.4c"
    ```

    Add one `SnpSift annotate` stage per source. SnpSift writes a source's INFO tags in the order of
    the source records, so cached and direct output can list the same tags in a different order
    ([annotator notes](../background/annotator-notes.md)).

=== "fastVEP"

    ```yaml
    annotation_cmd: |
      ${params.bcftools_cmd} view ${INPUT_BCF} -Ov | \
      env RAYON_NUM_THREADS=${params.rayon_threads} ${params.annotation_tool_cmd} annotate \
        --input - --output - --output-format vcf \
        --transcript-cache ${params.transcript_cache} --fasta ${params.fasta} \
        --hgvs --no-progress --sa-dir ${params.sa_dir} \
        2> ${AUXILIARY_DIR}/fastvep_stderr.txt | \
      ${params.bcftools_cmd} view -Ob -W --threads ${params.threads} -o ${OUTPUT_BCF}
    must_contain_info_tag: CSQ
    required_tool_version: "0.5.0"
    ```

    The complete recipe is in
    [`vcfcache/recipes/grch38_fastvep0.5`](https://github.com/julius-muller/vcfcache/tree/main/vcfcache/recipes/grch38_fastvep0.5).

    ??? tip "Genomes and exomes: a second copy of the sources in 1 kb blocks"
        fastVEP reads each source in blocks (65 kb by default). The few cache misses of a genome are
        spread over all chromosomes and still open nearly every block. Build the cache from the
        65 kb sources, keep a second copy built with `fastvep sa-build --chunk-bits 10` (1 kb blocks),
        and annotate genomes and exomes with a `params.yaml` whose `sa_dir` points to it. The output
        is identical; the genome speed-up rises from about 2.0x to 3.6x. For gene panels and single
        chromosomes keep the 65 kb sources: loading the larger 1 kb index adds about 10 s per run.

=== "vep-rs"

    ```yaml
    annotation_cmd: |
      ${params.bcftools_cmd} view ${INPUT_BCF} -Ov | \
      ${params.annotation_tool_cmd} --assembly GRCh38 --json_cache ${params.transcript_cache} \
        --fork ${params.threads} --vcf --no_stats --format vcf \
        --input_file STDIN --output_file STDOUT --hgvs --fasta ${params.fasta} | \
      ${params.bcftools_cmd} view -Ob -W --threads ${params.threads} -o ${OUTPUT_BCF}
    must_contain_info_tag: CSQ
    required_tool_version: "0.5.0"
    ```

    Sources are added as `--plugin` options (dbNSFP-style tables, SpliceAI, REVEL, AlphaMissense).

=== "Anything else"

    Use a command that reads from `${INPUT_BCF}`, preserves every record and adds INFO values. End the pipeline with
    `${params.bcftools_cmd} view -Ob -W -o ${OUTPUT_BCF}`. Name the primary tag in
    `must_contain_info_tag`.

## 3. Build the cache

Using **b37 or hs37d5** with unprefixed contigs? [Prepare the lifted GRCh37
blueprint](../reference/caches.md#grch37-on-b37-or-hs37d5) before running `cache-build`.

Choose a blueprint, then annotate it once:

```bash
ROOT=my_root
vcfcache blueprint-init -i sites.bcf -o "$ROOT" -y params.yaml
```

Alternatively, set `ROOT` to an existing blueprint root (the directory containing
`blueprint/` and `cache/`), or download the [public blueprint](../reference/caches.md)
into an unused directory instead of creating one:

```bash
vcfcache blueprint-init --doi 10.5281/zenodo.18190436 -o new_blueprints
```

Set `ROOT` to the extracted path printed by that command. Then, for either method:

```bash

vcfcache cache-build -d "$ROOT" -n my_vep -a annotation.yaml -y params.yaml
vcfcache annotate -a "$ROOT/cache/my_vep" -y params.yaml -i sample.bcf -o sample_annotated.bcf
```

`cache-build` runs your command on every blueprint site, so [measure the build cost](compatibility.md#storage-and-payback) for your recipe. Run it once per recipe; then
[check the output](verify-output.md) on one sample.

??? note "Details: what cache-build stores"
    `<root>/cache/<name>/` gets the annotated sites (`vcfcache_annotated.bcf`), a copy of
    `annotation.yaml`, the parameters used (`params.snapshot.yaml`) and the annotator's reports in
    `auxiliary/`. `-f` replaces an existing cache of the same name. Field-by-field reference:
    [configuration files](../reference/configuration.md).
