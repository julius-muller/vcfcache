# Check the output

!!! abstract "In short"
    Annotate one sample with and without the cache (`--uncached`) and compare the records. Do this
    for each new recipe and data release, before processing a cohort.

```bash
vcfcache annotate -a "$CACHE" -y params.yaml -i sample.bcf -o cached.bcf   --stats-dir st_cached
vcfcache annotate -a "$CACHE" -y params.yaml -i sample.bcf -o direct.bcf   --stats-dir st_direct --uncached

# Bash: a failed read must not look like a matching checksum.
set -o pipefail
bcftools view -H cached.bcf | md5sum
bcftools view -H direct.bcf | md5sum
```

Check that both commands succeed. Matching hashes indicate identical rendered records,
**not** identical headers. Also check sample names and the definitions of new INFO tags
(`bcftools view -h`). Compare to your usual standalone command when adapting a pipeline:
`--uncached` runs the stored recipe with the supplied parameters on all records. For tuned
fastVEP benchmarking use the standard 65 kb sources for the direct run.

## If they differ

Find the records and fields that differ:

```bash
diff <(bcftools view -H cached.bcf) <(bcftools view -H direct.bcf) | head
```

Some annotators do not give the same answer for a variant every time, for reasons inside the
annotator: Ensembl VEP's `HGNC_ID` depends on how it buffers variants, its `CLIN_SIG` lists ClinVar
groups in a random order, and SnpSift orders INFO tags by its source records. The same differences
appear between two direct runs with different inputs or settings. With several fastVEP sources,
cached and direct output can also list the same INFO tags in a different order.
[Annotator notes](../background/annotator-notes.md) lists what we found and how to compare such
fields.

## Compare run statistics

```bash
vcfcache compare st_cached/sample_vcstats st_direct/sample_vcstats
```

`vcfcache compare` reports both runs' timings, variant counts and settings side by side. Run both with
`--statistics full` for first/last record hashes. Add `--md5-all` for all records.
These extra scans are unnecessary when using the external checksums above.
