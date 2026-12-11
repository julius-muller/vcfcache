# Check the output

!!! abstract "In short"
    Annotate one sample with and without the cache (`--uncached`) and compare the records. With a
    deterministic annotator they are identical. Do this once per new cache or recipe.

```bash
vcfcache annotate -a $CACHE -y params.yaml -i sample.bcf -o cached.bcf   --stats-dir st_cached
vcfcache annotate -a $CACHE -y params.yaml -i sample.bcf -o direct.bcf   --stats-dir st_direct --uncached

bcftools view -H cached.bcf | md5sum
bcftools view -H direct.bcf | md5sum
```

`--uncached` runs the cache's own recipe on every record, so it is exactly the direct run. The two
checksums agree when the annotator gives the same answer for a variant in every run.

## If they differ

Find the records and fields that differ:

```bash
diff <(bcftools view -H cached.bcf) <(bcftools view -H direct.bcf) | head
```

Some annotators do not give the same answer for a variant every time, for reasons inside the
annotator: Ensembl VEP's `HGNC_ID` depends on how it buffers variants, its `CLIN_SIG` lists ClinVar
groups in a random order, and SnpSift orders INFO tags by its source records. The same differences
appear between two direct runs with different inputs or settings.
[Annotator notes](../background/annotator-notes.md) lists what we found and how to compare such
fields.

## Compare run statistics

```bash
vcfcache compare st_cached/sample_vcstats st_direct/sample_vcstats
```

`vcfcache compare` reports both runs' timings, variant counts and settings side by side. Run both with
`--statistics full` to compare output hashes as well.
