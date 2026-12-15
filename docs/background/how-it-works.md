# How it works

!!! abstract "In short"
    vcfcache splits your input into one part per core, looks every record up in the cache, sends the
    records it cannot answer exactly to your annotation command, and joins the results back in input
    order. Your file is never rewritten: no splitting, normalising or filtering.

## The steps of `vcfcache annotate`

1. **Split** the sorted, indexed input into shards of equal record count, one per thread
   (`threads` in `params.yaml`; small inputs use fewer shards).
2. **Look up** each shard in the cache. A record is a hit only if the cache has exactly the same
   chromosome, position, reference and alternative allele. Multiallelic records, duplicates and
   anything else the cache cannot answer exactly are misses.
3. **Annotate the misses.** Recipes that read the input once with `bcftools view ${INPUT_BCF}`
   can start while lookup is running. Others read a staged file. The recipe sees each record as it is
   in your file.
4. **Merge** hits and annotated misses back into one file in input order. The shards are joined by
   copying their compressed blocks, avoiding a final recompression pass. Compatible shard indexes
   can be joined instead of indexing the output again.

A run without the cache (`--uncached`) runs only step 3, on every record: that is exactly the direct
annotation.

## What stays the same

- Every record of the input, in the same order, with its ID, QUAL, FILTER, FORMAT and sample columns.
- Every annotation value comes from your annotator: from this run (misses) or from when the cache was
  built (hits).
- The input file and its index are never modified.

A recipe must keep every record it receives; vcfcache stops, before writing the output, if the
number of records changes.

## Building a cache

`cache-build` runs the same recipe once on all blueprint sites and stores the result with the recipe
and the parameters used. The public gnomAD blueprints contain split biallelic records.
For your own sites, use `--normalize` with `blueprint-init` and `blueprint-extend` to split
multiallelic sites. This option affects the blueprint, not your samples.

## Why the cost is lower

A hit avoids repeating consequence prediction and database lookups. The benefit depends on how
expensive those are relative to reading and assembling the output. See
[Performance](performance.md) for what this means per annotator.
