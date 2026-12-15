# Limitations

!!! abstract "In short"
    vcfcache needs sorted, indexed input with the cache's contig names and genome build. It reuses
    only exact biallelic matches, so differently represented variants are annotated by your recipe
    instead. Your recipe must keep every record.

- **[Sorted and indexed input](../guides/compatibility.md#prepare-input).** Use BCF or BGZF-compressed VCF, not stdin.
- **Allele-specific annotations only.** Results must not depend on genotype, other samples or other
  records. Pin the data releases as well as the recipe. Check [known differences](annotator-notes.md).
- **Same genome build and contig names as the cache.** No liftover or renaming (`chr1` vs `1`);
  vcfcache stops if input and cache share no contig.
- **Exact matches only.** A hit needs the same chromosome, position, REF and ALT. Multiallelic records,
  differently normalised indels and duplicate records are annotated by the recipe. This costs hits,
  not correctness; normalise and split your input upstream (split with `bcftools norm -m-`; left-align with `-f reference.fa`) if you want more
  hits.
- **Recipes must keep every record.** Filters, splitting or merging inside the recipe make vcfcache
  stop before it writes the output.
- **One cache per recipe.** A cache is valid only for the command and tool version it was built with.
  Changing a flag or a source means building a new cache.
- **Annotations only in INFO.** vcfcache transfers INFO fields from the cache; a recipe that changes
  other columns (ID, QUAL, FILTER, FORMAT) cannot be cached.
- **Output compression.** Cached output uses BGZF level 1 by default, so files are larger than at the
  default level 6 (`--output-compression-level`).
