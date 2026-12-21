# Annotator notes

!!! abstract "In short"
    vcfcache never edits an annotation. If an annotator does not give the same answer for a variant in
    every run, a cached and a direct run can differ in that field, just as two of the annotator's own
    runs can. INFO tags can also be listed in a different order. These are the cases we found in
    Ensembl VEP 116.3, SnpEff 5.4c and fastVEP 0.5.0; check your own recipe with the
    [output comparison guide](../guides/verify-output.md).

## Ensembl VEP: `HGNC_ID`

VEP fills `HGNC_ID` for a few genes depending on how it buffers variants, that is, on which other
variants are processed together with it
([ensembl-vep#1959](https://github.com/Ensembl/ensembl-vep/issues/1959); a fix is proposed in
[#2056](https://github.com/Ensembl/ensembl-vep/pull/2056)). A cached run hands VEP a different set of
variants than a direct run, so for these genes the field can be filled in one and empty in the other.
In the full 40-genome VEP benchmark with the gnomAD ≥1% blueprint, **67–432 records per genome**
differed in this field alone (8,431 of 196,029,605 total; [comparison data](https://github.com/julius-muller/vcfcache/blob/main/benchmarks/data/compare.tsv)).
This is a value difference, not a change of order.

## Ensembl VEP: `CLIN_SIG` order

With `--everything`, when ClinVar has several significance groups for a variant, VEP joins them in a
random order per run (`risk_factor%3Brisk_factor&benign` or `risk_factor&benign%3Brisk_factor`). The
values are the same; compare them as sets.

## SnpEff / SnpSift: INFO tag order

`SnpSift annotate` writes a source's tags in the order of that source's records, while the cached
hits carry the tags in header order. The tags and values are the same; only their order within the
INFO column differs.

## fastVEP: INFO tag order

With several sources, cached and direct fastVEP output can list the INFO tags in a different order.
The tags and values are the same: with the tags sorted, every cached run in our benchmark matched the
direct run.

## SnpSift: preserve non-ASCII text

Use the same UTF-8 locale when building the cache and running the annotator.
In a Nextflow pilot, an older cache contained a question mark in place of
an accented character in a ClinVar trait name. Both cached paths reproduced
the stored text. This is a **value difference**, not an ordering difference:
check the source, correct the build environment and rebuild before use.

## SnpEff: a transcript warning that depends on record order

For one tested case, SnpEff adds `WARNING_TRANSCRIPT_MULTIPLE_STOP_CODONS` to a variant only when a
neighbouring insertion is processed first. The consequence, transcript and HGVS values are unchanged.
If you compare the complete `ANN` field, expect such warning-only differences in rare records.

## How to compare

Compare records field by field. Distinguish changed values from reordered lists and report
any unexplained difference. See
[Check the output](../guides/verify-output.md).
