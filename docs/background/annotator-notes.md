# Annotator notes

!!! abstract "In short"
    vcfcache never edits an annotation. If an annotator does not give the same answer for a variant in
    every run, a cached and a direct run can differ in that field, just as two of the annotator's own
    runs can. These are the cases we found in Ensembl VEP 116.3 and SnpEff 5.4c; everything else was
    identical in every one of our cached runs.

## Ensembl VEP: `HGNC_ID`

VEP fills `HGNC_ID` for a few genes depending on how it buffers variants, that is, on which other
variants are processed together with it
([ensembl-vep#1959](https://github.com/Ensembl/ensembl-vep/issues/1959); a fix is proposed in
[#2056](https://github.com/Ensembl/ensembl-vep/pull/2056)). A cached run hands VEP a different set of
variants than a direct run, so for these genes the field can be filled in one and empty in the other.
In our 40 genomes this concerned 164-277 of 4.6-6.2 M records per genome (genes such as GYPA, GYPB,
FGF7P3, GUSBP5 and PRAMENP), and only that field.

## Ensembl VEP: `CLIN_SIG` order

With `--everything`, when ClinVar has several significance groups for a variant, VEP joins them in a
random order per run (`risk_factor%3Brisk_factor&benign` or `risk_factor&benign%3Brisk_factor`). The
values are the same; compare them as sets.

## SnpEff / SnpSift: INFO tag order

`SnpSift annotate` writes a source's tags in the order of that source's records, while the cached
hits carry the tags in header order. The tags and values are the same; only their order within the
INFO column differs.

## SnpEff: a transcript warning that depends on record order

For one tested case, SnpEff adds `WARNING_TRANSCRIPT_MULTIPLE_STOP_CODONS` to a variant only when a
neighbouring insertion is processed first. The consequence, transcript and HGVS values are unchanged.
If you compare the complete `ANN` field, expect such warning-only differences in rare records.

## How to compare

Compare records field by field and treat the fields above as lists or sets; see
[Check the output](../guides/verify-output.md).
