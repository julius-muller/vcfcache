# Published caches

!!! abstract "In short"
    Download a cache with `vcfcache cache-build --doi <DOI>`. It lands in
    `~/.cache/vcfcache/caches/<root>/` (or under `VCFCACHE_DIR`); pass `<root>/cache/<name>` to
    `vcfcache annotate -a`. Every archive contains its blueprint.

| Genome | Blueprint (gnomAD v4.1 joint) | Annotation | Annotate with `-a` | DOI |
|---|---|---|---|---|
| GRCh38 | AF ≥ 1% (18.9 M sites) | Ensembl VEP 116.3 `--everything --hgvsg` | `gnomad_v4.1_GRCh38_joint_af001/cache/vep116.3_e` | [10.5281/zenodo.24494416](https://doi.org/10.5281/zenodo.24494416) |
| GRCh38 | AF ≥ 1% (18.9 M sites) | fastVEP 0.5.0 core (`--hgvs`) | see `vcfcache list caches --local` | [10.5281/zenodo.24494082](https://doi.org/10.5281/zenodo.24494082) |
| GRCh38 | AF ≥ 1% | Ensembl VEP 115.2 `--everything` | | [10.5281/zenodo.18190046](https://doi.org/10.5281/zenodo.18190046) |
| GRCh38 | AF ≥ 10% | Ensembl VEP 115.2 `--everything` | | [10.5281/zenodo.18189447](https://doi.org/10.5281/zenodo.18189447) |
| GRCh37 (lifted) | AF ≥ 1% | Ensembl VEP 115.2 `--everything` | | [10.5281/zenodo.18189348](https://doi.org/10.5281/zenodo.18189348) |
| GRCh37 (lifted) | AF ≥ 10% | Ensembl VEP 115.2 `--everything` | | [10.5281/zenodo.18189051](https://doi.org/10.5281/zenodo.18189051) |

The gnomAD AF ≥ 1% blueprint alone (no annotation) is
[10.5281/zenodo.18190436](https://doi.org/10.5281/zenodo.18190436).

## Find and inspect

```bash
vcfcache list caches                         # published caches on Zenodo
vcfcache list caches --genome GRCh38         # filter by genome (or --source gnomad)
vcfcache list caches --local                 # what you have downloaded or built
vcfcache annotate --requirements -a <cache>  # recipe, parameters and tool check of one cache
```

## Blueprint contents

The gnomAD blueprints contain every site with allele frequency at or above the threshold in any
gnomAD v4.1 joint population (807,162 samples), on chr1-22, X and Y, without genotypes or INFO
fields; multiallelic sites are split into biallelic records. A typical genome finds about 92% of its
variants in the AF ≥ 1% blueprint.

## Using a cache needs the same annotator

A cache only holds annotations; your installation annotates the misses. Install the annotator version
named in the table (VEP also needs its matching offline cache) and point `params.yaml` to it.
