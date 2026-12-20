# Published caches

!!! abstract "In short"
    Start with [Ensembl VEP](../get-started/quickstart.md) or [fastVEP](../get-started/fastvep.md).
    Each archive includes a blueprint and **one** ready-made recipe. Paths below are relative
    to the download store. For older archives use `vcfcache list caches --local`.

| Genome | Blueprint (gnomAD v4.1 joint) | Annotation | Annotate with `-a` | DOI |
|---|---|---|---|---|
| GRCh38 | AF ≥ 1% (18.9 M sites) | Ensembl VEP 116.3 `--everything --hgvsg` | `gnomad_v4.1_GRCh38_joint_af001/cache/vep116.3_e` | [10.5281/zenodo.24494416](https://doi.org/10.5281/zenodo.24494416) |
| GRCh38 | AF ≥ 1% (18.9 M sites) | fastVEP 0.5.0 core (`--hgvs`) | `gnomad_v4.1_GRCh38_joint_af001/cache/fastvep0.5.0_core` | [10.5281/zenodo.24494082](https://doi.org/10.5281/zenodo.24494082) |
| GRCh38 | AF ≥ 1% | Ensembl VEP 115.2 `--everything` | | [10.5281/zenodo.18190046](https://doi.org/10.5281/zenodo.18190046) |
| GRCh38 | AF ≥ 10% | Ensembl VEP 115.2 `--everything` | | [10.5281/zenodo.18189447](https://doi.org/10.5281/zenodo.18189447) |
| GRCh37 (lifted) | AF ≥ 1% | Ensembl VEP 115.2 `--everything` | | [10.5281/zenodo.18189348](https://doi.org/10.5281/zenodo.18189348) |
| GRCh37 (lifted) | AF ≥ 10% | Ensembl VEP 115.2 `--everything` | | [10.5281/zenodo.18189051](https://doi.org/10.5281/zenodo.18189051) |

For a different recipe, download the gnomAD AF ≥ 1% blueprint alone (no
annotations): [GRCh38](https://doi.org/10.5281/zenodo.18190436) or
[GRCh37, lifted from GRCh38](https://doi.org/10.5281/zenodo.18190442).

## Download locations

!!! warning "Use separate destinations with 0.6.1"
    VEP and fastVEP share a root name. In 0.6.1 a second download can **replace the entire root**,
    including your own recipes. Use a fresh `-o` directory per download as in the quick starts.
    Never keep your only copy of a custom cache in a download directory.

- Default: `$VCFCACHE_DIR/caches/<root>`; the base defaults to `~/.cache/vcfcache`.
- With `-o DIR`: `DIR/<root>` directly, **without** an extra `caches/` level.
- In 0.6.2, a second download can add a new recipe to a shared root only if the
  blueprint BCF is byte-identical. Conflicts stop without replacing the existing root.
  `-f` is for rebuilding a **local** recipe; it does not force a download over existing data.
- Pass the full local `<root>/cache/<name>` directory to `annotate -a`. Review downloaded
  commands before running them. Only use caches from trusted publishers.

## Find and inspect

```bash
vcfcache list caches                         # published caches on Zenodo
vcfcache list caches --genome GRCh38         # filter by genome (or --source gnomad)
vcfcache list caches --local                 # what you have downloaded or built
vcfcache annotate --requirements -a "$CACHE" -y params.yaml  # inspect with local settings
```

## Blueprint contents

The gnomAD blueprints contain every site with allele frequency at or above the threshold in any
gnomAD v4.1 joint population (807,162 samples), on chr1-22, X and Y, without genotypes or INFO
fields; multiallelic sites are split into biallelic records. A typical genome finds about 92% of its
variants in the AF ≥ 1% blueprint.

## Using a cache needs the same annotator

A cache only holds annotations; your installation annotates the misses. Install the annotator version
named in the table (VEP also needs its matching offline cache) and point `params.yaml` to it.
