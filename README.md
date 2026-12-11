[![Docs](https://img.shields.io/badge/docs-julius--muller.github.io%2Fvcfcache-blue)](https://julius-muller.github.io/vcfcache/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.17943997.svg)](https://doi.org/10.5281/zenodo.17943997)
[![CI](https://github.com/julius-muller/vcfcache/actions/workflows/ci.yml/badge.svg)](https://github.com/julius-muller/vcfcache/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/vcfcache)](https://pypi.org/project/vcfcache/)
[![License](https://img.shields.io/github/license/julius-muller/vcfcache)](https://github.com/julius-muller/vcfcache/blob/main/LICENSE)
[![codecov](https://codecov.io/github/julius-muller/vcfcache/graph/badge.svg?token=ELV3PZ6PNL)](https://codecov.io/github/julius-muller/vcfcache)

# VCFcache: annotate once, reuse everywhere

Most variants in a sample are common and have been annotated many times before. VCFcache keeps
their annotations in a cache and runs your annotator only on the rest. The output is the same as
running the annotator on the whole file.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/julius-muller/vcfcache/main/docs/vcfcache_speedup_dark.png">
  <img alt="Annotation time per sample without and with vcfcache, for Ensembl VEP, SnpEff, vep-rs and fastVEP on a gene panel, an exome and a whole genome. Whole genome: Ensembl VEP 4 h to 19 min (12x), SnpEff 1.7 h to 13 min (8x), vep-rs 47 to 6.8 min (6.9x), fastVEP 12 to 3.2 min (3.6x)." src="https://raw.githubusercontent.com/julius-muller/vcfcache/main/docs/vcfcache_speedup.png">
</picture>

- **Same output as direct annotation**: every record, in input order, with samples and genotypes.
  Checked on 40 genomes for all four annotators above ([benchmarks](https://github.com/julius-muller/vcfcache/blob/main/benchmarks/README.md)).
- **Any annotator**: VEP, SnpEff, fastVEP, vep-rs or your own pipeline, as long as it runs as a
  shell command.
- **Ready-made caches**: gnomAD-based caches for Ensembl VEP and fastVEP on Zenodo, or build your own
  from a blueprint or your cohort.

## How it works

1. A **blueprint** is a set of variant sites, for example the 18.9 M sites with AF ≥ 1% in gnomAD.
2. A **cache** is that blueprint, annotated once with your annotation command.
3. **`vcfcache annotate`** takes the annotations of your sample's variants from the cache, runs your
   command on the variants that are not in it, and merges both.

## Install

```bash
uv pip install vcfcache                      # Python >= 3.11; needs bcftools >= 1.20 on PATH
docker pull ghcr.io/julius-muller/vcfcache   # includes bcftools
apptainer exec docker://ghcr.io/julius-muller/vcfcache vcfcache --help
```

## Quick start: Ensembl VEP 116.3 with the public cache

You need VEP 116.3 and its GRCh38 cache installed; vcfcache provides the rest.

```bash
# 1. Download the cache (4.8 GB; to ~/.cache/vcfcache, or set VCFCACHE_DIR)
vcfcache cache-build --doi 10.5281/zenodo.24494416
CACHE=~/.cache/vcfcache/caches/gnomad_v4.1_GRCh38_joint_af001/cache/vep116.3_e

# 2. See which settings the cache's VEP command needs, and check your VEP version
vcfcache annotate --requirements -a $CACHE

# 3. Annotate (input: sorted and indexed VCF/BCF)
vcfcache annotate -a $CACHE -y params.yaml -i sample.bcf -o sample_annotated.bcf
```

`params.yaml` holds the paths of your installation, for example:

```yaml
genome_build: "GRCh38"
annotation_tool_cmd: "vep"           # or a docker/apptainer call
tool_version_command: "vep | awk '/ensembl-vep/ {print $NF}'"   # prints the VEP version
bcftools_cmd: "bcftools"
vep_cache: "/data/vep/cache"
vep_forks: 8
vep_buffer: 5000
threads: 8
temp_dir: "/tmp"
optional_checks: {}
```

## Published caches

Each cache includes its blueprint. Download with `vcfcache cache-build --doi <DOI>`.

| Genome | Blueprint (gnomAD v4.1 joint) | Annotation | DOI |
|---|---|---|---|
| GRCh38 | AF ≥ 1% (18.9 M sites) | Ensembl VEP 116.3 `--everything --hgvsg` | [10.5281/zenodo.24494416](https://doi.org/10.5281/zenodo.24494416) |
| GRCh38 | AF ≥ 1% (18.9 M sites) | fastVEP 0.5.0 core (`--hgvs`) | [10.5281/zenodo.24494082](https://doi.org/10.5281/zenodo.24494082) |
| GRCh38 | AF ≥ 1% | Ensembl VEP 115.2 `--everything` | [10.5281/zenodo.18190046](https://doi.org/10.5281/zenodo.18190046) |
| GRCh38 | AF ≥ 10% | Ensembl VEP 115.2 `--everything` | [10.5281/zenodo.18189447](https://doi.org/10.5281/zenodo.18189447) |
| GRCh37 (lifted) | AF ≥ 1% | Ensembl VEP 115.2 `--everything` | [10.5281/zenodo.18189348](https://doi.org/10.5281/zenodo.18189348) |
| GRCh37 (lifted) | AF ≥ 10% | Ensembl VEP 115.2 `--everything` | [10.5281/zenodo.18189051](https://doi.org/10.5281/zenodo.18189051) |

## Your own pipeline

Put your annotation command into an `annotation.yaml`. vcfcache passes the variants to annotate as
`${INPUT_BCF}` and expects the result in `${OUTPUT_BCF}`; machine-specific paths come from
`params.yaml` as `${params.*}`:

```yaml
genome_build: "GRCh38"
annotation_cmd: |
  ${params.bcftools_cmd} view ${INPUT_BCF} | \
  ${params.annotation_tool_cmd} --offline --cache --dir_cache ${params.vep_cache} \
    --format vcf --vcf --everything -i stdin -o stdout | \
  ${params.bcftools_cmd} view -Ob -W -o ${OUTPUT_BCF}
must_contain_info_tag: CSQ          # the INFO tag your annotator writes
required_tool_version: "116.3"
```

Then annotate a blueprint once and use the cache for every sample:

```bash
# Blueprint: the gnomAD AF ≥ 1% sites inside the downloaded public cache ...
ROOT=~/.cache/vcfcache/caches/gnomad_v4.1_GRCh38_joint_af001
# ... or your own sites (genotypes and INFO are dropped, multiallelic sites split)
vcfcache blueprint-init -i cohort_sites.bcf -o my_root -y params.yaml && ROOT=my_root
vcfcache blueprint-extend -d $ROOT -i more_samples.bcf      # optional: add more variants

vcfcache cache-build -d $ROOT -a annotation.yaml -y params.yaml -n my_vep
vcfcache annotate -a $ROOT/cache/my_vep -i sample.bcf -o sample_annotated.bcf
```

The recipe must keep every record it is given. A cache is valid only for the exact command and tool
version it was built with. Adding a few genomes of your own cohort to the gnomAD sites catches more
of your samples' variants than gnomAD alone.

Recipes for SnpEff, fastVEP and vep-rs, and every option:
[Use your own pipeline](https://julius-muller.github.io/vcfcache/guides/own-pipeline/).

## Good to know

- **Your annotations, unchanged.** vcfcache never edits an annotation: every value in the output was
  written by your annotator, either in this run or when the cache was built. If an annotator does
  not give the same answer for a variant every time, that shows up here as it would between two of
  its own runs. Ensembl VEP, for example, fills `HGNC_ID` for a few genes depending on how it
  buffers variants ([ensembl-vep#1959](https://github.com/Ensembl/ensembl-vep/issues/1959)).
- **What decides the gain:** how many of your variants are in the cache and how long your annotator
  takes per variant. With the gnomAD AF ≥ 1% cache, about 92% of a typical genome's variants are
  hits; adding your own cohort raises that. Slow, rich pipelines gain most; small gene panels gain
  little, because there the annotator's start-up dominates.
- **One cache, one recipe.** A cache holds the output of one exact command and tool version.
  `vcfcache annotate --requirements -a <cache>` shows that command and checks your installed version.
- **Input:** VCF, VCF.gz or BCF, sorted and indexed (`bcftools index`).
- **Output:** BCF with fast compression (level 1); `--output-compression-level 6` gives smaller files.

## Documentation

- **[Documentation site](https://julius-muller.github.io/vcfcache/)**: quick start, recipes for
  VEP, SnpEff, fastVEP and vep-rs, all commands and options, containers and clusters, sharing caches,
  troubleshooting. For AI agents: [llms.txt](https://julius-muller.github.io/vcfcache/llms.txt).
- [Benchmarks](https://github.com/julius-muller/vcfcache/blob/main/benchmarks/README.md): data, tables
  and figures behind the figure above, and how to reproduce them.
- [Changelog](https://github.com/julius-muller/vcfcache/blob/main/CHANGELOG.md) ·
  [Citation](https://github.com/julius-muller/vcfcache/blob/main/CITATION.cff) ·
  [Issues](https://github.com/julius-muller/vcfcache/issues) · Licence: GPL-3.0
