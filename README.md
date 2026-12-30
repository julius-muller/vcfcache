[![Docs](https://img.shields.io/badge/docs-julius--muller.github.io%2Fvcfcache-blue)](https://julius-muller.github.io/vcfcache/)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.17943997.svg)](https://doi.org/10.5281/zenodo.17943997)
[![CI](https://github.com/julius-muller/vcfcache/actions/workflows/ci.yml/badge.svg)](https://github.com/julius-muller/vcfcache/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/vcfcache)](https://pypi.org/project/vcfcache/)
[![License](https://img.shields.io/github/license/julius-muller/vcfcache)](https://github.com/julius-muller/vcfcache/blob/main/LICENSE)
[![codecov](https://codecov.io/github/julius-muller/vcfcache/graph/badge.svg?token=ELV3PZ6PNL)](https://codecov.io/github/julius-muller/vcfcache)

# VCFcache: annotate once, reuse everywhere

**VCFcache reuses annotations for variants you’ve seen before.** Your annotator runs only
on the remaining variants. In our 40-genome benchmark, this cut median annotation time
from **4 hours to 19 minutes** with Ensembl VEP and from **47 to 6.8 minutes** with vep-rs.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/julius-muller/vcfcache/main/docs/vcfcache_speedup_dark.png">
  <img alt="Annotation time per sample without and with vcfcache, for Ensembl VEP, SnpEff, vep-rs and fastVEP on a gene panel, an exome and a whole genome. Whole genome: Ensembl VEP 4 h to 19 min (12x), SnpEff 1.7 h to 13 min (8x), vep-rs 47 to 6.8 min (6.9x), fastVEP 12 to 3.2 min (3.6x)." src="https://raw.githubusercontent.com/julius-muller/vcfcache/main/docs/vcfcache_speedup.png">
</picture>

[Benchmark](https://julius-muller.github.io/vcfcache/background/performance/): 8–11 annotation sources, 16 cores,
gnomAD ≥1% blueprint. These are **custom pipelines**, not the downloadable default recipes.

## Install and try it

| Choose | Best for | What you need |
|---|---|---|
| [PyPI](https://julius-muller.github.io/vcfcache/get-started/install/#pypi) | Existing annotation environment | Python ≥3.11 and bcftools ≥1.20 |
| [Docker](https://julius-muller.github.io/vcfcache/guides/containers-hpc/#docker) | Trying it without installing dependencies | Docker |
| [Apptainer](https://julius-muller.github.io/vcfcache/get-started/install/#apptainer) | HPC and Slurm | Apptainer |
| [Git](https://julius-muller.github.io/vcfcache/get-started/install/#git) | Local changes and development | Git and the PyPI prerequisites |

**Docker** — Python, bcftools, bgzip and tabix are included:

```bash
docker run --rm ghcr.io/julius-muller/vcfcache:0.7.0 demo
```

**PyPI** — in a virtual environment, with bgzip and tabix on your PATH for the demo:

```bash
pip install vcfcache
vcfcache demo
```

Both demos compare cached and direct output on bundled data. No annotator or database
download needed. [Hands-on tutorial](https://julius-muller.github.io/vcfcache/get-started/tutorial/) ·
[Docker with local files](https://julius-muller.github.io/vcfcache/guides/containers-hpc/#docker)

## Annotate your samples

Choose a cache that matches your genome build, annotator, version and data sources.
You still need your annotator for cache misses.

**Using Nextflow?** Keep your existing annotator container and wrap it with
`vcfcache lookup` and `vcfcache merge`. [Tutorial and DSL2 modules](https://github.com/julius-muller/vcfcache/tree/v0.7.0/integrations/nextflow).

- **[Ensembl VEP 116.3](https://julius-muller.github.io/vcfcache/get-started/quickstart/)** — GRCh38, `--everything --hgvsg`.
- **[fastVEP 0.5.0](https://julius-muller.github.io/vcfcache/get-started/fastvep/)** — GRCh38, core consequences and HGVS.
- **[Your pipeline](https://julius-muller.github.io/vcfcache/guides/own-pipeline/)** — build once from a public list of
  sites (a *blueprint*) or [your cohort](https://julius-muller.github.io/vcfcache/guides/cohort-cache/).

Each guide sets `CACHE` to a local recipe directory and shows how to write `params.yaml`.
For a sorted, indexed BCF or BGZF-compressed VCF:

```bash
vcfcache annotate -a "$CACHE" -y params.yaml -i sample.bcf -o annotated.bcf
```

VCFcache keeps every input record in order, including genotypes. Reuse applies to INFO
annotations that depend only on the allele and fixed recipe. [Check your output](https://julius-muller.github.io/vcfcache/guides/verify-output/)
once per recipe; some annotators have [known differences](https://julius-muller.github.io/vcfcache/background/annotator-notes/).

## Resources

[Documentation](https://julius-muller.github.io/vcfcache/) · [Published caches](https://julius-muller.github.io/vcfcache/reference/caches/) ·
[Benchmarks](https://github.com/julius-muller/vcfcache/tree/main/benchmarks) ·
[VEP validation kit](https://github.com/julius-muller/vcfcache/tree/main/validation/vep-grch37) ·
[Changelog](https://julius-muller.github.io/vcfcache/changelog/) · [Citation](https://github.com/julius-muller/vcfcache/blob/main/CITATION.cff) ·
[Issues](https://github.com/julius-muller/vcfcache/issues) · GPL-3.0
