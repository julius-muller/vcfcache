# Choose an installation

**Just trying VCFcache?** Use Docker. **Already run an annotator on this machine?**
Install from PyPI in that environment. Choose one option below. Each ends with
`demo`, a complete check using bundled data. Look for
`SUCCESS: Cached and uncached outputs are identical!`.

| Method | Use it for | Included | Install separately |
|---|---|---|---|
| [Docker](#docker) | A ready-to-run Linux image | Python, VCFcache, bcftools, bgzip, tabix | Docker |
| [PyPI](#pypi) | Your existing shell or workflow | VCFcache and Python dependencies | Python ≥3.11 and [command-line tools](#command-line-tools) |
| [Apptainer](#apptainer) | Clusters without Docker | The same image as Docker | Apptainer |
| [Git](#git) | Editing or testing source code | Editable checkout with test tools | Git, Python ≥3.11 and [command-line tools](#command-line-tools) |

None of these includes VEP, fastVEP or their databases. For standalone annotation the
recipe command must be runnable **where VCFcache runs**. A public cache supplies
annotations, not the software for cache misses.

**Already using Nextflow?** [Try the split workflow](../guides/nextflow.md).
The CLI and image include lookup and merge. Get the DSL2 modules from the matching
Git checkout; Nextflow is not installed with the Python package.

!!! note "Testing the 0.7 release candidate?"
    Until the release is published, use the [feature checkout](https://github.com/julius-muller/vcfcache/tree/feature/nextflow-split-annotation/integrations/nextflow)
    and build the image locally. The package, image and tag commands below target the final release.

## Docker

```bash
docker run --rm ghcr.io/julius-muller/vcfcache:0.7.0 demo
```

Docker pulls the [image](https://github.com/julius-muller/vcfcache/pkgs/container/vcfcache)
on first use. Its entry point is `vcfcache`: pass `demo`, `--help` or `annotate` directly.
Use the versioned tag for repeatable workflows; `latest` follows stable releases.
Next: [run on mounted files and keep the output](../guides/containers-hpc.md#docker).

## PyPI

In a Linux shell with the [command-line tools](#command-line-tools) installed:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install vcfcache==0.7.0
vcfcache --version
vcfcache demo
```

Alternatively use `uv pip install vcfcache==0.7.0` inside the environment.
For optional Parquet export, install `'vcfcache[parquet]==0.7.0'`.
[View on PyPI](https://pypi.org/project/vcfcache/).

## Apptainer

```bash
apptainer pull vcfcache-0.7.0.sif docker://ghcr.io/julius-muller/vcfcache:0.7.0
apptainer exec vcfcache-0.7.0.sif vcfcache demo
```

Pull once on a node with network access. Reuse the SIF on workers.
[Mount data and submit a Slurm job](../guides/containers-hpc.md#apptainer-singularity).

## Git

For a reproducible checkout, use the release tag. Omit `--branch v0.7.0` to develop on main.

```bash
git clone --branch v0.7.0 https://github.com/julius-muller/vcfcache.git
cd vcfcache
python -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[dev]"
vcfcache demo
python -m pytest -q
```

To build the image from this checkout instead of installing Python packages on the host:

```bash
docker build --target final -f docker/Dockerfile.vcfcache -t vcfcache:local .
docker run --rm vcfcache:local demo
```

## Command-line tools

PyPI and Git users need **bcftools ≥1.20**. The demo also uses **bgzip** and **tabix**
from HTSlib. Install with your package manager or conda
(`conda install -c conda-forge -c bioconda 'bcftools>=1.20' htslib`).
On Debian/Ubuntu the `tabix` package supplies both HTSlib commands.

```bash
bcftools --version
command -v bgzip tabix
```

Next: [five-minute tutorial](tutorial.md), [Ensembl VEP](quickstart.md) or [fastVEP](fastvep.md).

## Use a different bcftools

vcfcache looks for bcftools in this order: the `VCFCACHE_BCFTOOLS` environment variable, then your
`PATH`. If the system bcftools is older than 1.20:

```bash
export VCFCACHE_BCFTOOLS=/opt/bcftools-1.22/bin/bcftools
```

The bcftools used inside your annotation command is set separately, as `bcftools_cmd` in
[`params.yaml`](../reference/configuration.md#paramsyaml).
