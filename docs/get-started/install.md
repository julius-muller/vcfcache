# Install

!!! abstract "In short"
    `uv pip install vcfcache` (or `pip install vcfcache`) with Python ≥ 3.11 and `bcftools` ≥ 1.20 on
    your `PATH`. The Docker image includes bcftools. Check with `vcfcache demo`.

=== "pip / uv"

    ```bash
    uv pip install vcfcache        # or: pip install vcfcache
    vcfcache --help
    ```

    vcfcache calls `bcftools` (version 1.20 or newer) for all file work. Install it from your package
    manager, conda (`conda install -c bioconda bcftools`) or [htslib.org](https://www.htslib.org/).

=== "Docker"

    ```bash
    docker pull ghcr.io/julius-muller/vcfcache:latest
    docker run --rm ghcr.io/julius-muller/vcfcache:latest --help
    ```

    The image contains vcfcache and bcftools, not an annotator. See
    [Containers and clusters](../guides/containers-hpc.md) for running your annotator alongside it.

=== "Apptainer"

    ```bash
    apptainer exec docker://ghcr.io/julius-muller/vcfcache:latest vcfcache --help
    ```

=== "From source"

    ```bash
    git clone https://github.com/julius-muller/vcfcache.git
    cd vcfcache
    uv venv .venv && source .venv/bin/activate
    uv pip install -e ".[dev]"
    python -m pytest tests -q
    ```

## Check the installation

```bash
vcfcache demo
```

The demo builds a blueprint and a cache from bundled data, annotates a sample with and without the
cache and checks that both outputs agree. It needs only bcftools and takes a few seconds.

## Use a different bcftools

vcfcache looks for bcftools in this order: the `VCFCACHE_BCFTOOLS` environment variable, then your
`PATH`. If the system bcftools is older than 1.20:

```bash
export VCFCACHE_BCFTOOLS=/opt/bcftools-1.22/bin/bcftools
```

The bcftools used inside your annotation command is set separately, as `bcftools_cmd` in
[`params.yaml`](../reference/configuration.md#paramsyaml).
