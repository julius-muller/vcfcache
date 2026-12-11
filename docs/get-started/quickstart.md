# Quick start

!!! abstract "In short"
    Download the public Ensembl VEP 116.3 cache by its DOI, write a `params.yaml` that points to your
    VEP installation, and run `vcfcache annotate`. About 15 minutes, most of it the 4.8 GB download.

You need **Ensembl VEP 116.3** with its GRCh38 cache (release 116) installed, and a **sorted and
indexed** GRCh38 VCF or BCF with `chr`-prefixed contig names. No VEP at hand? Run `vcfcache demo` to
see the workflow, or [build a cache for your own annotator](../guides/own-pipeline.md).

## 1. Download the cache

```bash
vcfcache cache-build --doi 10.5281/zenodo.24494416
```

This extracts the cache to `~/.cache/vcfcache/caches/gnomad_v4.1_GRCh38_joint_af001/` (set
`VCFCACHE_DIR` to put it on another disk). Inside are the blueprint (18.9 M gnomAD sites with
AF ≥ 1%) and the annotated cache `cache/vep116.3_e`:

```bash
CACHE=~/.cache/vcfcache/caches/gnomad_v4.1_GRCh38_joint_af001/cache/vep116.3_e
```

## 2. Tell vcfcache where VEP is

The cache stores the exact VEP command it was built with. The parts that depend on your machine come
from a `params.yaml`:

```yaml
genome_build: "GRCh38"
annotation_tool_cmd: "vep"           # or e.g. "apptainer exec vep.sif vep"
tool_version_command: "vep | awk '/ensembl-vep/ {print $NF}'"   # prints the VEP version
bcftools_cmd: "bcftools"
vep_cache: "/data/vep/cache"         # the directory holding homo_sapiens/116_GRCh38
vep_forks: 8
vep_buffer: 5000
threads: 8
temp_dir: "/tmp"
optional_checks: {}
```

Check it before the first run. This prints the command with your values filled in and compares your
VEP version with the one the cache was built with:

```bash
vcfcache annotate --requirements -a $CACHE -y params.yaml
```

## 3. Annotate

```bash
vcfcache annotate -a $CACHE -y params.yaml -i sample.bcf -o sample_annotated.bcf
```

The output has the same records, samples and order as your input, with VEP's `CSQ` field added.
Variants in the cache get their stored annotation; VEP runs only on the rest (typically about 8% of
a genome). Run statistics and VEP's own reports are written to `./sample_vcstats/` (change with
`--stats-dir`).

??? note "Details: input formats, streaming, statistics"
    - `-i` accepts VCF, VCF.gz or BCF, or `-` for stdin; `-o -` writes BCF to stdout.
    - `--statistics light` (default) records counters without re-reading the output; `full` also
      counts annotated records and computes hashes; `none` keeps no statistics directory.
    - `--output-compression-level` sets the BCF compression (default 1, fastest).
    - All options: [command line reference](../reference/cli.md#vcfcache-annotate).

## Next

- [Check that cached and direct output agree](../guides/verify-output.md) on one of your samples.
- [Add your own cohort](../guides/cohort-cache.md) to the cache for more hits.
- [Build a cache for a different pipeline](../guides/own-pipeline.md).
