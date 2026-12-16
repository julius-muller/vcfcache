# fastVEP quick start

Use the GRCh38 cache built with **fastVEP 0.5.0** for consequences and HGVS (`--hgvs`). It has **no supplementary sources**.
You need [VCFcache](install.md) and fastVEP 0.5.0 with the matching GRCh38 transcript cache, FASTA and FASTA index.
The download contains annotations, not the annotator or its reference data.

!!! note "Newer fastVEP versions"
    This cache reproduces the published benchmark and needs fastVEP 0.5.0. For a newer version,
    [build your own](../guides/own-pipeline.md) from the
    [public blueprint](../reference/caches.md): leave out `--sa-dir` for core annotation and set
    `required_tool_version` to your version. Annotating the 18.9 M sites took about 5 minutes
    in our benchmark.

Start with a sorted, indexed GRCh38 `sample.bcf` or `.vcf.gz` using `chr1`-style contigs.
[Prepare a file](../guides/compatibility.md#prepare-input) or [try 193 public HG002 records](tutorial.md#optional-a-public-human-sample).

## 1. Download once

Use an **unused** directory for this [2.5 GB archive](https://zenodo.org/records/24494082).
Version 0.6.1 may replace a same-name root. The commands below use separate directories
for VEP and fastVEP. If already installed, set `CACHE` to the existing recipe and skip the download.

```bash
DEST="${VCFCACHE_DIR:-$HOME/.cache/vcfcache}/fastvep-0.5.0"
CACHE="$DEST/gnomad_v4.1_GRCh38_joint_af001/cache/fastvep0.5.0_core"
if [ ! -e "$DEST" ]; then
  vcfcache cache-build --doi 10.5281/zenodo.24494082 -o "$DEST"
fi
```

## 2. Configure fastVEP

Save as `params.yaml`. Replace the paths with your own. The version command must
run the same installation as `annotation_tool_cmd`, including any container wrapper.

```yaml title="params.yaml"
genome_build: "GRCh38"
annotation_tool_cmd: "fastvep"
tool_version_command: "fastvep --version"
bcftools_cmd: "bcftools"
transcript_cache: "/data/fastvep/GRCh38/Homo_sapiens.GRCh38.fastvep.cache"
fasta: "/data/fastvep/GRCh38/Homo_sapiens.GRCh38.dna.toplevel.fa"
rayon_threads: 8
threads: 8
temp_dir: "/tmp"
```

```bash
vcfcache annotate --requirements -a "$CACHE" -y params.yaml
```

Check the recipe, paths, build and **0.5.0** before continuing. On 0.6.1 a check mark
only means the command ran; [compare versions manually](../reference/configuration.md#version-checks).

## 3. Annotate

```bash
vcfcache annotate -a "$CACHE" -y params.yaml -i sample.bcf -o sample_annotated.bcf
bcftools index -n sample_annotated.bcf
```

Expect the original record count, `INFO/CSQ`, an output index and
[`sample_vcstats/`](../reference/environment.md). The annotator runs on misses only.
[Compare against direct annotation](../guides/verify-output.md) on your first sample.

In the [40-genome benchmark](../background/performance.md), core fastVEP reached 2.00×. The 3.55× result used a **different recipe** with 11 sources and narrower blocks for misses. For those or your own annotations, [build a separate cache](../guides/own-pipeline.md).
