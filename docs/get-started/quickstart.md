# Ensembl VEP quick start

Use the GRCh38 cache built with **Ensembl VEP 116.3** and `--everything --hgvsg`.
You need [VCFcache](install.md) and VEP 116.3 with the offline human GRCh38 cache (release 116).
The download contains annotations, not the annotator or its reference data.

Start with a sorted, indexed GRCh38 `sample.bcf` or `.vcf.gz` using `chr1`-style contigs.
[Prepare a file](../guides/compatibility.md#prepare-input) or [try 193 public HG002 records](tutorial.md#optional-a-public-human-sample).

## 1. Download once

Use an **unused** directory for this [4.8 GB archive](https://zenodo.org/records/24494416).
Version 0.6.1 may replace a same-name root. The commands below use separate directories
for VEP and fastVEP. If already installed, set `CACHE` to the existing recipe and skip the download.

```bash
DEST="${VCFCACHE_DIR:-$HOME/.cache/vcfcache}/vep-116.3"
CACHE="$DEST/gnomad_v4.1_GRCh38_joint_af001/cache/vep116.3_e"
if [ ! -e "$DEST" ]; then
  vcfcache cache-build --doi 10.5281/zenodo.24494416 -o "$DEST"
fi
```

## 2. Configure Ensembl VEP

Save as `params.yaml`. Replace the paths with your own. The version command must
run the same installation as `annotation_tool_cmd`, including any container wrapper.

```yaml title="params.yaml"
genome_build: "GRCh38"
annotation_tool_cmd: "vep"
tool_version_command: "vep | awk '/ensembl-vep/ {print $NF}'"
bcftools_cmd: "bcftools"
vep_cache: "/data/vep/cache"   # contains homo_sapiens/116_GRCh38
vep_forks: 8
vep_buffer: 5000
threads: 8
temp_dir: "/tmp"
```

```bash
vcfcache annotate --requirements -a "$CACHE" -y params.yaml
```

Check the recipe, paths, build and **116.3** before continuing. On 0.6.1 a check mark
only means the command ran; [compare versions manually](../reference/configuration.md#version-checks).

## 3. Annotate

```bash
vcfcache annotate -a "$CACHE" -y params.yaml -i sample.bcf -o sample_annotated.bcf
bcftools index -n sample_annotated.bcf
```

Expect the original record count, `INFO/CSQ`, an output index and
[`sample_vcstats/`](../reference/environment.md). The annotator runs on misses only.
[Compare against direct annotation](../guides/verify-output.md) on your first sample.

For plugins or other flags, [build your own cache](../guides/own-pipeline.md). See the [VEP notes](../background/annotator-notes.md) for known differences.
