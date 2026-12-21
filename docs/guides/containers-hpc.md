# Containers and clusters

[Compare installation options](../get-started/install.md) if you are still choosing.
The published image includes Python, VCFcache, bcftools, bgzip and tabix. It does **not**
include an annotator, reference databases or a preloaded cache.

## Docker

### Run a sample and keep the result

This example uses only Docker and a fresh directory. It builds a cache with the bundled
bcftools recipe, then annotates the bundled sample. Run the blocks in the same Bash session.

```bash
mkdir vcfcache-example
cd vcfcache-example
IMAGE=ghcr.io/julius-muller/vcfcache:0.7.0
vc() {
  docker run --rm --user "$(id -u):$(id -g)" \
    -v "$PWD:/work" -w /work -e VCFCACHE_DIR=/work/downloads \
    "$IMAGE" "$@"
}
vc --version
```

The `vc` helper passes arguments to the container's `vcfcache` entry point.
The current directory appears as `/work`. Files written there survive `--rm`,
and using the host user ID avoids root-owned results on Linux.

```bash
DATA=/app/vcfcache/demo_data
vc blueprint-init -i "$DATA/demo_bp.bcf" -o sites -y "$DATA/demo_params.yaml"
vc cache-build -d sites -n demo -a "$DATA/demo_annotation.yaml" -y "$DATA/demo_params.yaml"
vc annotate -a sites/cache/demo -i "$DATA/demo_sample.vcf.gz" -o result.bcf
docker run --rm -v "$PWD:/work:ro" --entrypoint bcftools "$IMAGE" index -n /work/result.bcf
```

Expect **7 records**, `result.bcf`, `result.bcf.csi` and `demo_sample_vcstats/` on the host.
If rerunning, reuse `sites/cache/demo` and choose a new output and `--stats-dir`.

### Download or inspect a public cache

With the same helper, this optional example downloads the **4.8 GB** VEP cache once
and inspects it. Skip the first command if already downloaded.

```bash
vc cache-build --doi 10.5281/zenodo.24494416
CACHE=/work/downloads/caches/gnomad_v4.1_GRCh38_joint_af001/cache/vep116.3_e
vc list --inspect "$CACHE"
```

### Where should the annotator run?

- **Already installed on the host?** [Use PyPI](../get-started/install.md#pypi) and run it
  directly. Host executables are not automatically available inside Docker.
- **One image per process?** With v0.7, [split lookup and merge around your existing module](nextflow.md).
- **Annotator in its own container with standalone annotate?** Run VCFcache on the host and use a wrapper as
  `annotation_tool_cmd`. The wrapper must pass stdin and stdout through, bind reference and
  report paths, and use the same image for the version check. For Docker use `-i` without `-t`.
- **One image for the entire pipeline?** Extend `FROM ghcr.io/julius-muller/vcfcache:0.7.0`
  with your annotator. Keep the entry point. Set `IMAGE` to your derived image and mount any
  external data in the helper, for example `-v /data/vep:/data/vep:ro`. Use container paths
  in `params.yaml`. Keep the working directory writable.

For the last option, with the [VEP parameters](../get-started/quickstart.md#2-configure-ensembl-vep),
a local indexed sample and the cache above:

```bash
IMAGE=my-vcfcache-with-vep:116.3
vc annotate --requirements -a "$CACHE" -y params.yaml
vc annotate -a "$CACHE" -y params.yaml -i sample.bcf -o sample_annotated.bcf
```

## Apptainer / Singularity

For [split annotation](nextflow.md), use the stock image for lookup and merge
and your existing image for the annotation step. For standalone `annotate`,
use an image **including your annotator**, e.g.:

```bash
apptainer exec --bind /data my-vcfcache-with-vep.sif \
  vcfcache annotate -a "$CACHE" -y params.yaml -i sample.bcf -o sample_annotated.bcf
```

## Slurm and other schedulers

- vcfcache splits large inputs into one part per core and looks them up in parallel; `threads` in
  `params.yaml` sets the number of parts and bcftools threads. Request at least as many cores.
- The annotator's own threads (VEP `--fork`, fastVEP `RAYON_NUM_THREADS`) are part of your recipe;
  set them through parameters.
- Shards and misses live under the run's statistics directory. Use `--stats-dir` to place
  them on fast disk; copy back the statistics before scratch storage expires.
- Measure peak memory on a representative run. Lookup and annotation can overlap.

```bash
#!/bin/bash
#SBATCH -c 16 --mem 32G -t 2:00:00
vcfcache annotate -a "$CACHE" -y params.yaml -i "$1" -o "${1%.bcf}.annotated.bcf"
```
