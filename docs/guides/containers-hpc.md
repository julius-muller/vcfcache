# Containers and clusters

!!! abstract "In short"
    The vcfcache image has bcftools but no annotator. Call your annotator through
    `annotation_tool_cmd` in `params.yaml`, for example as its own container, and mount the cache,
    the annotator's data and your samples. On a cluster, give vcfcache a whole node or set `threads`
    to the cores you request.

## Docker

```bash
docker run --rm \
  -v ~/.cache/vcfcache:/root/.cache/vcfcache \
  -v $PWD:/work -w /work \
  ghcr.io/julius-muller/vcfcache:latest \
  annotate --requirements -a /root/.cache/vcfcache/caches/gnomad_v4.1_GRCh38_joint_af001/cache/vep116.3_e
```

The annotator has to be reachable from where vcfcache runs. Two common set-ups:

- **vcfcache on the host, annotator in a container**: install vcfcache with pip and set
  `annotation_tool_cmd: "apptainer exec /images/vep_116.3.sif vep"` (or a `docker run ...` call).
  Give `tool_version_command` the same prefix.
- **Both in one image**: build your own image `FROM ghcr.io/julius-muller/vcfcache` with the
  annotator added.

Paths in `params.yaml` must be valid where the command runs, and `${AUXILIARY_DIR}` must be writable
there.

## Apptainer / Singularity

```bash
apptainer exec docker://ghcr.io/julius-muller/vcfcache:latest \
  vcfcache annotate -a $CACHE -y params.yaml -i sample.bcf -o sample_annotated.bcf
```

## Slurm and other schedulers

- vcfcache splits large inputs into one part per core and looks them up in parallel; `threads` in
  `params.yaml` sets the number of parts and bcftools threads. Request at least as many cores.
- The annotator's own threads (VEP `--fork`, fastVEP `RAYON_NUM_THREADS`) are part of your recipe;
  set them through parameters.
- Put `temp_dir` on local disk; it holds the shards and the misses during a run.
- Memory: vcfcache itself needs little; the annotator's needs are unchanged from a direct run.

```bash
#!/bin/bash
#SBATCH -c 16 --mem 32G -t 2:00:00
vcfcache annotate -a $CACHE -y params.yaml -i $1 -o ${1%.bcf}.annotated.bcf
```
