# Local Docker build helpers (maintainers)

This directory contains helper scripts for building container images locally.

## Supported: build the runtime image

The maintained runtime image is built from `docker/Dockerfile.vcfcache`.

Build + test + (optionally) push `ghcr.io/julius-muller/vcfcache:latest`:
```bash
./scripts/local-build/build-and-push-final.sh
```

Options:
- `--skip-tests`: skip the container pytest run
- `--skip-push`: don’t push to GHCR (build locally only)
- `--force`: rebuild even if the image already exists

## Versioned images

Versioned tags (`ghcr.io/julius-muller/vcfcache:X.Y.Z`) are built and pushed by CI
(`.github/workflows/ci.yml`) when a `vX.Y.Z` tag is pushed.

## gnomAD blueprint sources

`01-generate-master-bcf.sh` exports gnomAD variants above a minimal allele frequency with
`scripts/export_gnomad_hail.py` (needs the optional `gnomad` extra, i.e. hail), and
`02-subset-af-thresholds.sh` cuts that file to the AF thresholds of the published blueprints.
Turn a resulting BCF into a blueprint with `vcfcache blueprint-init -i <bcf> -o <dir>`.
