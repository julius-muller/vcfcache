# Files and environment

!!! abstract "In short"
    Downloads go to `~/.cache/vcfcache` unless `VCFCACHE_DIR` says otherwise. Each `annotate` run
    writes its statistics to `<stats-dir>/<input>_vcstats/`. `VCFCACHE_BCFTOOLS` picks the bcftools
    binary.

## Environment variables

| Variable | Effect |
|---|---|
| `VCFCACHE_DIR` | Base directory for downloads: `caches/` and `blueprints/` below it (default `~/.cache/vcfcache`). |
| `VCFCACHE_BCFTOOLS` | bcftools binary for vcfcache's own steps (default: `bcftools` on `PATH`). |
| `ZENODO_TOKEN` | Token for `vcfcache push` to Zenodo. |
| `ZENODO_SANDBOX_TOKEN` | Token for `vcfcache push --test` (Zenodo sandbox). |
| `VCFCACHE_UPLOAD_PROGRESS` | `1` shows upload and download progress also when not in a terminal. |

## What a run writes

```text
sample_annotated.bcf(.csi)            # the output (-o), indexed
<stats-dir>/sample_vcstats/           # default stats-dir: the current directory
├── compare_stats.yaml                # counts (input, misses, output), mode, versions, settings
├── workflow.log                      # the commands run and their timings
├── annotation.log                    # vcfcache's log of the run
├── workflow/
│   ├── annotation.snapshot.yaml      # the recipe used
│   └── params.snapshot.yaml          # the parameters used
├── auxiliary/                        # what the recipe wrote to ${AUXILIARY_DIR}, if anything
└── .vcfcache_complete                # written last, when the run succeeded
```

The folder is named after the input file without its extension (`sample.vcf.gz` → `sample_vcstats`).
`vcfcache compare` reads two such folders.

`--statistics none` keeps no statistics directory; `--debug` also keeps the work directory with the
intermediate files.

## Exit codes

| Code | Meaning |
|---|---|
| 0 | Success |
| 1 | Error (message on stderr; the output file is not replaced) |
| 2 | Zenodo error (download or upload) |
| 130 | Interrupted |
