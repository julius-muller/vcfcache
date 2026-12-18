# Command line

!!! abstract "In short"
    `annotate` is the everyday command. `cache-build --doi` downloads a published cache;
    `blueprint-init`, `blueprint-extend` and `cache-build -d` build your own. `list`, `push`, `compare`
    and `demo` help around them. Use [`lookup` and `merge`](../guides/nextflow.md)
    for an external annotation task. Both accept `-q` for quieter logs.

This page is generated from `vcfcache <command> --help` by `scripts/gen_cli_reference.py`.

| Command | Purpose |
|---|---|
| [`blueprint-init`](#vcfcache-blueprint-init) | Initialize blueprint from VCF or Zenodo |
| [`blueprint-extend`](#vcfcache-blueprint-extend) | Add variants to existing blueprint |
| [`cache-build`](#vcfcache-cache-build) | Build or download annotated cache |
| [`lookup`](#vcfcache-lookup) | Export cache misses and portable state for external annotation |
| [`merge`](#vcfcache-merge) | Validate externally annotated misses and restore the complete sample |
| [`annotate`](#vcfcache-annotate) | Annotate VCF using pre-built cache |
| [`list`](#vcfcache-list) | List or inspect blueprints and caches |
| [`push`](#vcfcache-push) | Upload cache to remote storage |
| [`demo`](#vcfcache-demo) | Run comprehensive smoke test of all vcfcache commands |
| [`compare`](#vcfcache-compare) | Compare two vcfcache annotate runs (e.g., cached vs uncached) |

## `vcfcache blueprint-init`

```text
usage: vcfcache blueprint-init [-h] [-v] [-q] [--debug] (-i VCF | --doi DOI) [-o DIR] [-y YAML]
                               [-n] [-f]

Initialize a blueprint from either a local VCF/BCF file or by downloading from Zenodo. When
creating from VCF: removes genotypes and INFO fields. Use --normalize to split multiallelic sites.
When downloading from Zenodo: extracts blueprint to specified directory.

options:
  -h, --help        show this help message and exit
  -v, --verbose     (optional) Increase verbosity: default is INFO, -v for DEBUG
  -q, --quiet       (optional) Quiet mode: only show warnings and errors
  --debug           (optional) Keep intermediate work directory for debugging. Also uses Zenodo
                    sandbox instead of production for list/download operations.
  -i, --vcf VCF     Input VCF/BCF file to create blueprint from (must be indexed with .csi)
  --doi DOI         Zenodo DOI to download blueprint from (e.g., 10.5281/zenodo.XXXXX)
  -o, --output DIR  (optional) Output directory (default: ./cache)
  -y, --yaml YAML   (optional) Params YAML used for local blueprint operations
  -n, --normalize   (optional) Split multiallelic variants during blueprint creation
  -f, --force       (optional) Force overwrite if output directory exists
```

## `vcfcache blueprint-extend`

```text
usage: vcfcache blueprint-extend [-h] [-v] [-q] [--debug] -d DIR -i VCF [-n] [-y YAML]

Extend an existing blueprint by adding variants from a new VCF/BCF file.

options:
  -h, --help       show this help message and exit
  -v, --verbose    (optional) Increase verbosity: default is INFO, -v for DEBUG
  -q, --quiet      (optional) Quiet mode: only show warnings and errors
  --debug          (optional) Keep intermediate work directory for debugging. Also uses Zenodo
                   sandbox instead of production for list/download operations.
  -d, --db DIR     Path to existing blueprint directory
  -i, --vcf VCF    Input VCF/BCF file to add (must be indexed with .csi)
  -n, --normalize  (optional) Split multiallelic variants when extending blueprint
  -y, --yaml YAML  (optional) Params YAML used for local blueprint operations
```

## `vcfcache cache-build`

```text
usage: vcfcache cache-build [-h] [-v] [-q] [--debug] (-d DIR | --doi DOI) [-o DIR] [-n NAME]
                            [-a YAML] [-y YAML] [-f]

Build an annotated cache from a blueprint, or download a pre-built cache from Zenodo. Two modes:
1. Build from blueprint (local or Zenodo): Requires -a/--anno-config to define annotation
workflow. 2. Download pre-built cache from Zenodo: DOI points to cache, -a forbidden, -n optional.

options:
  -h, --help            show this help message and exit
  -v, --verbose         (optional) Increase verbosity: default is INFO, -v for DEBUG
  -q, --quiet           (optional) Quiet mode: only show warnings and errors
  --debug               (optional) Keep intermediate work directory for debugging. Also uses
                        Zenodo sandbox instead of production for list/download operations.
  -d, --db DIR          Path to existing blueprint directory (requires -a)
  --doi DOI             Zenodo DOI (blueprint or cache). If blueprint: requires -a. If cache:
                        forbids -a.
  -o, --output DIR      (optional) Base directory for downloaded caches/blueprints when using
                        --doi (overrides VCFCACHE_DIR for this command).
  -n, --name NAME       (Optional) Name for the cache. Required when building from blueprint.
                        Ignored when downloading pre-built cache.
  -a, --anno-config YAML
                        (Optional) Annotation config YAML. Required when building cache from
                        blueprint.
  -y, --params YAML     (optional) Params YAML file with tool paths and resources. Auto-generated
                        if not provided.
  -f, --force           (optional) Force overwrite if cache already exists
```

## `vcfcache lookup`

```text
usage: vcfcache lookup [-h] -a CACHE -i INPUT -o OUTPUT [--format {vcf.gz,vcf,bcf}]
                       [--threads THREADS] [-q]

options:
  -h, --help            show this help message and exit
  -a, --cache CACHE     Local annotation cache directory
  -i, --input INPUT     Sorted, indexed sample VCF.gz or BCF
  -o, --output OUTPUT   New lookup directory
  --format {vcf.gz,vcf,bcf}
                        Misses format (default: vcf.gz with TBI)
  --threads THREADS     Worker threads (default: 1)
  -q, --quiet           Only show warnings and errors
```

## `vcfcache merge`

```text
usage: vcfcache merge [-h] -d LOOKUP [-i INPUT] -o OUTPUT [--tool-version TOOL_VERSION]
                      [--threads THREADS] [-q]

options:
  -h, --help            show this help message and exit
  -d, --lookup LOOKUP   Portable lookup directory
  -i, --input INPUT     Annotated VCF, VCF.gz or BCF (omit only with zero misses)
  -o, --output OUTPUT   New .bcf or .vcf.gz with index and .statistics.json
  --tool-version TOOL_VERSION
                        Caller-reported annotator version to compare with the recipe pin
  --threads THREADS     Worker threads (default: 1)
  -q, --quiet           Only show warnings and errors
```

## `vcfcache annotate`

```text
usage: vcfcache annotate [-h] [-v] [-q] [--debug] [-y PARAMS] -a DIR [-i VCF] [-o FILE]
                         [--stats-dir DIR] [--statistics {light,full,none} | --no-stats]
                         [--md5-all] [--uncached] [--output-compression-level 0-9]
                         [--preserve-unannotated] [-f] [-p] [-r] [--list]

Annotate a sample VCF file using a pre-built annotation cache. The cache enables rapid annotation
by reusing annotations from common variants and only annotating novel variants not found in the
cache.

options:
  -h, --help            show this help message and exit
  -v, --verbose         Increase verbosity: default is INFO, -v for DEBUG
  -q, --quiet           Quiet mode: only show warnings and errors
  --debug               Debug mode, keeping intermediate files such as the work directory
  -y, --yaml PARAMS     (optional) Path to a params YAML containing environment variables related
                        to paths and resources. Defaults to cache's params.snapshot.yaml if not
                        provided.
  -a, --annotation_db DIR
                        Path to specific annotation cache directory (e.g.,
                        cache_root/cache/vep_gnomad). Use --list to see available caches.
  -i, --vcf VCF         Sorted, indexed BCF or BGZF-compressed VCF (.vcf.gz). Required unless
                        using --list or --requirements. No stdin.
  -o, --output, --output-file FILE
                        Output BCF file (required unless using --list or --requirements). Use '-'
                        or 'stdout' to stream to stdout. If no extension is provided, '.bcf' is
                        appended.
  --stats-dir DIR       (optional) Directory to store annotation logs, workflow files, and
                        auxiliary outputs. If provided, files are written under
                        <stats_dir>/<input_basename>_vcstats. If omitted, stats are written to
                        <cwd>/<input_basename>_vcstats.
  --statistics {light,full,none}
                        Statistics detail level (default: light). 'light' records workflow
                        counters and indexed record counts without rescanning the output; 'full'
                        additionally counts annotated records and computes comparison hashes;
                        'none' discards the statistics/log directory.
  --no-stats            Deprecated alias for --statistics none.
  --md5-all             (optional) Compute MD5 of all variants (no header) and store in stats.
                        WARNING: can be slow for large files and may differ between runs due to
                        upstream tool quirks.
  --uncached            (optional) Skip cache, annotate all variants directly. For benchmarking
                        only (default: False)
  --output-compression-level 0-9
                        (optional) BGZF compression level of cached output (default: 1, fastest).
                        Higher levels give smaller files and slower runs. With --uncached the
                        annotation recipe sets the level.
  --preserve-unannotated
                        Deprecated no-op: all input records are now always retained
  -f, --force           (optional) Force overwrite if output file or stats directory exists
                        (default: False)
  -p, --parquet         (optional) Also convert output to Parquet format for DuckDB access
                        (default: False)
  -r, --requirements    (optional) Show cache requirements (tool, versions, genome build) and the
                        stored annotation command. Use -y for local settings and a version check.
  --list                (optional) List available annotation caches in the specified directory.
                        Incomplete caches are marked.
```

## `vcfcache list`

```text
usage: vcfcache list [-h] [-v] [-q] [--debug] [--genome GENOME] [--source SOURCE] [--local [PATH]]
                     [--inspect PATH]
                     {blueprints,caches}

List available vcfcache blueprints and caches from Zenodo or local storage. Can also inspect
individual items for detailed information.

positional arguments:
  {blueprints,caches}  What to list: 'blueprints' or 'caches'

options:
  -h, --help           show this help message and exit
  -v, --verbose        (optional) Increase verbosity: default is INFO, -v for DEBUG
  -q, --quiet          (optional) Quiet mode: only show warnings and errors
  --debug              (optional) Keep intermediate work directory for debugging. Also uses Zenodo
                       sandbox instead of production for list/download operations.
  --genome GENOME      (optional) Filter by genome build (e.g., GRCh38, GRCh37)
  --source SOURCE      (optional) Filter by data source (e.g., gnomad)
  --local [PATH]       (optional) List locally available items instead of querying Zenodo.
                       Optionally specify a custom path (default: VCFCACHE_DIR or
                       ~/.cache/vcfcache).
  --inspect PATH       (optional) Inspect a local cache or blueprint and print stored settings.
                       Accepts a filesystem path or a name under VCFCACHE_DIR/{caches,blueprints}.
```

## `vcfcache push`

```text
usage: vcfcache push [-h] [-v] [-q] [--debug] --cache-dir DIR [--dest DEST] [--test]
                     [--metadata FILE] [--yes] [--publish]

Upload a cache directory to remote storage as a versioned, citable dataset. Auto-detects blueprint
vs cache and generates appropriate naming: bp_{name}.tar.gz for blueprints, cache_{name}.tar.gz
for caches. Requires ZENODO_TOKEN environment variable (or ZENODO_SANDBOX_TOKEN for --test mode).

options:
  -h, --help       show this help message and exit
  -v, --verbose    (optional) Increase verbosity: default is INFO, -v for DEBUG
  -q, --quiet      (optional) Quiet mode: only show warnings and errors
  --debug          (optional) Keep intermediate work directory for debugging. Also uses Zenodo
                   sandbox instead of production for list/download operations.
  --cache-dir DIR  Path to a vcfcache base directory (blueprint upload) or a specific cache
                   directory under <base>/cache/<cache_name> (cache upload).
  --dest DEST      (optional) Upload destination: zenodo (default: zenodo)
  --test           (optional) Upload to test/sandbox environment instead of production. Uses
                   ZENODO_SANDBOX_TOKEN instead of ZENODO_TOKEN. Test uploads do not affect
                   production and can be safely deleted.
  --metadata FILE  (optional) Path to YAML/JSON file with Zenodo metadata for the upload. If not
                   provided, minimal metadata is auto-generated when using --publish.
  --yes            (optional) Skip confirmation prompt and proceed with upload.
  --publish        (optional) Publish the dataset immediately after upload. If not set, upload
                   will remain as a draft for manual review. WARNING: Published datasets cannot be
                   deleted, only versioned.
```

## `vcfcache demo`

```text
usage: vcfcache demo [-h] [-v] [-q] [--debug] [-y PARAMS]

Run vcfcache smoke test to verify installation.

This command tests all 4 main commands (blueprint-init, blueprint-extend,
cache-build, annotate) using bundled demo data and verifies that cached
and uncached annotation produce identical results.

For comparing existing annotation runs, use 'vcfcache compare' instead.

Examples:
  vcfcache demo              # Run smoke test
  vcfcache demo --debug      # Keep temporary files for inspection
  vcfcache demo -q           # Quiet mode (minimal output)

options:
  -h, --help         show this help message and exit
  -v, --verbose      Increase verbosity: default is INFO, -v for DEBUG
  -q, --quiet        Quiet mode: only show warnings and errors
  --debug            Debug mode, keeping intermediate files such as the work directory
  -y, --yaml PARAMS  (optional) Path to a params YAML containing environment variables related to
                     paths and resources. Defaults to cache's params.snapshot.yaml if not
                     provided.
```

## `vcfcache compare`

```text
usage: vcfcache compare [-h] [-v] [-q] [--debug] dir1 dir2

Compare two successful vcfcache annotate runs and display performance metrics.

This command requires completion flags (.vcfcache_complete) in both stats directories,
which are created by vcfcache annotate.

Examples:
  vcfcache compare run1/uncached_stats run1/cached_stats
  vcfcache compare /path/to/stats1 /path/to/stats2

positional arguments:
  dir1           First annotate stats directory
  dir2           Second annotate stats directory

options:
  -h, --help     show this help message and exit
  -v, --verbose  (optional) Increase verbosity: default is INFO, -v for DEBUG
  -q, --quiet    (optional) Quiet mode: only show warnings and errors
  --debug        (optional) Keep intermediate work directory for debugging. Also uses Zenodo
                 sandbox instead of production for list/download operations.
```
