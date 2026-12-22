# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## Unreleased

### Fixed
- Split `lookup` now stops like cached `annotate` if nonempty input and cache
  have no occupied contigs in common. Both warn on partial naming mismatches
  (including `chr1` vs `1` and `chrM` vs `MT`) without renaming records.
  The Nextflow routing subworkflow also shows the warning in the workflow log.

## 0.7.0 (2026-12-21)

Keep your existing annotation container in Nextflow. No cache migration or
new runtime dependency is required for standalone use.

- [Nextflow tutorial](https://julius-muller.github.io/vcfcache/guides/nextflow/)
- PyPI: `python -m pip install --upgrade vcfcache==0.7.0`
- Docker: `docker run --rm ghcr.io/julius-muller/vcfcache:0.7.0 demo`

### Added
- v0.7: `lookup` and `merge` wrap an external INFO annotator without installing
  it alongside VCFcache. Portable state, indexed misses, stage statistics,
  order/FORMAT and CSQ schema checks, and an all-hit bypass. No cache migration.
- Nextflow DSL2 modules, VEP subworkflow and synthetic examples in
  [integrations/nextflow](https://github.com/julius-muller/vcfcache/blob/v0.7.0/integrations/nextflow/README.md). Standalone `annotate`
  retains its parallel streaming path and remains the simplest single-process option.
- Separate-container [VEP validation and timing harness](https://github.com/julius-muller/vcfcache/blob/v0.7.0/integrations/nextflow/pilot/README.md),
  multi-sample Slurm example, resume and failure-recovery tests, and a
  [VEP-first integration checklist](https://github.com/julius-muller/vcfcache/blob/v0.7.0/integrations/nextflow/examples/dkfz/README.md).
  Custom-column ANNOVAR remains downstream, outside the cached step.
- Supplied DSL2 modules require Nextflow ≥25.04. A single-recipe example
  restores original metadata before downstream joins. Older workflows can
  call the CLI directly. The [0.7.x handoff contract](https://julius-muller.github.io/vcfcache/guides/nextflow/#stable-interface-for-07x)
  includes backward reading of earlier schema-1 bundles in this series.

## 0.6.2 (2026-12-15)

This patch protects local caches during downloads and checks configured annotator versions.
Existing caches do not need rebuilding solely for this upgrade.

- [Choose PyPI, Docker, Apptainer or Git](https://julius-muller.github.io/vcfcache/get-started/install/)
- PyPI: `python -m pip install --upgrade vcfcache==0.6.2`
- Docker: `docker run --rm ghcr.io/julius-muller/vcfcache:0.6.2 demo`

### Fixed
- Downloading another Zenodo archive no longer replaces an existing root. A new recipe
  can join an identical blueprint; conflicts require another destination.
- With a pinned version and a configured command, local requirements checks, cache builds
  and annotation reject mismatches. Inspection without `-y` does not run snapshot commands.
- Numeric INFO tags now work for hit detection and full statistics. Demo failures return
  a nonzero exit code. The CLI explains how to prepare indexed input instead of advertising stdin.
- `--statistics none` works with private temporary directories. Piping BCF to stdout no
  longer mixes in status messages about the parameter snapshot.

### Changed
- Shorter README and ggplot2 figures, tested offline tutorial, optional public HG002 example,
  separate VEP and fastVEP quick starts, Docker walkthrough and cache maintenance guidance.
- Documentation moved from `WIKI.md` (and the GitHub Wiki) to a documentation site,
  https://julius-muller.github.io/vcfcache/, built with Zensical from Markdown in `docs/`: get
  started, guides (own pipeline with recipes for VEP, SnpEff, fastVEP and vep-rs, cohort caches,
  containers and clusters, output checks, Zenodo, troubleshooting), reference (command line,
  configuration files, published caches, files and environment), background (how it works,
  performance, annotator notes, limitations) and a page for AI agents; `llms.txt` and
  `llms-full.txt` are published with it.
- The command-line reference is generated from the parser (`scripts/gen_cli_reference.py`);
  `tests/test_docs.py` checks that it lists every option and that every `vcfcache` call in the docs
  uses existing commands and options.
- `KNOWN_LIMITATIONS.md` (it described 0.5 behaviour) is replaced by the Limitations page; the
  Zenodo metadata templates link to the documentation site.
- `.github/dependabot.yml`: monthly grouped updates for Python packages (`uv.lock`) and GitHub Actions.
- The `docs` dependency group (Zensical, llmstxt-standalone) requires Python 3.12 or newer, so
  `uv.lock` no longer keeps older soupsieve and pymdown-extensions versions for Python 3.11.0-3.11.4.
- Issue templates for bug reports (including cached output that differs from the direct run) and
  feature requests or questions, with links to the documentation.
- `.zenodo.json`: longer description with the documentation link, keywords for the supported
  annotators.
- `uv.lock`: packages with security advisories updated (aiohttp, black, certifi, multidict,
  oauthlib, pillow, pyasn1, pyjwt, tornado, urllib3). Installs from PyPI and the Docker image are
  unaffected; they do not use the lock file.
- `optional_checks` is no longer written to generated `params.yaml` files or shown in examples,
  the demo and the bundled fastVEP recipe. It never had an effect; vcfcache still accepts it
  (and ignores it), because the recipes of published caches contain it.

### Removed
- Bundled recipes from the VEP 115.2 and Docker-image era: `hg38_vep115.2`, `hg38_vep115_complete`,
  `docker-cache`, `docker-annotated` and `grch37_vep115.2_apptainer`. Every published cache contains
  its own recipe; the package keeps `grch38_fastvep0.5`. The VEP files of `docker-annotated` moved to
  `tests/config/` for the test scenario that uses them.
- `resolve_zenodo_alias()` in `vcfcache.integrations.zenodo` (unused since `annotate -a` takes a
  local cache directory), its tests and the skipped alias integration tests.
- Outdated helpers: `docker/docker-compose.yml` and `docker/run-vcfcache.sh` (pointed to a
  Dockerfile that no longer exists), `scripts/release.sh` (deprecated), `scripts/upload_dummy_cache.sh`,
  and the blueprint/annotated Docker image steps `scripts/local-build/03`–`05`. The gnomAD export
  steps 01–02 stay.
- `PROJECT_GOALS.md` (internal planning notes).

## 0.6.1 (2026-12-11)

The package code is the same as in 0.6.0; this release updates the documentation shown on PyPI.

### Changed
- README rewritten: a figure of annotation time per sample without and with vcfcache (Ensembl VEP
  116.3, SnpEff 5.4c, vep-rs 0.5.0 and fastVEP 0.5.0 on gene panels, exomes and whole genomes;
  medians of 40 genomes), then short install, quick-start and own-pipeline sections. The detailed
  `annotation.yaml` walkthrough moved to the WIKI (section 8).
- README and WIKI examples use the published VEP 116.3 cache. `vcfcache annotate -a` takes a local
  cache directory: download a public cache first with `vcfcache cache-build --doi <DOI>` (the WIKI
  wrongly said that `-a` also accepts a Zenodo alias).

### Added
- `benchmarks/`: the vcfcache 0.6.0 benchmark (40 genomes, 4 annotators, three pipeline sizes,
  panels and exomes, a second CPU generation, scaling with cores and memory), with `harvest.py`,
  `analyze.py` and `readme_figure.py` to rebuild its tables and figures.
- CI publishes the sdist and wheel to PyPI on `v*` tags (trusted publishing with `uv publish`, after lint and both test jobs pass; the tag must match the package version).

## 0.6.0 (2026-11-23)

### Changed
- `vcfcache annotate` preserves its input: records are no longer split,
  left-aligned or removed; samples, genotypes and file order are kept. Exact
  biallelic cache matches are reused and every other record goes intact to the
  annotation recipe, so the output equals direct annotation record for record.
  Inputs must be sorted and indexed, and recipes must retain every record.
- Large inputs are split into one shard per core by record count, looked up
  and merged by position in parallel; the recipe for the misses starts
  streaming before the lookup finishes, and the shards' indexes are joined
  instead of indexing the output again.
- Annotation commands run under `set -euo pipefail`, so a failing step in a
  recipe pipe fails the run.
- Progress messages of `annotate` go to stderr.

### Added
- `--output-compression-level 0-9` for cached output (default 1, fastest).
- Recipe `grch38_fastvep0.5` for fastVEP 0.5 with its supplementary sources:
  the cache is built from fastVEP's advised 65 kb source blocks and the misses
  of genomes and exomes are annotated from a 1 kb copy (`params.annotate.yaml`),
  which raises the whole-genome speed-up from 2.0x to 3.3x (gnomAD AF >= 1%
  cache) and from 1.7x to 4.2x (cohort cache) with eleven sources.
- Diagnosis of `chr`-prefix contig mismatches between input and cache.
- Whole-genome cost-model benchmark for Ensembl VEP 116.3, vep-rs 0.5.0 and
  fastVEP 0.5.0 with eleven to fifteen sources
  (`benchmarks/gather_engine/cost_model/`, WIKI section "Measured whole-genome
  speed-ups"): 10.5x / 24.5x for Ensembl VEP with the gnomAD AF >= 1% / cohort
  cache.

### Removed
- `--skip-split-multiallelic` (inputs are no longer split).
- `--preserve-unannotated` is kept as a deprecated no-op: all records are
  always retained.

## 0.5.5 (2026-08-20)

### Fixed
- Docker test stage now copies the benchmark modules, tracked manifests, config,
  shell drivers and frozen source tables that the test suite imports, so the
  container suite runs instead of failing collection on twelve files.
- Optional `hail` dependency raised to `>=0.2.127`, carrying the fix for the
  OIDC email-claim verification advisory.

### Changed
- CI now runs on pushes to `main` and on pull requests, not only on `v*` tags,
  so breakage surfaces when it is introduced rather than at release time.
  Container image publication remains gated on tags.

## 0.5.4 (2026-08-20)

### Added
- Break-even analysis (`benchmarks/analyze_breakeven.py`) separating annotator
  start-up from per-variant work, with leave-one-out validation across the
  matched assay campaign.
- Annotation-richness analysis (`benchmarks/analyze_richness_ladder.py`) locating
  the recipe cost at which caching begins to return time.
- Benchmark deposit builder (`scripts/prepare_benchmark_deposit.py`) producing a
  checksummed archive for Zenodo.
- Frozen source tables for the cache-build economics, annotation-richness ladder
  and enriched fastVEP exome campaign.
- `.zenodo.json` recording the correct GPL-3.0-only licence and software
  metadata for archived releases.

### Changed
- `CITATION.cff` now cites the Zenodo concept DOI (10.5281/zenodo.17943997)
  rather than a single version DOI.
- Package code is unchanged from 0.5.3; this release exists to archive the
  benchmark analysis code and source tables supporting the manuscript.

## 0.5.3 (2026-01-09)

### Added
- Zenodo upload/download progress indicator (TTY or `VCFCACHE_UPLOAD_PROGRESS=1`).
- Zenodo upload retries (3 attempts with backoff).
- Cache contig listing in `vcfcache annotate --requirements` (capped at 50 lines).
- GitHub Actions workflow to sync `WIKI.md` to the GitHub Wiki on main (`.github/workflows/wiki-sync.yml`).

### Changed
- `vcfcache list --inspect` now reuses `vcfcache annotate --requirements`.
- DOI downloads with `cache-build -o <dir>` now extract directly into the given directory (no extra `caches/`/`blueprints/` subdir).
- WIKI updated: moved performance model to the end, updated hit-rate guidance (60–80% for gnomAD), clarified custom-cohort cache strategy, and synced CLI reference.

### Fixed
- Zenodo metadata parsing uses `metadata` (not deprecated `blueprints`) and handles missing headers in download streams.
- Local `vcfcache list` alias formatting restored for directory names.

## 0.5.2 (2026-01-08)

### Added
- New `-r/--requirements` for `vcfcache annotate` to print cache requirements, validate tools, and show a fully substituted annotation command.
  - Uses `-y/--yaml` if provided, otherwise the cache’s `params.snapshot.yaml`.
- Local `vcfcache list` now reports variant counts for both blueprints and caches (via `bcftools index -n`).
- `vcfcache push` now verifies `.vcfcache_complete` with `completed: true` for blueprints and cache entries.
- Codecov patch coverage target set to 50% to prevent CI failures on small diffs.
- Zenodo metadata templates now include cache/blueprint alias keywords and a wiki link.

### Changed
- Renamed `--show-command` to `--requirements` and expanded output to explain cache YAMLs, required params, and tool checks.
- Local `vcfcache list` shows actual directory sizes (blueprints: `blueprint/`, caches: `cache/`) instead of a small file subset.
- `vcfcache push` now uses `--metadata` for Zenodo metadata, confirms upload contents, and supports blueprint-only uploads from a base dir or cache+blueprint uploads from a specific cache dir.
- Release process simplified and documented in `RELEASE.md`; `scripts/release.sh` is deprecated.
- README/WIKI streamlined and expanded with container-first quick start and a clear “start with `--requirements`” workflow.
- Zenodo metadata templates refreshed for gnomAD v4.1 cache uploads; older metadata placeholders removed.
- `vcfcache list` now prefers Zenodo record titles over alias-derived titles when available.
- `vcfcache list --debug` includes `--debug` in the download hints.
- `blueprint-init --doi` now defaults to `VCFCACHE_DIR/blueprints` when `-o` is not explicitly set.

### Fixed
- `git_commit` now falls back to `VCFCACHE_GIT_COMMIT`/`GIT_COMMIT` or `unknown` when running outside a git repo.
- Tests updated for `.vcfcache_complete` requirements and `--requirements` output.
- Zenodo record parsing now reads `metadata` instead of the deprecated `blueprints` field.
- `tar_cache_subset` now preserves root-level files (e.g., `.vcfcache_complete`) in uploaded tarballs.

## 0.5.1 (2026-01-07)

### Fixed
- CI: use `python -m vcfcache.cli` in compare CLI integration test to avoid PATH dependency.

## 0.5.0 (2026-01-07)

### Added
- Enforced genome build metadata in configuration:
  - `genome_build` is now required in both `params.yaml` and `annotation.yaml`
  - Workflow startup logs the genome build from both configs
  - Mismatched genome builds now fail fast
- `vcfcache compare` now captures run timestamps and thread counts from snapshots/completion flags
- Added `--no-stats` to disable stats/log output from `vcfcache annotate`

### Changed
- **BREAKING:** Removed all contig renaming/variant-generation support.
  - The `--generate-contig-variants` option is removed.
  - Annotation now logs contig overlap at startup and fails if there is no overlap.
- **BREAKING:** `vcfcache annotate` now writes directly to an output BCF file instead of creating an output directory.
  - Use `--stats-dir` to store workflow logs/auxiliary files under `<input_basename>_vcstats`.
  - Use `-` or `stdout` to stream output to stdout.
  - Any tooling or scripts that expected an output directory now need to pass a file path (e.g., `sample_vc.bcf`).
- `--stats-dir` now always uses the input basename (`<input_basename>_vcstats`) for the stats directory name
- `vcfcache compare` output reformatted with structured sections and a summary table
- `vcfcache compare` reports two rates (end-to-end output throughput and tool-step throughput)
- `vcfcache compare` now reports extra params only when they differ between runs (with values)
- Deprecated `scripts/release.sh` and simplified release steps in `RELEASE.md`
- CI workflow now runs on both tag pushes and main branch pushes (for codecov badge updates)
- Dockerfile optimizations: moved tests to test stage only, added pip cache mounts for faster builds

### Fixed
- Contig overlap is now reported on every cached annotation run and no-overlap failures are surfaced early.
- Fixed `AttributeError: 'Namespace' object has no attribute 'verbose'` when running `vcfcache compare` command
  - Added missing parent parser to compare command to inherit `--verbose`, `--quiet`, and `--debug` flags
- Enhanced `vcfcache compare` to show detailed timing breakdown similar to old benchmark mode
  - Now displays detailed step-by-step timings for each bcftools command in both cached and uncached runs
  - Shows comprehensive summary with total time, speedup factor, time saved (in seconds, minutes, and hours)
  - Improved workflow.log parsing to correctly extract "Workflow completed successfully in X.Xs" timing
  - Human-readable time formatting (e.g., "1h 23m 45.6s" or "12m 34.5s")
  - **NEW:** Displays genome_build and threads from params.snapshot.yaml for both runs
  - **NEW:** Counts and compares total variants in output files using `bcftools index -n`
  - **NEW:** Shows both variant count comparison and MD5 checksum verification
  - Removed warning about comparing runs in same mode (useful for comparing different caches)
  - Added comprehensive test suite for compare command (`tests/test_compare.py`) with 16 tests

## 0.4.1 (2026-01-06)

### Added
- Added formal YAML schema validation system (`vcfcache/utils/schemas.py`)
  - `ParamsYAMLSchema` class validates params.yaml structure with required/optional/forbidden fields
  - `AnnotationYAMLSchema` class validates annotation.yaml structure with required/optional/forbidden fields
  - Schema validation integrated into workflow loading with clear error messages
  - Detects when wrong YAML file type is provided (e.g., annotation.yaml passed to `-y` flag)
- Added comprehensive schema validation test suite (`tests/test_schemas.py`) with 23 tests covering all validation scenarios
- Added informative message when `vcfcache annotate` uses default params.snapshot.yaml from cache (when `-y` not provided)
- Added `threads` as required field in params.yaml (must be integer >= 1)
- Required fields in params.yaml: `annotation_tool_cmd`, `bcftools_cmd`, `temp_dir`, `threads`, `optional_checks`
- Required fields in annotation.yaml: `annotation_cmd`, `must_contain_info_tag`, `required_tool_version`, `optional_checks`

### Changed
- Moved `threads` configuration from CLI option (`-t/--threads`) to required field in params.yaml
  - Removed `-t/--threads` from `blueprint-init`, `blueprint-extend`, and `cache-build` commands
  - Auto-generated params files now include `threads: 1` as default
  - Ensures consistent configuration through params.yaml with schema validation
- Updated `-a` help text in `vcfcache annotate` to clarify it requires specific cache directory, not cache root
- Updated `-y` help text to explicitly mention default behavior (uses cache's params.snapshot.yaml if not provided)

### Fixed
- Fixed bug where accidentally providing annotation.yaml via `-y` flag (instead of params.yaml) would cause uncached annotation to run without proper validation
- Schema validation now provides helpful error messages when wrong YAML type is detected (e.g., "Did you accidentally provide annotation.yaml instead of params.yaml?")
- Fixed test fixtures in `test_contig_mismatches.py` to include all required schema fields for params.yaml and annotation.yaml

## 0.4.0 (2026-01-05)

### Added
- Added detailed timing breakdown to `blueprint-init`, `blueprint-extend`, `cache-build`, and `annotate` commands when `--debug` flag is provided (similar to `demo --smoke-test` output)
- Added comprehensive performance model documentation to WIKI.md explaining runtime efficiency, cache lookup mechanics, and expected speed-ups (2-10× for typical samples with 60-90% cache hits)
- Added brief performance summary to README.md with link to detailed model
- Added caveat section explaining when caching provides less benefit (small datasets, fast pipelines)
- Added troubleshooting note about VEP non-deterministic output in recent versions (ensembl-vep#1959)

### Changed
- Simplified `list` command interface:
  - Removed `vcfcache caches` and `vcfcache blueprints` convenience aliases (use `vcfcache list caches` and `vcfcache list blueprints` instead)
  - Made selector (`blueprints`/`caches`) a required positional argument
  - Simplified options: `--local [PATH]` now optionally takes a path directly
- Improved `demo` command help text to clearly distinguish smoke test mode vs benchmark mode
- `vcfcache demo` and `vcfcache list` now show compressed help when run without required arguments (full help available with `--help`)
- Updated all documentation to reflect new CLI interface and performance model

## 0.4.0b2 (2025-12-16)

### Added
- Added `vcfcache caches` / `vcfcache blueprints` shortcuts and `--local` listing (with optional `--path`) to discover locally available items.
- Added `vcfcache list --inspect <path-or-alias>` to show cache details and the exact `${params.*}` keys required by `annotation.yaml`.
- Improved Zenodo discovery output: formatted cache titles from alias keywords and ignored placeholder records smaller than 1MB.
- Added `-o/--output` to `vcfcache cache-build --doi ...` to control the download base directory per command.
- Added helper script to extract release notes from `CHANGELOG.md` (`scripts/release_notes_from_changelog.py`) and use it for GitHub Releases.

### Changed
- Overhauled user documentation (`WIKI.md`) into a walkthrough + complete CLI reference and clarified genome-agnostic support.
- Simplified GitHub Actions to a single tag-triggered CI workflow (no automated release/publish workflows).
- Updated Docker documentation and local build docs to reflect the current single runtime image (`docker/Dockerfile.vcfcache`).

### Fixed
- Made MD5 computation pure Python (no external `md5sum` dependency) for portability.
- Improved Zenodo sandbox integration test isolation (avoid interference from global `VCFCACHE_DIR`).
- Hardened CI builds: retry/fallback downloads for bcftools/htslib and cached the compiled toolchain to avoid rebuilding on every run.

## 0.4.0b2 (2025-12-16)

### Added
- Mainly adaptations in documentation and CI workflows to prepare for release.

## 0.4.0b1 (2025-12-15)

### Added
- Added tag-based GitHub Actions release workflow (`.github/workflows/release.yml`) to build/test, publish to (Test)PyPI, create GitHub Releases, and build/push Docker images.
- Updated `scripts/release.sh` to support PEP 440 pre-releases (e.g. `0.4.0b0`, `0.4.0rc1`) and mark GitHub releases as pre-release accordingly.
- Documented pre-release (beta/rc) guidance in `RELEASE.md`.

### Fixed
- Removed dependency on external `md5sum` binary by switching MD5 computation to pure Python (`hashlib`).
- Made Zenodo sandbox integration test robust to a globally set `VCFCACHE_DIR` by forcing an isolated cache dir under the test HOME.
- Fixed CI `PATH` handling so system tools remain available while still preferring the locally built `bcftools` binaries.
- Added retries/fallback URLs for downloading `bcftools`/`htslib` sources in GitHub Actions.
- Cached built `bcftools`/`htslib` in GitHub Actions to avoid recompiling on every run.
- Restricted CI to run only on `v*` tags (to avoid expensive builds on frequent pushes).

## 0.3.6 (2025-12-11)

### Fixed
- Fixed cache path resolution when using `vcfcache annotate -a <alias>` with downloaded caches
- Correctly locate `annotation.yaml` in extracted cache directory structure

## 0.3.5 (2025-12-11)

### Fixed
- Fixed packaging issue where `public_caches.yaml` was not included in PyPI wheel distribution
- Moved `public_caches.yaml` from project root to `vcfcache/` package directory to ensure proper installation
- `vcfcache list --public-caches` now works correctly when installed from PyPI

## 0.3.4 (2025-12-11)

### Added
- Added `--quiet/-q` flag to `vcfcache demo` command for minimal output
- Added automated release script (`scripts/release.sh`) with interactive prompts and smart version checking
- Added environment variable `VCFCACHE_BCFTOOLS` to override system bcftools location

### Changed
- Updated minimum bcftools requirement from 1.16 to 1.20 (for `--write-index` flag support)
- Improved bcftools error messages to mention override option

### Documentation
- Added bcftools configuration section to README.md, WIKI.md, and CLAUDE.md
- Updated RELEASE.md with automated release workflow

## 0.3.3 (2025-12-09)

### Added
- Extended `vcfcache demo` command with multiple modes:
  - `--smoke-test` flag for comprehensive testing of all 4 commands (blueprint-init, blueprint-extend, cache-build, annotate)
  - Benchmark mode (`-a <cache> --vcf <vcf> -y <params>`) for comparing cached vs uncached annotation performance
  - Benchmark mode shows detailed timing comparison, speedup calculation, and MD5 checksums of outputs
  - Demo command now shows help when invoked without arguments

### Changed
- Renamed internal `run_demo()` function to `run_smoke_test()` for clarity

### Fixed
- Fixed version lookup to handle uninstalled package (fallback to `__version__` from `__init__.py`)
- Fixed argparse conflict with parent parser arguments

## 0.3.2 (2025-12-09)

### Added
- Added demo 

## 0.3.1 (2025-12-09)

### Added
- Added zenodo as cache store
- Removed fat batteries included docker images in favor of relying on external annotation pipelines
- Removed nextflow

## 0.3.0 (2025-12-03)

### Added
- Comprehensive testing infrastructure with scenario-aware tests (vanilla, blueprint, annotated)
- Detailed testing documentation in `tests/README.md`
- Annotation workflow integration tests for all three scenarios
- Benchmark scripts for performance testing on BCF subsets (`tests/run_benchmarks_gnomad.sh`)
- Support for temporary output directories in benchmark scripts
- Dev dependencies (`pytest`, testing tools) to blueprint Docker images via `Dockerfile.cache`

### Changed
- None

### Deprecated
- None

### Removed
- None

### Fixed
- AF (allele frequency) threshold calculation in Docker build scripts - fixed octal interpretation bug where `af010` was incorrectly parsed as octal (8) instead of decimal (10)
- AF threshold display now correctly shows 0.01 for `af001` (1%) and 0.10 for `af010` (10%)
- Blueprint test path expectations - tests now correctly expect `cache_dir/cache/annotation_name` structure instead of incorrectly assuming `cache_dir/db/cache/annotation_name` (the `/db` layer only exists in Docker images, not in directly created caches)

### Security
- None

## 0.2.0 (2025-05-09)

### Added
- Complete rewrite including documentation and examples.
 
### Changed
- None

### Deprecated
- None

### Removed
- None

### Fixed
- None

### Security
- None

## 0.1.0 (2024-04-09)

### Added
- First release
 
### Changed
- None

### Deprecated
- None

### Removed
- None

### Fixed
- None

### Security
- None
