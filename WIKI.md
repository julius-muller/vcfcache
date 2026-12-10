# VCFcache Wiki

The central correctness, compatibility, and performance objectives are defined
in [PROJECT_GOALS.md](PROJECT_GOALS.md).

User-facing documentation for building and using VCFcache. This page is intentionally “walkthrough style”: each section includes enough context to be understood on its own.

---

## Table of Contents
1. What VCFcache does
2. Quick Start
3. Key concepts (Blueprint vs Cache)
4. Finding caches (Zenodo + local)
5. Inspecting a cache (what params does it require?)
6. Building your own cache (end-to-end)
7. Using a cache to annotate samples
8. Configuration reference (`params.yaml` + `annotation.yaml`)
9. Docker usage
10. CLI reference (all commands & flags)
11. Performance model (runtime efficiency)
12. Troubleshooting

---

## 1) What VCFcache does

VCFcache accelerates variant annotation by caching annotation results for variants that are seen often (typically from a population dataset such as gnomAD). Instead of re-running the annotation tool for those variants on every sample, VCFcache reuses the cached annotations and only runs the annotation tool for variants that are not found in the cache.

VCFcache is genome-agnostic: you can use it for human, mouse, plants, or any model organism, as long as the blueprint/caches and your samples use compatible reference builds and contig naming (and your annotation pipeline is configured accordingly).

The workflow is:
1. Create a **blueprint** (a normalized, deduplicated list of variants).
2. Annotate the blueprint once to create an annotated **cache**.
3. Annotate samples by doing “cache lookup + annotate leftovers”.

### Design choices (benefits and trade-offs)

- **Tool-agnostic annotation**: the annotation step is defined by an `annotation.yaml` “recipe” that can call VEP or any other annotator you can run as a shell pipeline.
- **Reproducibility by construction**: caches store the immutable recipe (`annotation.yaml`) and a snapshot of the machine-specific parameters used (`params.snapshot.yaml`).
- **Fast runtime, predictable costs**: heavy work happens once during cache creation; per-sample runtime scales with novelty.

Trade-off:
- A cache is only valid for the exact annotation recipe/tooling it was built with (same semantics and compatible tool versions).

### Requirements and constraints

* **Reference build must match** (e.g., GRCh37 vs GRCh38). Cache hits require matching contigs and coordinates.
* **Contig naming must match** (e.g., `chr1` vs `1`). Convert contigs at the boundary if needed.
* **BCF I/O:** VCFcache operates on BCF; use `bcftools view` to bridge tools that only read/write VCF.
* **Recipe compatibility:** cached annotations are only valid for the same annotation recipe/tool version used to create the cache.

---

## 2) Quick Start

This section is for “I want to see it work” with minimal setup.

### Install (pip)

Requires Python 3.11+ and `bcftools >= 1.20`.
```bash
uv pip install vcfcache
vcfcache --help
```

### Install from source (development)

For development with tests:
```bash
git clone https://github.com/julius-muller/vcfcache.git
cd vcfcache
uv venv .venv && source .venv/bin/activate
uv pip install -e ".[dev]"
python -m pytest tests -q
vcfcache --help
```

### Use Docker + a public cache (fastest)

The Docker image includes `bcftools`, so no host install is required.
```bash
docker pull ghcr.io/julius-muller/vcfcache:latest
docker run --rm -v ~/.cache/vcfcache:/root/.cache/vcfcache ghcr.io/julius-muller/vcfcache:latest \
  cache-build --doi 10.5281/zenodo.24494416
docker run --rm -v ~/.cache/vcfcache:/root/.cache/vcfcache ghcr.io/julius-muller/vcfcache:latest \
  annotate --requirements -a /root/.cache/vcfcache/caches/gnomad_v4.1_GRCh38_joint_af001/cache/vep116.3_e
```
The annotator that handles the cache misses (here VEP 116.3) must be callable from inside the
container; `annotation_tool_cmd` in `params.yaml` can point to a mounted installation or wrapper.

If you don't know what caches exist yet, use:
```bash
vcfcache list caches
```

Note: Run `vcfcache demo` without arguments to see available demo modes.

---

## 3) Key concepts (Blueprint vs Cache)

This section explains what you will see on disk and what each thing is used for.

### Blueprint (the variant set)

A blueprint is the canonical list of variants you want to cache. It removes sample genotypes and standardizes variant representation so the cache lookup is stable and repeatable. You build it once from a population callset, and optionally extend it later.

Location:
`<cache_root>/blueprint/vcfcache.bcf(.csi)`

### Cache (the annotated blueprint)

A cache is an annotated blueprint. A single blueprint can have multiple caches (e.g., VEP “basic”, VEP “everything”, SnpEff, custom pipelines). Each cache is stored under a distinct `annotation_name`.

Location:
`<cache_root>/cache/<annotation_name>/vcfcache_annotated.bcf(.csi)`

### Cache root layout

```
<cache_root>/
├── blueprint/
│   ├── vcfcache.bcf(.csi)
│   └── sources.info
├── cache/
│   └── <annotation_name>/
│       ├── vcfcache_annotated.bcf(.csi)
│       ├── annotation.yaml
│       └── params.snapshot.yaml
└── work/ (temp, safe to delete)
```

Why the extra files in `cache/<annotation_name>/`?
- `annotation.yaml` is the immutable recipe that defines how annotation was produced.
- `params.snapshot.yaml` is the resolved parameter set used when building the cache (paths/tool commands/etc).

---

## 4) Finding caches (Zenodo + local)

This section covers how to discover available caches and where downloads are stored.

### List public items (Zenodo)

```bash
vcfcache list caches
vcfcache list blueprints
```

You can filter the public list:
```bash
vcfcache list caches --genome GRCh37 --source gnomad
```

### Published caches

Each cache archive includes its blueprint. Download one with `vcfcache cache-build --doi <DOI>`;
`vcfcache annotate --requirements -a <cache_dir>` then shows the tool version and params it needs.

| Genome | gnomAD v4.1 joint blueprint | Annotation | DOI |
|---|---|---|---|
| GRCh38 | AF ≥ 1% (18.9 M sites) | Ensembl VEP 116.3 `--everything --hgvsg` | [10.5281/zenodo.24494416](https://doi.org/10.5281/zenodo.24494416) |
| GRCh38 | AF ≥ 1% (18.9 M sites) | fastVEP 0.5.0 core (`--hgvs`, no supplementary sources) | [10.5281/zenodo.24494082](https://doi.org/10.5281/zenodo.24494082) |
| GRCh38 | AF ≥ 1% | Ensembl VEP 115.2 `--everything` | [10.5281/zenodo.18190046](https://doi.org/10.5281/zenodo.18190046) |
| GRCh38 | AF ≥ 10% | Ensembl VEP 115.2 `--everything` | [10.5281/zenodo.18189447](https://doi.org/10.5281/zenodo.18189447) |
| GRCh37 (lifted from GRCh38) | AF ≥ 1% | Ensembl VEP 115.2 `--everything` | [10.5281/zenodo.18189348](https://doi.org/10.5281/zenodo.18189348) |
| GRCh37 (lifted from GRCh38) | AF ≥ 10% | Ensembl VEP 115.2 `--everything` | [10.5281/zenodo.18189051](https://doi.org/10.5281/zenodo.18189051) |

Measured whole-genome speed-ups of the 116.3 and fastVEP caches are in their Zenodo descriptions
(VEP 116.3: 11.0x; fastVEP core: 1.7x, on one 4.6 M-variant genome).

Zenodo sandbox (useful for testing uploads) is selected with `--debug`:
```bash
vcfcache list caches --debug
```

### Sharing and discovery notes (Zenodo)

- If you maintain a cache for your team or project, **publishing it to Zenodo** is a convenient way to share it: it gives you a DOI, versioning, and a stable download endpoint.
- Public discovery via `vcfcache list caches` works by searching Zenodo records with keywords (`vcfcache` + `cache`/`blueprint` + other keywords like genome/source/tool). When you upload via `vcfcache push`, VCFcache automatically adds the keywords needed for later discovery.

### Where downloads are stored (`VCFCACHE_DIR`)

When VCFcache downloads a public cache/blueprint, it extracts it under a base directory:
- default: `~/.cache/vcfcache`
- override: `VCFCACHE_DIR=/path/to/large/disk`

```bash
export VCFCACHE_DIR=/data/vcfcache
vcfcache list caches
```

### List local items (what you already downloaded/built)

List local caches/blueprints in the default base directory:
```bash
vcfcache list caches --local
vcfcache list blueprints --local
```

Or point to a custom directory:
```bash
vcfcache list caches --local /data/vcfcache
```

---

## 5) Inspecting a cache (what params does it require?)

Caches depend on their `annotation.yaml` recipe, which can reference `${params.*}` keys that must exist in your `params.yaml` at runtime (or be compatible with the stored snapshot).

Use `vcfcache annotate --requirements` to see:
- constraints from `annotation.yaml` (e.g., required tool version, required INFO tag)
- which `${params.*}` keys are referenced by the recipe
- which values are present in `params.snapshot.yaml`
- a fully substituted annotation command and basic tool checks

Inspect either the cache root or a specific annotation directory:
```bash
vcfcache annotate --requirements -a /path/to/cache_root
vcfcache annotate --requirements -a /path/to/cache_root/cache/<annotation_name>
```

`vcfcache list --inspect` is now just a thin wrapper around `vcfcache annotate --requirements`.

---

## 6) Building your own cache (end-to-end)

Most users start from a **downloaded blueprint** (fast and reproducible), then build a cache with their own annotation recipe.  
Creating a blueprint from scratch gives maximum control but requires you to curate a population file and can change which variants are cached.

### Prerequisites

- `bcftools >= 1.20`.
- An annotation tool/pipeline you can run non-interactively (VEP is a common choice).

### Step 1: Create a blueprint

This creates `<output>/blueprint/vcfcache.bcf` from your population file:
```bash
vcfcache blueprint-init \
  --vcf input.bcf \
  --output ./cache_root \
  -y params.yaml \
  --force
```

You can also start from a public blueprint DOI (no local input required):
```bash
vcfcache blueprint-init --doi <DOI> -o ./cache_root
```

If you want multiallelic splitting during blueprint creation:
```bash
vcfcache blueprint-init --vcf input.bcf --output ./cache_root -y params.yaml --normalize --force
```

### Step 2 (optional): Extend the blueprint

Use this when you have additional population VCF/BCF files and want to merge them into the same blueprint:
```bash
vcfcache blueprint-extend --db ./cache_root --vcf extra.bcf -y params.yaml
```

### Step 3: Build an annotated cache from the blueprint

`cache-build` runs the annotation recipe on the blueprint once and writes a new cache under `cache/<name>/`:
```bash
vcfcache cache-build \
  --db ./cache_root \
  --name vep_basic \
  -a annotation.yaml \
  -y params.yaml \
  --force
```

What gets stored (per cache):
- `vcfcache_annotated.bcf(.csi)` - annotated blueprint
- `annotation.yaml` - recipe (copied, treated as immutable)
- `params.snapshot.yaml` - params snapshot used to build the cache

### Step 4 (optional): Share your cache via Zenodo (upload)

If you want to share your blueprint or cache with collaborators (or publish it publicly), you can upload the directory to Zenodo.

Prerequisites:
- Set `ZENODO_TOKEN` (production) or `ZENODO_SANDBOX_TOKEN` (sandbox).
- Start with the sandbox for testing: published Zenodo records cannot be deleted (only versioned).

Upload a cache root directory (auto-detects blueprint vs cache):
```bash
export ZENODO_SANDBOX_TOKEN=...
vcfcache push --cache-dir ./cache_root --test --publish
```

For production:
```bash
export ZENODO_TOKEN=...
vcfcache push --cache-dir ./cache_root --publish
```

After publishing, VCFcache prints a DOI. Others can download it by DOI:
```bash
vcfcache cache-build --doi <DOI>
```

Tip:
- Use `--metadata <file>` to set a nicer Zenodo title/description/creators/keywords.
- Use `--test` for sandbox uploads; use `--debug` for sandbox listing/downloading.

### Alternative: download a pre-built cache by DOI

If you already have a DOI for a pre-built cache, you can download/extract it without setting any environment variables:
```bash
vcfcache cache-build --doi <DOI> -o /data/vcfcache
```

---

## 7) Using a cache to annotate samples

This section covers how to annotate a sample file once you have a cache.

### Annotate with a public cache

Download it once by DOI; `-a` then takes its annotation directory:
```bash
vcfcache cache-build --doi 10.5281/zenodo.24494416
vcfcache annotate \
  -a ~/.cache/vcfcache/caches/gnomad_v4.1_GRCh38_joint_af001/cache/vep116.3_e \
  -y params.yaml \
  --vcf sample.bcf \
  --output sample_vc.bcf \
  --stats-dir outdir
```

### Annotate via a local cache directory

`-a` must point to the **annotation directory** (the one containing `annotation.yaml` and `vcfcache_annotated.bcf`).
Start with `--requirements`: it explains what tool and parameters the cache expects, and validates tool versions.
```bash
vcfcache annotate -a /path/to/cache_root/cache/<annotation_name> --requirements
vcfcache annotate \
  -a /path/to/cache_root/cache/<annotation_name> \
  --vcf sample.bcf \
  --output sample_vc.bcf \
  --stats-dir outdir \
  --force
```

### Useful annotate options

- Print cache requirements and validate your environment (does not run annotation).  
  If `-y/--yaml` is provided, it checks that file; otherwise it uses the cache’s `params.snapshot.yaml`:
  ```bash
  vcfcache annotate -a /path/to/cache_root/cache/<annotation_name> --requirements
  vcfcache annotate -a /path/to/cache_root/cache/<annotation_name> --requirements -y params.yaml
  ```
- Run an uncached annotation pass (useful for benchmarking/debugging):
  ```bash
  vcfcache annotate -a /path/to/cache_root/cache/<annotation_name> --vcf sample.bcf --output sample_vc.bcf --stats-dir outdir --uncached --force
  ```
- Convert output to Parquet (for downstream querying):
  ```bash
- All input records are retained. The old `--preserve-unannotated` flag is a deprecated no-op.

### Input-preserving annotation

Both cached and direct annotation use the supplied sorted, indexed VCF/BCF
without splitting, left-aligning, removing `ALT=*`, or rewriting a prepared copy.
Input files and indexes are never modified. The removed sample-splitting option
is no longer necessary. Optional blueprint-generation `--normalize` remains
available and does not apply to sample annotation.

Cache reuse requires exact biallelic allele matches. Unsplit multiallelic records
are sent intact to the recipe, avoiding partial-ALT hits and incorrect
allele-number annotations. Different representations may lower the hit rate;
users may prepare their data upstream if desired.

Recipes must retain every record with unchanged variant identity, ID, quality,
filter and FORMAT/sample data. Annotation INFO fields may change. Unannotated
records are retained; a recipe that filters or splits records fails before the
deliverable is replaced. Duplicate variant keys use direct annotation because
VCF-to-VCF pairing is one-to-one; this bypass is explicit in run statistics.
Inputs must already be sorted/indexable; no assembly or contig-name conversion
is performed. Light statistics leave the annotated-record count unknown rather
than assuming that every retained record has an annotation.

VCFcache does not modify the annotation logic of your recipe:

* For **cache hits**, it reuses the stored annotations from the cache.
* For **cache misses**, it runs your `annotation.yaml` command.

To validate equivalence for your environment and options, run a small sample once with caching disabled (or using an empty cache), once with caching enabled, and compare outputs at the variant/INFO level using `bcftools` (and, if needed, normalized representations).

Practical recommendation:

* Start with a small VCF/BCF (e.g., a few thousand variants).
* Use a fixed reference build and deterministic tool settings.
* Compare post-processed outputs (normalized, sorted, same compression) rather than relying on byte-identical files.

---

## 8) Configuration reference (`params.yaml` + `annotation.yaml`)

VCFcache deliberately splits configuration into:
- `params.yaml`: environment/tool paths (site-specific, editable per machine)
- `annotation.yaml`: immutable recipe describing the annotation pipeline (cache-specific)

This separation is a key design choice: it lets you distribute caches safely while still allowing users to adapt paths/tool wrappers locally.

### `params.yaml` (tools/resources)

Example:
```yaml
bcftools_cmd: "bcftools"
annotation_tool_cmd: "vep"
tool_version_command: "vep | awk '/ensembl-vep/ {print $NF}'"
temp_dir: "/tmp"
threads: 1
genome_build: "GRCh38"
optional_checks: {}
```

### `annotation.yaml` (immutable recipe)

Complete VEP example (BCF in → VCF → VEP → BCF out):
```yaml
annotation_cmd: |
  ${params.bcftools_cmd} view -Ov ${INPUT_BCF} | \
  ${params.annotation_tool_cmd} --offline --cache --vcf \
    --dir_cache ${params.vep_cache} \
    --assembly ${params.genome_build} \
    --stats_file ${AUXILIARY_DIR}/vep_stats.html \
    -i stdin -o stdout | \
  ${params.bcftools_cmd} view -Ob -o ${OUTPUT_BCF} -W
must_contain_info_tag: CSQ
required_tool_version: "115.2"
genome_build: "GRCh38"
```

**Key conventions:**
* `${INPUT_BCF}` and `${OUTPUT_BCF}` are provided by VCFcache.
* Keep all tool options (plugins, custom files, flags) inside this command.
* If your command depends on local paths (FASTA, plugin data, cache dirs), put them in `params.yaml` and reference them as `${params.*}` here.

Variables you can use:
- `${INPUT_BCF}`, `${OUTPUT_BCF}`, `${AUXILIARY_DIR}`
- `${params.*}` (values from your `params.yaml`)

### From your existing command to `annotation.yaml`

The annotation.yaml defines your annotation pipeline **at cache-build time**. It is **immutable**: once baked into a cache, it cannot be changed without rebuilding.

#### Start with your existing command

Begin with the exact command you already run:

```bash
vep --offline --cache --vcf \
  --dir_cache /data/vep/cache \
  --plugin ExACpLI,/data/plugins/ExACpLI.tsv.gz \
  --assembly GRCh38 \
  -i my.vcf.gz -o my_annotated.vcf.gz
```

#### Adapt for VCFcache

Inside annotation.yaml, `${INPUT_BCF}` is always BCF (regardless of what format you provide at runtime). Since most annotation tools (like VEP) require VCF input, you need to convert it:

**Step 1**: Wrap for BCF↔VCF conversion:

```bash
# ▼ Convert BCF input to VCF for your tool
${params.bcftools_cmd} view -Ov ${INPUT_BCF} | \
  # ▼ Your existing VEP command (change files to stdin/stdout)
  ${params.annotation_tool_cmd} --offline --cache --vcf \  # ◄ Tool command (vep, docker run, etc.)
    --dir_cache /data/vep/cache \                          # ◄ Environment-specific path
    --plugin ExACpLI,/data/plugins/ExACpLI/ExACpLI.tsv.gz \ # ◄ Environment-specific path
    --assembly GRCh38 \
    -i stdin -o stdout | \                                 # ◄ Changed from -i/-o files
  # ▼ Convert VCF output back to BCF
  ${params.bcftools_cmd} view -Ob -o ${OUTPUT_BCF}
```

**What to change:**
- Replace `bcftools` → `${params.bcftools_cmd}`
- Replace `vep` → `${params.annotation_tool_cmd}` (allows docker, custom paths, etc.)
- Add `${params.bcftools_cmd} view -Ov ${INPUT_BCF} |` at the start (BCF → VCF)
- Add `| ${params.bcftools_cmd} view -Ob -o ${OUTPUT_BCF}` at the end (VCF → BCF)
- Change your tool's I/O from files to stdin/stdout
- Note which paths are environment-specific (marked with ◄)

**Step 2**: Final annotation.yaml with all substitutions:

```yaml
# annotation.yaml
annotation_cmd: |
  ${params.bcftools_cmd} view -Ov ${INPUT_BCF} | \
  ${params.annotation_tool_cmd} --offline --cache --vcf \
    --dir_cache ${params.vep_cache} \
    --plugin ExACpLI,${params.vep_plugins}/ExACpLI/ExACpLI.tsv.gz \
    --assembly GRCh38 \
    -i stdin -o stdout | \
  ${params.bcftools_cmd} view -Ob -o ${OUTPUT_BCF}

must_contain_info_tag: CSQ          # Required: VCFcache validates this tag exists
required_tool_version: "115.2"      # Required: VCFcache checks tool version match
genome_build: "GRCh38"              # Required: must match params.yaml
```

**Step 3**: Define environment-specific settings in params.yaml:

```yaml
# params.yaml
# Required fields:
genome_build: "GRCh38"              # Must match annotation.yaml
annotation_tool_cmd: "vep"          # Command to invoke annotation tool
bcftools_cmd: "bcftools"            # Command to invoke bcftools
temp_dir: "/tmp"                    # Directory for temporary files
threads: 8                          # Number of threads for bcftools

# Optional fields:
tool_version_command: "vep | awk '/ensembl-vep/ {print $NF}'"  # Command to check tool version (optional but recommended)

# Custom fields (for use in annotation.yaml):
vep_cache: "/data/vep/cache"        # Machine-specific path
vep_plugins: "/data/plugins"        # Machine-specific path
```

**About `tool_version_command`**: If provided, VCFcache runs this command and compares the output against `required_tool_version` in annotation.yaml. This validates that you have the correct tool version installed before annotating.

#### Key rules

**Required fields in annotation.yaml**:
- `annotation_cmd`: Shell command to annotate variants
- `must_contain_info_tag`: INFO tag to validate (e.g., `CSQ` for VEP)
- `required_tool_version`: Tool version string (e.g., `"115.2"`)
- `genome_build`: Reference build (e.g., `GRCh38`) — **must match params.yaml**

**Required fields in params.yaml**:
- `annotation_tool_cmd`: Command to invoke annotation tool
- `bcftools_cmd`: Command to invoke bcftools
- `temp_dir`: Directory for temporary files
- `threads`: Number of threads for bcftools operations
- `genome_build`: Reference build (e.g., `GRCh38`) — **must match annotation.yaml**

**VCFcache-provided variables** (always use these):
- `${INPUT_BCF}`: Path to input BCF that VCFcache provides (the variants to annotate)
- `${OUTPUT_BCF}`: Path where annotated BCF should be written
- `${AUXILIARY_DIR}`: Directory for side outputs (HTML reports, logs, stats files, etc.)

**Environment-specific substitution** (when to use `${params.*}`):
- **Only needed if** you will use the cache on different machines with different paths
- **If substituting, substitute these**: tool paths, data directories, plugin files, reference paths
- **Don't substitute** annotation logic: flags like `--offline`, `--cache`, plugin names

**Immutability**:
- **At annotate time**, you can only override `params.yaml` (via `-y`)
- The `annotation.yaml` is frozen in the cache
- To change annotation logic, you must rebuild the cache

### Capturing non-BCF outputs (`${AUXILIARY_DIR}` is required)

Many annotation tools can produce extra outputs besides the annotated BCF (HTML reports, JSON/TSV sidecars, warnings/stderr logs, summary stats, plugin outputs, etc.). VCFcache will **only keep those extra files** if your `annotation_cmd` writes them into `${AUXILIARY_DIR}`.

Important implications:
- Where it ends up: during `cache-build` it is stored inside the cache annotation directory (next to `vcfcache_annotated.bcf`); during `annotate` it is stored under your stats directory at `./<output_file>_vcstats/auxiliary/`.
- If you run the tool in Docker/Apptainer, ensure `${AUXILIARY_DIR}` is a path that exists **inside** the container (VCFcache creates it on the host and substitutes the path into the command). Your wrapper/command must actually write/copy outputs there.
- If the tool writes to the current working directory or to some internal temp directory, those files may be lost after the workflow finishes.
- If nothing is written to `${AUXILIARY_DIR}`, VCFcache removes the empty directory automatically.

Example (VEP-style outputs captured into `${AUXILIARY_DIR}`):
```yaml
annotation_cmd: |
  ${params.bcftools_cmd} view ${INPUT_BCF} -Ou | \
  ${params.annotation_tool_cmd} \
    --format vcf --vcf --offline \
    --stats_file ${AUXILIARY_DIR}/vep_stats.html \
    --warning_file ${AUXILIARY_DIR}/vep_warnings.txt \
    2> ${AUXILIARY_DIR}/vep_stderr.txt | \
  ${params.bcftools_cmd} view -o ${OUTPUT_BCF} -Ob -W
```

Practical tip:
- Use `vcfcache annotate --requirements -a <cache>` to see the exact `${params.*}` keys your cache requires and validate tool versions.

### bcftools requirement / override

VCFcache requires `bcftools >= 1.20`. If your system `bcftools` is too old, point VCFcache to a newer binary:
```bash
export VCFCACHE_BCFTOOLS=/path/to/bcftools-1.22
```

---

## 9) Docker usage

Docker is a convenient way to avoid installing `bcftools` on the host and to run VCFcache consistently across machines.

### Run the published image

```bash
docker pull ghcr.io/julius-muller/vcfcache:latest
docker run --rm ghcr.io/julius-muller/vcfcache:latest --help
```

### Build locally

```bash
docker build --target final -f docker/Dockerfile.vcfcache -t vcfcache:local .
```

---

## 11) Performance model (runtime efficiency)

VCFcache dramatically reduces per-sample annotation time by caching results for common variants and reusing them instead of re-computing each time. This section explains the runtime model and expected speed gains.

### How cache lookups work

Cache lookups are extremely fast – VCFcache uses bcftools/htslib to query a pre-indexed binary BCF cache file, so retrieving an annotation for a given variant is effectively a **constant-time operation**. Thanks to the BCF index, bcftools provides near-instant random access to any variant's data. Using binary BCF format instead of text VCF further reduces overhead (2-3× faster for queries).

In short: **looking up a cached annotation incurs minimal, constant cost regardless of cache size**, whereas annotating a variant from scratch is orders of magnitude slower.

### Why conventional annotation is slow

Conventional annotation pipelines (e.g., Ensembl VEP with plugins like SpliceAI, dbNSFP, or CADD) are **I/O bound, not compute bound**. They don't perform heavy calculations - they're essentially lookup engines that retrieve pre-computed scores and predictions from large external data files.

The bottleneck is **data access**: For each variant, the pipeline typically queries multiple large external files (tabix-indexed VCFs, BED files, BigWig tracks, database files, etc.). Each query involves:
- Seeking to the genomic position in a large file
- Decompressing data blocks (for bgzipped files)
- Parsing the relevant records
- Often querying wide genomic intervals or scanning multiple resources

Even though the annotation tool itself is fast, **pulling data from many large files is slow**. The algorithms behind tools like tabix and BigWig are optimized for one-off lookups (as in genome browsers) but not for processing thousands of sequential queries in batch. Each per-variant query is handled as an independent search, repeating the same I/O operations over and over.

**Example**: If a variant requires data from 5 different external files (e.g., VEP cache, dbNSFP, CADD, SpliceAI, conservation scores), and each file access takes 2 seconds due to file size and I/O, that's 10 seconds per variant - but the actual computation is negligible.

### Runtime model variables

Let us define a few variables to formalize the runtime for a given sample:

- **N** – number of variants in the sample
- **f** – fraction of variants that hit the cache (cache hit rate, typically 0.60-0.80 for gnomAD-based caches)
- **t_ann** – average time to fully annotate one variant without caching (per-variant annotation time)
- **t_lookup** – time to fetch one variant's annotation from cache (very small: ~0.001-0.01s)
- **t_overhead** – one-time fixed overhead for preparing the job and intersecting with cache

### Runtime comparison

**Baseline (no cache)**: All variants annotated from scratch
```
T_baseline = N × t_ann
```

**With VCFcache**: Cached variants handled much faster
```
T_cached = t_overhead + (f × N × t_lookup) + ((1-f) × N × t_ann)
```

Because cache lookup is extremely fast (t_lookup ≪ t_ann), this simplifies to:
```
T_cached ≈ t_overhead + (1-f) × N × t_ann
```

For negligible overhead:
```
T_cached ≈ (1-f) × N × t_ann
```

### Expected speed-up

The speed-up factor is:
```
Speed-up ≈ T_baseline / T_cached ≈ 1 / (1-f)
```

**Practical examples**:
- **f = 0.80** (80% cache hits) → **~5× faster**
- **f = 0.90** (90% cache hits) → **~10× faster**
- **f = 0.95** (95% cache hits) → **~20× faster**

In practice, a whole genome finds about 92% of its variants in the gnomAD AF ≥ 1% blueprint (18.9 M sites) and about 97% in a cohort cache (that blueprint plus the sites of other samples from the same population). How close the speed-up comes to 1/(1-f) depends on the annotator; see [Measured whole-genome speed-ups](#measured-whole-genome-speed-ups).

To maximize speed‑ups for your own cohort, build a **custom cache**:
- Take the intersection of a handful of representative samples (e.g., 5).
- Start from a standard gnomAD blueprint.
- Run `blueprint-extend` with the cohort intersection, then annotate the blueprint into a cache.
This increases cache hit rates significantly.

### Impact of pipeline complexity

The benefit of caching **grows with pipeline complexity**. As the annotation pipeline incorporates more resource-intensive analyses (e.g., SpliceAI splice predictions or deep-learning scores), the average annotation time t_ann per variant increases, making the baseline runtime grow linearly.

However, **cache lookup time (t_lookup) and overhead (t_overhead) remain flat** regardless of pipeline complexity. No matter how many annotations are in the pipeline, fetching a cached result is still just a quick indexed lookup.

Therefore: **the more complex (and slow) the annotation pipeline, the more advantageous caching becomes**.

### Measured whole-genome speed-ups

40 whole genomes (20 KPGP, 20 SGDP; GRCh38; 4.5-6.2 M variants), vcfcache 0.6.0,
one run per cache on an exclusive 16-core node (Intel Broadwell), annotators with
8 threads or forks, eleven annotation sources (ClinVar, gnomAD exomes with ten
populations, dbSNP, SpliceAI, REVEL, AlphaMissense, PhyloP, pLI, LoFtool, GWAS
catalog and two custom tracks of about 95 M rows; SnpEff: the eight VCF sources
through SnpSift). Median speed-up over the 40 genomes; misses median 7.6%
(5.3-21%) with the gnomAD AF ≥ 1% cache, 5.1% with the cohort cache, 0% on rerun:

| Annotator | Direct | gnomAD AF ≥ 1% cache | Cohort cache | Rerun |
|---|---|---|---|---|
| Ensembl VEP 116.3 | 14,558 s | 12.2x | 15.8x | 243x |
| SnpEff 5.4c | 5,984 s | 8.0x | 9.3x | 54x |
| vep-rs 0.5.0 | 2,818 s | 6.9x | 8.6x | 56x |
| fastVEP 0.5.0, misses at 1 kb | 692 s | 3.55x | 3.64x | 11.1x |
| fastVEP 0.5.0, misses at 65 kb | 692 s | 1.95x | 1.80x | 11.1x |

Outputs equal direct annotation record for record, except for the Ensembl VEP
`HGNC_ID` issue described under [Known issues](#known-issues-with-annotation-tools)
and the order of INFO tags in SnpEff output. The slower the annotator per variant,
the closer the speed-up comes to the ideal D / (R + m·D), where D is the direct
time, R the rerun time and m the miss fraction: Ensembl VEP reaches 97% of it,
vep-rs 64%, SnpEff 75% and fastVEP 58% (with 1 kb sources for the misses).
Data, tables and figures, including a second CPU generation and scaling with
cores and memory, are in [`benchmarks/`](benchmarks/README.md).

### Annotators that read sources in blocks (fastVEP)

The rule above holds when an annotator pays for its sources per variant, as
Ensembl VEP and vep-rs do with tabix lookups. Some annotators instead read a
source in blocks. fastVEP stores each source (`.osa2`) in blocks of
`2^chunk-bits` bases and advises 65 kb blocks (`sa-build --chunk-bits 16`).
That suits dense input, where every block serves many variants. The variants
vcfcache sends to the annotator are few but spread over the whole genome. With
65 kb blocks they still open nearly every block of every dense source (GERP,
1000 Genomes, conservation scores, genome-wide prediction tracks), so the cached
run pays almost the full source cost for a small share of the variants, and
adding a dense source can even lower the speed-up.

The remedy is a second copy of the same sources in 1 kb blocks
(`--chunk-bits 10`) for the cache misses. The output is identical, because block
width changes how fastVEP reads a source, not what it returns. Whole genomes,
fastVEP 0.5.0, 3 samples:

| Cache | Sources | Misses at 65 kb | at 4 kb | at 1 kb |
|---|---|---|---|---|
| gnomAD AF >= 1% | 11 | 2.03x | 2.52x | 3.26x |
| gnomAD AF >= 1% | 15 | 1.80x | 2.38x | 3.37x |
| cohort | 11 | 1.73x | 3.40x | 4.23x |
| cohort | 15 | 1.64x | 3.48x | 4.30x |

At 1 kb every added source raises the speed-up. Narrower blocks are slower
again (512 bp 20-35% slower than 1 kb, 256 bp about twice as slow).

The 1 kb copy is for the misses only. Dense input reads it more slowly (a whole
genome annotated directly: 676 s at 65 kb vs 922 s at 1 kb with 11 sources;
992 vs 1,428 s with 15), and so does a cache build. Its larger indexes also add
about 10-15 s to every run, which pays off when the misses are spread over the
genome. Use it for genomes and exomes (exomes, cohort cache: 4.1-5.0x with the
misses at 1 kb vs 3.4-3.5x at 65 kb), not for panels or single chromosomes (an
ACMG panel of about 250 variants: 1.1-1.2x at 65 kb, 0.3-0.4x at 1 kb).

The recipe `vcfcache/recipes/grch38_fastvep0.5` puts the source folder in
`params.yaml` (`${params.sa_dir}`), so the cache is built from the 65 kb sources
and genomes and exomes are annotated with `params.annotate.yaml`, which points to
the 1 kb sources.

vep-rs, which looks sources up per variant, needs no such setting: with four
more sources its direct time doubles (about 2,900 to 6,300 s) and the speed-up
rises slightly (gnomAD AF >= 1% cache 6.3-6.6x to 6.5-6.7x, cohort cache
11.5-12.3x to 12.8-14.0x).

### Scalability: cache size independence

Cache lookup performance is **independent of cache size**. A cache with ten million variants can be queried just as quickly as a cache with ten thousand variants. Each lookup is a direct index access (like a dictionary lookup by position) with negligible cost.

This ensures vcfcache remains scalable – you can build very comprehensive caches covering broad population datasets without worrying about slowing down per-variant lookup performance. **Each sample's runtime scales primarily with the novelty of its variants, not with the size of the cache**.

### Contig naming considerations

VCFcache requires **matching contig naming** between your cache and input samples. For example, if your cache uses `chr1`, `chr2`, etc., your samples must also use `chr1`, `chr2`, etc. Mixing naming conventions (e.g., cache with `chr1` and sample with `1`) will result in an error. At annotation start, vcfcache reports the contig overlap and fails fast if there is no overlap.

### Genome build compatibility

The genome build must be explicitly set in both `params.yaml` and `annotation.yaml` (e.g., `GRCh38`, `GRCh37`). VCFcache validates that these values match and logs the genome build during workflow startup.

### When caching provides less benefit

For **very small datasets** or **very simple annotation pipelines**, the fixed overhead (t_overhead) may dominate the runtime, reducing or eliminating speed gains. Specifically:

- **Small N** (few variants): If your sample has only dozens or hundreds of variants, the overhead of setting up the caching workflow may be comparable to just annotating them directly
- **Simple pipelines with minimal data access** (small t_ann): If your annotation pipeline only adds a few basic fields without accessing large external data sources (e.g., VEP without any plugins, or simple dbSNP ID lookups), there's less data access cost to save. The benefit of caching grows with the number and size of external data sources your pipeline accesses (BigWig files, large tabix-indexed databases, VEP plugins like SpliceAI/dbNSFP/CADD, etc.)
- **Testing with tiny datasets**: If you're testing vcfcache with a small test VCF, you may not see significant speed-ups and might even observe slower performance due to overhead

**Key insight**: Annotation pipelines are essentially lookup engines - they don't do heavy computation, they access data from large external files. The per-variant time (t_ann) is dominated by I/O cost: seeking through BigWig files, querying tabix-indexed VCFs, loading plugin data, etc. Even if it takes 10 seconds to pull all the required data for a single variant from various large files, fetching that same pre-computed result from the cache takes milliseconds - **a 100× speed-up per cached variant**. The more external data sources your pipeline queries, the larger t_ann becomes, and the more dramatic the caching benefit.

**Recommendation**: VCFcache is designed for production annotation workflows where you have many samples (hundreds to thousands) with typical variant counts (thousands to millions) and annotation pipelines that access multiple external data sources. The benefits compound over many samples - the one-time cache build cost is amortized across all future samples.

### Summary

VCFcache shifts the runtime model to **"annotate once, reuse often"**, delivering:
- **Predictable speed-ups**: 2-10× for typical samples (60-90% cache hits)
- **Greater gains for complex pipelines**: More expensive annotations = higher relative benefit
- **Constant-time lookups**: Cache size doesn't affect query performance
- **Scalable design**: Runtime determined by variant novelty, not cache size
- **Best for production workflows**: Benefits compound when annotating many samples

---


## 12) Troubleshooting

- **bcftools not found or too old**: install `bcftools >= 1.20`, or set `VCFCACHE_BCFTOOLS=...`.
- **Nothing shows up in `--local` listing**: confirm `VCFCACHE_DIR` and directory layout (`<base>/caches/*` and `<base>/blueprints/*`).
- **Alias not found on Zenodo**: verify with `vcfcache list caches` and ensure you used the right Zenodo environment (`--debug` uses sandbox).
- **Downloads too large for $HOME**: set `VCFCACHE_DIR` to a large disk.
- **No speed-up with small test datasets**: See [Performance model - When caching provides less benefit](#when-caching-provides-less-benefit). VCFcache is designed for production workflows with many samples.

### Known issues with annotation tools

**VEP non-deterministic output (affects VEP ≥ 113, not a VCFcache issue)**

In some VEP versions, annotation output may vary non-deterministically depending on the specific set of variants in the input, even when annotating the same individual variants. This affects both cached and uncached VCFcache runs identically, and also affects standard VEP usage with different options.

This means that while VCFcache guarantees functional equivalence (same variants receive same annotations), exact MD5 checksum identity between cached and uncached outputs cannot be guaranteed when using affected VEP versions.

**Impact**: This does not affect the correctness or usability of VCFcache - annotations are still accurate and consistent for each variant. It only affects byte-for-byte reproducibility testing via MD5 checksums.

**Reference**: This is a known VEP issue tracked at [ensembl-vep#1959](https://github.com/Ensembl/ensembl-vep/issues/1959).

**Measured extent (VEP 116.3)**: on three whole genomes with eleven sources, 164-277 of 4.6-4.8 M records per genome (at most 0.006%) differed between cached and direct output, all in `HGNC_ID` only (for genes such as GYPA, GYPB, FGF7P3, GUSBP5, PRAMENP); every other field was identical. The script `benchmarks/campaign/vep116_compare.py` performs this record-by-record check.

**`CLIN_SIG` order (VEP 116.3 with `--everything`)**: when ClinVar holds several significance sets for one variant, VEP joins them with `;` (written `%3B`) in Perl hash order, which is random per process. Annotating `chr22:26666332 G>A` alone five times gave five different orders across its 47 transcripts (`risk_factor%3Brisk_factor&benign` or `risk_factor&benign%3Brisk_factor`). Cached and direct output can therefore differ in this order; the values are the same. `vep116_compare.py` reports such records as "list order only".

**Recommendation**: For validation purposes, compare annotation content semantically (e.g., verify that the same variants have the same CSQ tags) rather than relying solely on MD5 checksums when using affected VEP versions.

**SnpEff 5.4c processing-order-dependent transcript warning**

An untimed direct-SnpEff reproducer found that the diagnostic token
`WARNING_TRANSCRIPT_MULTIPLE_STOP_CODONS` can depend on record order. For the
tested `GRCh37.75` database, `chr2:11273459 C>T` has no warning when annotated
alone. Processing the adjacent `chr2:11273458 A>AC` first adds the warning to two
`C2orf50` consequences; reversing the same two records removes it. VCFcache was
not involved in the reproducer, and the consequence, transcript and HGVS values
were unchanged.

**Impact**: This is an upstream transcript-diagnostic metadata difference, not
evidence that SnpEff intentionally uses other variants' INFO fields for
consequence annotation. Exact record equality cannot be claimed for an affected
SnpEff recipe until upstream behavior is resolved. VCFcache does not suppress
or rewrite this warning.

**Recommendation**: Treat an affected SnpEff cache as experimental, compare the
complete `ANN` field during validation, and report any warning-only differences
explicitly. The copy-ready upstream report and verified minimal reproducer are
documented in
[`SNPEFF_PROCESSING_ORDER_BUG.md`](https://github.com/julius-muller/vcfcache/blob/cac6639bc/benchmarks/docs/SNPEFF_PROCESSING_ORDER_BUG.md) (in the git history).

---

## 10) CLI reference (all commands & flags)

This section is a compact reference for the CLI. It complements the walkthrough above.

**Note**: Commands with `--debug` flag now display detailed timing information when operations complete.

### `vcfcache blueprint-init`

Create a blueprint from a local VCF/BCF, or download a blueprint from Zenodo.

- `-i/--vcf`: input VCF/BCF (local blueprint creation).
- `--doi`: download blueprint by DOI (mutually exclusive with `--vcf`).
- `-o/--output`: output directory for the blueprint (default: `./cache` for local creation; for DOI downloads defaults to `VCFCACHE_DIR/blueprints` if not provided).
- `-y/--yaml`: params YAML used during local blueprint creation (tool paths, temp dir).
- `-n/--normalize`: split multiallelic variants during blueprint creation.
- `-f/--force`: overwrite output directory if it exists.
- `--debug`: keep intermediate work dirs and use Zenodo sandbox for list/download operations.

### `vcfcache blueprint-extend`

Extend an existing blueprint with additional variants.

- `--db`: blueprint directory (cache root containing `blueprint/`).
- `--vcf`: additional VCF/BCF to merge into the blueprint.
- `-y/--yaml`: params YAML used for local blueprint operations.
- `-n/--normalize`: split multiallelic variants during extension.
- `-f/--force`: overwrite temporary outputs if present.
- `--debug`: keep intermediate work dirs.

### `vcfcache cache-build`

Two modes:
- Build a cache from a blueprint (`--db` or `--doi` pointing to a blueprint): requires `-a/--anno-config` + `-n/--name`.
- Download a pre-built cache (`--doi` pointing to a cache): forbids `-a` and ignores `-n`.

Flags:
- `-d/--db`: local blueprint directory.
- `--doi`: DOI for blueprint or cache.
- `-o/--output`: output directory for DOI downloads. If provided, the cache/blueprint is extracted directly into this directory (no extra `caches/` or `blueprints/` subdir).
- `-n/--name`: cache name when building from a blueprint.
- `-a/--anno-config`: annotation recipe YAML (required when building from a blueprint).
- `-y/--params`: params YAML (copied to `params.snapshot.yaml`).
- `-f/--force`: overwrite existing cache outputs.
- `--debug`: keep intermediate work dirs and use Zenodo sandbox for DOI operations.

### `vcfcache annotate`

Annotate a sample VCF/BCF using a cache.

- `-a/--annotation_db`: cache annotation directory (`<cache_root>/cache/<name>`, local path).
- `-i/--vcf`: input sample VCF/BCF.
- `-o/--output`: output BCF file (use `-`/`stdout` to stream).
- `--stats-dir`: optional directory for logs/workflow/auxiliary. If provided, stats are written under `<stats_dir>/<input_basename>_vcstats`; if omitted, they default to `<cwd>/<input_basename>_vcstats`.
- `--statistics {light,full,none}`: statistics detail. `light` (default) reuses workflow/index counters and does not rescan the output; `full` additionally recounts annotated records and computes top/bottom comparison hashes; `none` discards the stats/log directory.
- `--no-stats`: deprecated alias for `--statistics none`.
- `--md5-all`: compute full MD5 of all variants (no header) and store in stats. This requires `--statistics full` and adds another full-output scan.
- `-y/--yaml`: params YAML for runtime (copied to workflow `params.snapshot.yaml`).
- `-f/--force`: overwrite outputs.
- `--uncached`: run annotation without using the cache (debug/benchmark).
- `--parquet`: also convert output to Parquet for downstream querying.
- `--requirements`: print cache requirements and the stored annotation command, then exit.
- `--list`: list annotation caches under `-a` (when `-a` points to a directory of caches).
- `--debug`: keep intermediate files (work directory).
- `-v/--verbose`: increase logging (`-v` INFO, `-vv` DEBUG).

Light statistics are sufficient for timings, hit rates, input/output/tool
counts, and `vcfcache compare` performance summaries. Run both comparator arms
with `--statistics full` when their output hashes must also be compared.

### `vcfcache list`

Discover public items on Zenodo or list local items.

**Required positional argument**:
- `{blueprints,caches}`: choose which type to list.

**Options**:
- `--genome GENOME`: filter public Zenodo results by genome keyword (e.g., `GRCh37`, `GRCh38`).
- `--source SOURCE`: filter public Zenodo results by source keyword (e.g., `gnomad`).
- `--local [PATH]`: list local items instead of querying Zenodo. Optionally specify a custom path (default: `VCFCACHE_DIR` or `~/.cache/vcfcache`).
- `--inspect PATH`: inspect a local cache and print requirements (same output as `vcfcache annotate --requirements`).
- `--debug`: query Zenodo sandbox instead of production.

**Examples**:
```bash
vcfcache list caches                    # List public caches from Zenodo
vcfcache list blueprints --local        # List local blueprints
vcfcache list caches --local /data      # List caches at custom path
vcfcache list --inspect /path/to/cache  # Inspect specific cache
```

**Note**: The old convenience aliases `vcfcache caches` and `vcfcache blueprints` have been removed. Use `vcfcache list caches` and `vcfcache list blueprints` instead.

### `vcfcache push`

Upload a local blueprint or cache directory to Zenodo (great for sharing caches).

- `--cache-dir`: path to a vcfcache base directory (blueprint upload) **or** a specific cache directory under `<base>/cache/<cache_name>` (cache+blueprint upload).
- `--dest`: upload destination (currently `zenodo`).
- `--test`: upload to Zenodo sandbox (uses `ZENODO_SANDBOX_TOKEN`).
- `--metadata`: YAML/JSON file with Zenodo metadata (title/description/creators/keywords, etc.). Required for real uploads.
- `--publish`: publish the record immediately after upload.
- `--yes`: skip confirmation prompt.

**What gets uploaded**
- **Blueprint upload** (base dir): tarball contains the full `blueprint/` plus an empty `cache/` directory.
- **Cache upload** (`<base>/cache/<name>`): tarball contains `blueprint/` and only the selected cache under `cache/<name>`.

**Zenodo metadata tips**
- Include keywords: `vcfcache`, `blueprint` or `cache`, and the alias (`bp-...` / `cache-...`) so `vcfcache list` can find it.
- The metadata templates in `resources/zenodo/` already include these keywords.

Environment variables:
- `ZENODO_TOKEN`: production token.
- `ZENODO_SANDBOX_TOKEN`: sandbox token.
- `ZENODO_SANDBOX=1`: affects some operations; for VCFcache CLI, `--debug` and `--test` are the main toggles.

### `vcfcache compare`

Compare two successful `vcfcache annotate` runs using their stats directories.

- `dir1`: first stats directory
- `dir2`: second stats directory
- `--debug`: keep intermediate files (no effect on compare itself, but included for consistency)

Requires `.vcfcache_complete` in both stats dirs (created by `vcfcache annotate`).

### `vcfcache demo`

Convenience command for smoke testing.

This command runs a **smoke test** covering the full pipeline (blueprint-init → blueprint-extend → cache-build → annotate) using bundled demo data.

**Options**:
- `--debug`: keep intermediate files for inspection; also enables detailed timing output.
- `-q/--quiet`: suppress detailed output (show only essential information).

**Compressed help**: Running `vcfcache demo` without any options shows a brief usage guide. Use `vcfcache demo --help` for full help.
