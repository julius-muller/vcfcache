# Configuration files

!!! abstract "In short"
    `annotation.yaml` is the recipe, fixed inside the cache. `params.yaml` holds everything specific
    to your machine and can be changed on every run (`-y`). Use `${params.name}` in the recipe for any
    value from `params.yaml`.

## annotation.yaml

| Field | Required | Meaning |
|---|---|---|
| `annotation_cmd` | yes | Shell command that reads `${INPUT_BCF}` and writes `${OUTPUT_BCF}`. Runs with `set -euo pipefail`. |
| `must_contain_info_tag` | yes | INFO tag the command adds (e.g. `CSQ`, `ANN`); its header definition is required. Missing values trigger annotation. |
| `required_tool_version` | yes | Annotator version the cache was built with; see [version checks](#version-checks). |
| `genome_build` | yes | e.g. `GRCh38`; must equal `genome_build` in `params.yaml`. |
| `optional_checks` | no | Ignored. Recipes of caches built with vcfcache < 0.6.2 contain it, so it is still accepted. |

The machine-specific fields (`annotation_tool_cmd`, `bcftools_cmd`, `temp_dir`,
`tool_version_command`) are not allowed here; vcfcache tells you if the two files are swapped.

## params.yaml

| Field | Required | Meaning |
|---|---|---|
| `annotation_tool_cmd` | yes | How to call the annotator: `vep`, a full path, or a container call. |
| `bcftools_cmd` | yes | bcftools used inside the recipe. |
| `temp_dir` | yes | Required configuration key, available to your recipe. Annotation shards use the run's work directory under `--stats-dir`, not this setting. |
| `threads` | yes | Parallelism budget; small inputs can use fewer shards. |
| `genome_build` | yes | Must equal `genome_build` in `annotation.yaml`. |
| `tool_version_command` | no | Command that prints the annotator version, e.g. `vep \| awk '/ensembl-vep/ {print $NF}'`. |
| `optional_checks` | no | Ignored. Recipes of caches built with vcfcache < 0.6.2 contain it, so it is still accepted. |
| *anything else* | no | Your own values (paths, forks, buffer sizes) for `${params.name}` in the recipe. |

`cache-build` stores the parameters it used as `params.snapshot.yaml` in the cache. `annotate` uses
that file when you give no `-y`. This requires compatible paths and executables. Only use trusted
recipes and parameters: they contain executable shell commands.

## Variables in annotation_cmd

| Variable | Set by vcfcache to |
|---|---|
| `${INPUT_BCF}` | the records to annotate (BCF) |
| `${OUTPUT_BCF}` | where the command must write the annotated BCF |
| `${AUXILIARY_DIR}` | a directory for reports, warnings and logs; kept in the cache (build) or the stats directory (annotate) |
| `${params.name}` | the value of `name` in `params.yaml` |

## Example

```yaml title="annotation.yaml"
genome_build: "GRCh38"
annotation_cmd: |
  ${params.bcftools_cmd} view ${INPUT_BCF} | \
  ${params.annotation_tool_cmd} --offline --cache --dir_cache ${params.vep_cache} \
    --fork ${params.vep_forks} --format vcf --vcf -i stdin -o stdout --everything \
    --stats_file ${AUXILIARY_DIR}/vep_stats.html | \
  ${params.bcftools_cmd} view -Ob -W --threads ${params.threads} -o ${OUTPUT_BCF}
must_contain_info_tag: CSQ
required_tool_version: "116.3"
```

```yaml title="params.yaml"
genome_build: "GRCh38"
annotation_tool_cmd: "vep"
tool_version_command: "vep | awk '/ensembl-vep/ {print $NF}'"
bcftools_cmd: "bcftools"
temp_dir: "/scratch/tmp"
threads: 8
vep_cache: "/data/vep/cache"
vep_forks: 8
```

## Version checks

Use `vcfcache annotate --requirements -a "$CACHE" -y params.yaml` before your first run.
Review the recipe, resource paths, build and tool version. Without `-y` you are inspecting
the builder’s snapshot, not verifying your installation.

- **0.6.1:** compare the reported version yourself. A check mark only indicates command success.
- **Current main:** if a pin and command are configured, inspection with `-y`, cache building
  and annotation fail on a mismatch, failed command or empty output. The command should print
  one version to stdout (e.g. `116.3` or `fastvep 0.5.0`). Empty pins or omitted commands skip
  the automatic comparison. Verify manually in this case.

Neither check validates plugin versions or source files. [When to rebuild](../guides/compatibility.md#when-to-rebuild).
