# For agents

!!! abstract "In short"
    Machine-readable entry points: [`llms.txt`](llms.txt) (index) and [`llms-full.txt`](llms-full.txt)
    (all pages as Markdown). The sources are plain Markdown in
    [`docs/`](https://github.com/julius-muller/vcfcache/tree/main/docs). Below: the command
    sequences, the files to read, and how to check success.

## Decide

- Separate containers or an existing Nextflow module → [sequence C](#sequence-c-separate-containers).
- The user has a sorted, indexed GRCh38 VCF/BCF with `chr` contigs and Ensembl VEP 116.3 → use the
  public cache (sequence A).
- For fastVEP 0.5.0 core use the [fastVEP quick start](get-started/fastvep.md).
- The user has another annotator, version or set of options → build a cache (sequence B).
- Nothing installed yet → `pip install vcfcache`, bcftools ≥ 1.20, bgzip and tabix, then `vcfcache demo` (exit code 0
  means the installation works).

## Sequence A: public cache

Use [local parameters](get-started/quickstart.md) and verify versions manually on 0.6.1.
Never download over an existing cache. Review shell commands before executing a recipe.

```bash
DEST="${VCFCACHE_DIR:-$HOME/.cache/vcfcache}/vep-116.3"
if [ ! -e "$DEST" ]; then
  vcfcache cache-build --doi 10.5281/zenodo.24494416 -o "$DEST"
fi
CACHE="$DEST/gnomad_v4.1_GRCh38_joint_af001/cache/vep116.3_e"
vcfcache annotate --requirements -a "$CACHE" -y params.yaml     # lists the params the recipe needs
vcfcache annotate -a "$CACHE" -y params.yaml -i in.bcf -o out.bcf --stats-dir stats
```

`params.yaml` keys for this cache: `genome_build`, `annotation_tool_cmd`, `bcftools_cmd`, `temp_dir`,
`threads` and the recipe's `vep_cache`, `vep_forks`, `vep_buffer`.

## Sequence B: own cache

```bash
vcfcache blueprint-init -i sites.bcf -o root -y params.yaml        # or reuse a downloaded <root>
vcfcache cache-build -d root -n mycache -a annotation.yaml -y params.yaml
vcfcache annotate -a root/cache/mycache -y params.yaml -i in.bcf -o out.bcf
```

`annotation.yaml` needs `annotation_cmd` (reads `${INPUT_BCF}`, writes `${OUTPUT_BCF}`, keeps every
record), `must_contain_info_tag`, `required_tool_version`, `genome_build`
([reference](reference/configuration.md)).

## Sequence C: separate containers

Use VCFcache ≥0.7 for both stages. For Nextflow, start with the
[executable demo](guides/nextflow.md#five-minute-nextflow-tutorial) in the matching
checkout. The supplied DSL2 modules require Nextflow ≥25.04. For older
pipelines use local modules with the [0.7.x handoff](guides/nextflow.md#stable-interface-for-07x).
Keep the existing annotation module and container. Join by sample **and**
recipe, never by arrival order. In a single-recipe workflow keep the original
metadata or restore it before joining with unaffected channels. Adding a key
to only one side of a metadata join can silently drop samples.

For other workflow engines, the contract is:

```bash
vcfcache lookup -a "$CACHE" -i sample.vcf.gz -o lookup --threads 8
bcftools index -n lookup/misses.vcf.gz
```

- If positive, run the matching external recipe on the misses only. Return
  standard INFO annotations, every record in order and the exact CSQ schema.
  Run `vcfcache merge -d lookup -i annotated.vcf.gz -o complete.vcf.gz`.
- If zero, skip the annotator. Run `vcfcache merge -d lookup -o complete.vcf.gz`.
- Keep the entire private lookup directory intact. Never publish the misses.
  Require a TBI, matching input/output counts in `complete.vcf.gz.statistics.json`
  and a comparison with direct annotation before scaling up. Neither split
  command probes the external annotator. Confirm versions and resources separately.
- Do not use `vcfcache compare` on split JSON files. Never report a resumed
  task as a timing measurement.

## Check success for standalone annotation

- Exit code 0; `out.bcf` and `out.bcf.csi` exist.
- `stats/<input>_vcstats/.vcfcache_complete` exists.
- `stats/<input>_vcstats/compare_stats.yaml` → `variant_counts.input_variants` equals
  `variant_counts.total_output`.
- To prove equality with direct annotation, run once with `--uncached` and compare
  `bcftools view -H` of both files ([details](guides/verify-output.md)).

## Facts that are easy to get wrong

- `-a` takes a local cache folder `<root>/cache/<name>`, not a DOI or a Zenodo name; download first
  with `cache-build --doi`.
- `--requirements` also accepts the cache root; `annotate` itself does not.
- Input must be sorted, indexed BCF or BGZF-compressed VCF; contig names and genome build must match the cache.
- Exit codes: 0 success, 1 error, 2 Zenodo error, 130 interrupted.
- Small inputs (gene panels) gain little; this is expected, not a failure.
