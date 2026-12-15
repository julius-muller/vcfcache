# Troubleshooting

!!! abstract "In short"
    Start with `vcfcache annotate --requirements -a <cache> -y params.yaml`: it shows the filled-in
    command. [Verify your tool version](../reference/configuration.md#version-checks). Most problems are paths in `params.yaml`, contig names, or
    an unsorted input.

| Symptom | Cause and fix |
|---|---|
| `bcftools not found` or version error | Install bcftools ≥ 1.20 or set `VCFCACHE_BCFTOOLS` ([install](../get-started/install.md#use-a-different-bcftools)). |
| `Could not find annotation.yaml` | `-a` must be the cache folder `<root>/cache/<name>`, not the root. |
| No overlap between input and cache contigs | `chr1` vs `1`, or another genome build. Confirm the assembly first. Only rename contigs for a naming difference on the same assembly. |
| Demo cannot find bgzip or tabix | Install the HTSlib utilities and check your PATH. |
| Cache root already exists | Reuse the installed cache or download to a new directory with `-o`. [Storage rules](../reference/caches.md#download-locations). |
| Input not indexed / not sorted | `bcftools sort -Ob -o s.bcf in.vcf.gz && bcftools index s.bcf`. |
| Tool version mismatch | The cache was built with another annotator version; install that version or build your own cache. |
| Recipe changed the number of records | The command drops or splits records (for example a filter step). Remove it; the recipe must keep every record. |
| Download fills your home directory | Set `VCFCACHE_DIR` to a larger disk before `cache-build --doi`. |
| `vcfcache list --local` shows nothing | Check `VCFCACHE_DIR` and the layout `<dir>/caches/*`, `<dir>/blueprints/*`. |
| Hardly any speed-up | Small inputs (gene panels) or fast annotators gain little; see [performance](../background/performance.md). |
| Cached and direct output differ in a few fields | See [Check the output](verify-output.md#if-they-differ). |

Still stuck? Run with `-v` (and `--debug` to keep the work directory) and
[open an issue](https://github.com/julius-muller/vcfcache/issues) with a minimal public example. Redact paths, sample identifiers and tokens before sharing logs.
