# Share a cache on Zenodo

!!! abstract "In short"
    `vcfcache push --cache-dir <root>/cache/<name> --metadata meta.yaml` uploads a draft with its
    blueprint. After publication others download it with `vcfcache cache-build --doi`.
    Try it on the Zenodo sandbox first: published records cannot be deleted.

## Upload

```bash
# Set ZENODO_SANDBOX_TOKEN securely first.
vcfcache push --cache-dir "$ROOT/cache/my_vep" --metadata meta.yaml --test
```

Inspect the draft, including the blueprint, logs, source paths and parameter snapshots.
Check for personal data and secrets. For a production draft, set `ZENODO_TOKEN` securely
and omit `--test`. Review and publish the draft on Zenodo. Only use `--publish` to
publish a new upload immediately.

- `--cache-dir <root>` uploads the blueprint only; `--cache-dir <root>/cache/<name>` uploads the
  blueprint and that one cache.
- Without `--publish` the record stays a draft you can review on Zenodo.
- `--metadata` sets title, description, creators and keywords. Templates are in
  [`resources/zenodo/`](https://github.com/julius-muller/vcfcache/tree/main/resources/zenodo).

## Make it findable

`vcfcache list caches` finds records on Zenodo by keyword. Include `vcfcache`, `cache` (or
`blueprint`), the genome and the source, and the cache's name. `vcfcache push` adds the keywords
vcfcache needs.

## Licences

Only share caches whose sources allow redistribution. Annotations derived from sources under
non-commercial or no-derivatives licences (some splice and pathogenicity scores, dbNSFP) may not be
publishable as a cache.
