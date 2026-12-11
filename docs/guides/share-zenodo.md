# Share a cache on Zenodo

!!! abstract "In short"
    `vcfcache push --cache-dir <root>/cache/<name> --metadata meta.yaml` uploads the cache with its
    blueprint to Zenodo and gives it a DOI; others download it with `vcfcache cache-build --doi`.
    Try it on the Zenodo sandbox first: published records cannot be deleted.

## Upload

```bash
export ZENODO_SANDBOX_TOKEN=...            # sandbox first
vcfcache push --cache-dir $ROOT/cache/my_vep --metadata meta.yaml --test

export ZENODO_TOKEN=...                    # then for real
vcfcache push --cache-dir $ROOT/cache/my_vep --metadata meta.yaml --publish
```

- `--cache-dir <root>` uploads the blueprint only; `--cache-dir <root>/cache/<name>` uploads the
  blueprint and that one cache.
- Without `--publish` the record stays a draft you can review on Zenodo.
- `--metadata` sets title, description, creators and keywords. Templates are in
  [`resources/zenodo/`](https://github.com/julius-muller/vcfcache/tree/main/resources).

## Make it findable

`vcfcache list caches` finds records on Zenodo by keyword. Include `vcfcache`, `cache` (or
`blueprint`), the genome and the source, and the cache's name. `vcfcache push` adds the keywords
vcfcache needs.

## Licences

Only share caches whose sources allow redistribution. Annotations derived from sources under
non-commercial or no-derivatives licences (some splice and pathogenicity scores, dbNSFP) may not be
publishable as a cache.
