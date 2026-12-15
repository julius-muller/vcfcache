# Concepts

!!! abstract "In short"
    A **blueprint** is a list of variant sites. A **cache** is that blueprint annotated once by your
    **recipe** (`annotation.yaml`). When you **annotate** a sample, its variants that are in the cache
    (**hits**) take the stored annotation and the rest (**misses**) go through the recipe.

## Blueprint

A set of variant sites without samples or INFO fields, for example the 18.9 M sites with allele
frequency ≥ 1% in any gnomAD v4.1 population. Build one from indexed BGZF VCF or BCF (`blueprint-init`), add more
sites later (`blueprint-extend`), or reuse the one inside a downloaded cache.

## Cache

A blueprint annotated once with one recipe, stored under `<root>/cache/<name>/`. One blueprint can
carry several caches, for example one per annotator or per set of options. A cache is only valid for
the exact command and tool version it was built with.

## Recipe and parameters

Two files separate *what* is computed from *where* things are on your machine:

| File | Contains | Changes? |
|---|---|---|
| `annotation.yaml` | the annotation command, the INFO tag it writes, the tool version | fixed when the cache is built |
| `params.yaml` | tool paths, data directories, threads, temp dir | yours to adapt on every machine |

The command refers to parameters as `${params.name}`; vcfcache fills them in at run time.
Details: [configuration files](../reference/configuration.md).

## Hits and misses

A sample variant is a **hit** when the cache holds exactly the same site (chromosome, position,
reference and alternative allele). Everything else is a **miss** and goes to your recipe, together
with records vcfcache cannot match, such as multiallelic records. The fewer misses and the slower your
annotator per variant, the larger the gain ([performance](../background/performance.md)).

## Cache root layout

```text
<root>/
├── blueprint/
│   ├── vcfcache.bcf(.csi)          # the sites
│   └── sources.info
└── cache/
    └── <name>/
        ├── vcfcache_annotated.bcf(.csi)   # the annotated sites
        ├── annotation.yaml                # the recipe
        ├── params.snapshot.yaml           # the parameters used to build it
        └── auxiliary/                     # reports the annotator wrote while building
```

`vcfcache annotate -a` takes the `<root>/cache/<name>` directory.

## Requirements on your data

- The same reference build as the cache, and the same contig names (`chr1` vs `1`); vcfcache does not
  rename contigs and stops if input and cache share no contig.
- [Sorted and indexed BCF or BGZF-compressed VCF](../guides/compatibility.md#prepare-input).
- The genome build is declared in both `params.yaml` and `annotation.yaml` and must match.
