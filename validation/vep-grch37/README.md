# Validate VEP 115.2 on GRCh37 with VCFcache

## Start here: review the completed comparison, no VEP run

Already ran the earlier ZIP? Keep it and its results unchanged. Activate your
existing Python environment (Python 3.11+, pysam, PyYAML). From a private
working directory, clone just the validation scripts:

```bash
git clone --depth 1 --filter=blob:none --sparse https://github.com/julius-muller/vcfcache.git vcfcache-validation
git -C vcfcache-validation sparse-checkout set validation/vep-grch37
cd vcfcache-validation/validation/vep-grch37
```

With an existing checkout, run `git pull --ff-only` on main and enter
`validation/vep-grch37`. For future updates, run `git pull --ff-only` here.
Record `git rev-parse HEAD` when reporting results.

Replace the path below with the **original results directory**, not the ZIP
or the cache. Use a fresh output directory:

    umask 077
    PAIR=/private/path/to/old/pilot-pair
    python benchmark.py review "$PAIR" review22

Point PAIR to the folder containing direct.bcf and cached.bcf. Leave result.json,
direct.log, cached.log and the direct/ and cached/ stats folders there if available.
No params.yaml edits, reference files, VEP, cache build or cluster submission are
needed. The old directory is read-only to this command. Use a fresh output name
each time. **Stop here and review review22/review.json first.**

- Compare the original difference count with order_only and unexplained. Whole
  CSQ entries can change order, but the gene, allele, consequence and scores must
  remain together, including duplicate entries. INFO tag order is counted
  separately. No fields are dropped. Sample order, INFO/FORMAT/FILTER declarations,
  CSQ layout, ordered records and genotypes are checked, not volatile run metadata.
  This checks rendered records and decoded values, not byte identity of compressed
  files. Unexplained changes fail the review; investigate locally before scaling up.
- `different_rendered_records` counts text differences, as in the original ZIP.
  `decoded_only_differences` counts additional differences hidden by rounding.
  Finite values must match exactly. Two NaNs match only in the same position;
  a NaN and a missing value are different. `matched_nan_records` counts records
  with matched NaNs, not necessarily discrepancies. `matched_nan_fields` and
  `decoded_difference_fields` group the decoded checks by field class (QUAL,
  END, INFO or FORMAT), once per record per class. These counts can overlap.
  For a recheck, use the same pair and a **new** output directory, e.g.
  `python benchmark.py review "$PAIR" review22-recheck`.
- Compare direct.recipe_command_s with cached.recipe_including_stream_wait_s
  under log_intervals. The latter includes any wait for streamed input, not just
  VEP compute. A long wait_for_recipe_s means lookup had already finished and
  the pipeline was still waiting for the recipe. A slow overlay_interval_s or
  merge_to_end_s instead warrants checking cache and scratch storage.
  These intervals overlap: **do not sum**. Log timestamp intervals have one-second
  resolution. Missing log values are unknown, not zero. No past CPU or I/O is inferred.
- If approved, share only the reviewed aggregate counts and stage durations.
  Never send BCFs, raw logs, sample IDs, paths, local resource settings or individual
  variants. No upload is performed. Apply local small-count disclosure rules.

## Optional: which records missed? Still no VEP

Requires the original indexed unannotated input, the exact same cache and
VCFcache 0.7.x, bcftools and GNU time. The cache path ends in the recipe directory.

    INPUT=/private/path/to/test22.bcf
    CACHE=/private/path/to/pilot-root/cache/vep115
    python benchmark.py review "$PAIR" review-detail --input "$INPUT" --cache "$CACHE"

This replays lookup only, checks input record identity, sample order and routing
counts, then writes composition.json: separate hit/miss counts by variant class,
ALT count and number of samples carrying a called ALT. Zero carriers can flag
retained cohort-only sites. Indel bins use maximum absolute allele length change;
symbolic alleles are separate. Counts alone do not measure cost. Replay timings
are not the original benchmark. Add --save-groups only for the optional cost
test below: this retains two additional sensitive unannotated BCFs on site.

## Optional diagnostics: run only after review

Use a private compute allocation with sufficient CPUs, RAM and scratch, VEP
115.2, its offline GRCh37 cache and plugins, bcftools ≥1.20, tabix, GNU
/usr/bin/time and the existing VCFcache environment. No Slurm jobs are submitted.
Use your existing local `params.yaml` here, or copy
`params.example.yaml` to `params.yaml` and edit the seven absolute paths.
Never edit the tracked template with private paths. Local settings and results
are ignored by Git here, but Git ignore rules are not access controls. Use a
private filesystem and never force-add data. Use simple paths without whitespace or shell
metacharacters. Confirm the same GRCh37 reference, not merely matching labels.
Use the indexed chromosome 22 input above. All diagnostics use the supplied
v1 VCF/CSQ recipe, not tab output. CADD, SpliceAI and AlphaMissense are retained
in every full-recipe cell. LOFTEE remains out.

    python diagnose.py "$INPUT" forks22

Starts with full VEP at 38 then 8 forks on the same evenly spaced 1,000 records
(or all if fewer). Use --records 200 for a quicker screen. VEP has a 900-second
timeout per cell, adjustable with --timeout. A timeout stops the sequence;
rerun only missing cells with a new directory. No automatic retries. If needed:

    python diagnose.py "$INPUT" plugins22 --cells base8 cadd8 splice8 alpha8 all8 all1

These are direct-only diagnostics: base8 has no plugins, then each plugin alone
at eight forks, then the full recipe at eight and one. They are **not** speedups.
Inspect diagnostics.json or each completed cell.json. Wall and CPU time are
seconds, avg_cpus is CPU seconds / wall seconds, max_process_rss_kib is GNU time's
maximum RSS (not simultaneous aggregate RAM); filesystem input/output counters
are OS blocks, not bytes or a direct measure of network traffic. Check warnings.
Low CPU alone does not establish an I/O bottleneck. If 8 beats 38, confirm with
reversed order on the same worker. If one plugin dominates, test storage:

    python diagnose.py "$INPUT" local22 --params params.local.yaml --cells all8 --compare-to forks22

For that test use approved node-local copies of the same resources and indexes,
verified identical, with only paths changed in params.local.yaml. Keep input,
allocation and output storage comparable. The script checks subset identity and
compares outputs. Page cache and worker load can affect results.

To test whether misses are more expensive, run the detailed review above with
--save-groups. Choose N no larger than either group and at most 1,000.

    N=500
    python diagnose.py review-detail/hit.bcf cost-hit --records "$N" --cells all8
    python diagnose.py review-detail/miss.bcf cost-miss --records "$N" --cells all8

Confirm equal record counts. Both groups go through VEP directly. Differences
may reflect variant complexity, position or I/O locality. Do not extrapolate a
speedup from small subsets or report one joint file as 50 independent runs.

## Optional production pairs, using the existing matching cache

Proceed only once differences are explained and the dominant runtime component
is understood. Do not time a chr22 cache against a whole exome. No need to rebuild
a matching v1 cache. Check the original FASTA and resource versions first. Keep
the same full recipe, sources, fork count and CPU allocation in each pair.

    python benchmark.py run "$CACHE" "$INPUT" pair-new
    python benchmark.py run "$CACHE" another-input.bcf pair-next --cached-first

Both arms run on the same node, using light statistics and a fresh output folder.
Alternate order across pairs. Result JSON reports direct/cached wall seconds,
direct ÷ cached speedup, hits, hit fraction and concordance. REF checks, setup
and comparison are outside timing. Monitor *.log locally; progress appears on
stderr every minute. Only the diagnostic script has automatic timeouts.

For individual versus joint exomes, prepare two private files of sample names
(one per line, no header). Use the same joint callset and consistent filtering:

    python benchmark.py subset "$INPUT" one.txt single.bcf
    python benchmark.py subset "$INPUT" fifty.txt joint.bcf

This trims unused ALT alleles and removes sites without a called alternate allele
before timing. Check cohort-specific INFO locally. Run the two prepared files as
separate matched pairs above. An extracted sample is not an independently called
exome. Use the same procedure with the full cache and full input only if justified.

## Fresh builds only

For a new installation, use indexed GRCh37 plugin files, VEP_DIR/Plugins, a
matching bare-label GRCh37-lite FASTA with .fai, and the original lifted sites:

    vcfcache blueprint-init --doi 10.5281/zenodo.18190442 -o blueprints
    SITES=blueprints/gnomad_v4.1_GRCh37_joint_af001/blueprint/vcfcache.bcf
    bash build.sh pilot "$SITES"

Adjust SITES to the extracted location. The pilot renames a copy of chr22,
validates REF, builds pilot-root/cache/vep115 and checks for numeric plugin
scores. Review positive controls and warnings locally. Do not force REF swaps.
Only after a successful v2 pilot and review, a fresh full build is available via
`bash build.sh full "$SITES"`. Record build time separately. Existing v1 caches
can be used directly for review and matching pairs; do not overwrite old directories.

Offline comparator tests: `python -m unittest -v test_review`. These tests use synthetic inputs and do not require VEP or plugin databases.
