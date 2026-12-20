# Nextflow timing check: fastVEP and vep-rs

One public exome subset of KPGP-00128 (Twist +125 bp, GRCh38), 20 December
2026. **Not a cohort estimate.** Each tool used its own full campaign
recipe, version 0.5.0, eight threads, and a prebuilt 1% gnomAD blueprint
cache annotated with that recipe. Both found 68,577/74,215 hits (92.4%).
The fastVEP direct arm uses the original 65 kb sources, the cached miss
step uses the 1 kb copies, as in the [campaign](../../../../benchmarks/campaign/cohort40.sh).

| Tool | Direct | Shared work | Local merge scratch | Speedup, shared / scratch |
|---|---:|---:|---:|---:|
| fastVEP | 101.79 s | 88.73 s | 50.85 s | 1.15× / 2.00× |
| vep-rs | 99.20 s | 89.65 s | 41.63 s | 1.11× / 2.38× |

[Measurements and digests](results.tsv). Times include fresh Nextflow 25.10.2
startup, execution, staging, compression, TBI and publication. Local executor
inside one exclusive Slurm allocation per pair, Apptainer for VCFcache and
native host annotators. Not a measurement of task queueing or Nextflow vs Bash.
Results are paired within tool, not a head-to-head annotator ranking.

The shared-workflow arm ran first, direct second, then scratch on the same
worker against the original direct baseline. No Nextflow task reuse. Each
condition ran once. Scratch changed only where **merge** ran, not the location
of the annotation cache. In the full runs merge fell from 31.1 to 3.1 s
(fastVEP) and 29.6 to 2.6 s (vep-rs). Miss annotation also got faster,
particularly for vep-rs (42.2 to 23.5 s), so don't attribute the whole
improvement to scratch. A separate merge-only replay with the exact same
intermediates took 3.59 and 3.41 s including copies (jobs 239 and 240),
with identical decoded records. The eight-shard gather fell from ~24 s to
<0.1 s. The exact filesystem mechanism was not established.

All cached outputs matched direct annotation for all records after sorting
INFO keys only. Ordered alleles, FORMAT/sample values, all INFO values, CSQ
entry order and the schema checks in [compare.sh](compare.sh) were retained.
Two published indexes had older timestamps than the VCF; full indexed
reads across all contigs matched sequential reads for all six files.

## Reproduce on dev

Use the [staged batch directory](../batch/README.md) with node-local full
campaign resources. The generated recipe snapshot identifies the split
test only; it is not a cache builder. Submit each tool on its own worker:

```bash
root=/results/${PWD##*/}
pilot=integrations/nextflow/pilot/rust
submit=(sbatch --parsable -p benchmark --exclusive -N1 -c16 -t 00:25:00 -D "$root" -o "$root/log/rust-%j.txt")
"${submit[@]}" -w dev-sl-w2 "$pilot/run.sh" fastvep
"${submit[@]}" -w dev-sl-w3 "$pilot/run.sh" veprs
```

After each PASS, append its job ID to the same command to time the
[local merge profile](local-merge.config) using the existing direct output.
Use `scratch.sh <tool> <original-job-id>` on that worker for the isolated replay.
The local directory must be writable and accessible inside Apptainer. Keep
the launch directory and normal work tree on shared storage for resume.
