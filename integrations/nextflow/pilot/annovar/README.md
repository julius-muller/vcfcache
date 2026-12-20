# ANNOVAR RefGene compatibility check

Local, host-only smoke test of VCFcache's split interface for **biallelic**
GRCh38 VCFs. Requires a private ANNOVAR installation. This is not a test of
the DKFZ custom-column workflow, hg19, a multi-database clinical recipe or
a container. Nothing here redistributes ANNOVAR or its reference data.

## Results

Single measurements (seconds), public KPGP-00128, using the same exome and
panel intervals as the [VEP pilot](../README.md). All four outputs had identical
ordered records including INFO order, FORMAT and samples after bcftools decoding.
INFO/FORMAT declarations and the column header also matched. See
[controls.tsv](controls.tsv) for hashes. This does not imply identical compressed
files or prove equivalence on other inputs.

| Subset | Hits / total | Direct | Standalone | Split Bash | Nextflow |
|---|---:|---:|---:|---:|---:|
| Panel | 257 / 289 | 3.39 | 3.49 | 3.67 | 10.35 |
| Exome | 68,577 / 74,215 | 13.46 | 5.43 | 6.01 | 10.54 |

These are **compatibility controls**, not manuscript speedups. For each
subset we removed the VEP pilot's exact miss keys from that sample to create
a tiny test blueprint, then annotated those sites anew with ANNOVAR. No VEP
annotations were reused. This fixes the hit fraction by construction and
understates the cost of accessing a full cache. Cache construction and
validation are outside the timer. Direct runs the full input through the
same adapter; standalone and direct both convert BCF to indexed VCF.gz.
Nextflow starts a fresh JVM and publishes files. The paths ran once in
fixed order, on a workstation, without Slurm or containers.

## Reproduce

Use the development branch in an active environment, Perl, bcftools (tested
1.22), Nextflow (25.10.2), Java 21 and GNU core utilities. Supply the original
VCF.gz + TBI and lookup misses VCF.gz + TBI for a mixed case, both indexed.
Use absolute paths without spaces. Start at the repository root:

```bash
export ANNOVAR_DIR=/private/path/to/annovar
pilot="$PWD/integrations/nextflow/pilot/annovar"
export ANNOVAR_RUNNER="$pilot/annotate.sh"
input=/absolute/path/input.vcf.gz
misses=/absolute/path/lookup/misses.vcf.gz
(cd "$ANNOVAR_DIR" && sha256sum -c "$pilot/refgene.sha256")
work=$(mktemp -d)
cd "$work"
bcftools isec -C -c none -w1 -Ob -o training.bcf "$input" "$misses"
bcftools index training.bcf
vcfcache blueprint-init -i training.bcf -o sites -y "$pilot/params.yaml"
vcfcache cache-build -d sites -n refgene -a "$pilot/annotation.yaml" -y "$pilot/params.yaml"
bash "$pilot/check.sh" "$input" sites/cache/refgene
```

Check the four times in `elapsed_ns.tsv` only after a successful exit.
The check compares the ordered `bcftools view -H` digests and sorted
INFO/FORMAT definitions plus #CHROM. Keep the work directory private.

## Compatibility limits

- The tested `table_annovar.pl -vcfinput` writes `ANNOVAR_DATE=2022-08-02`
  from the script version, not the day of the run. The annotation and database
  files are pinned by [SHA-256](refgene.sha256), not by that field alone.
- For empty INFO (including the sites-only blueprint), the tool produces
  `.;ANNOVAR_DATE=...`. The adapter removes only this leading empty sentinel
  before BCF encoding. It does not discard missing annotation values.
- A two-ALT probe emitted two sets of the same INFO keys, delimited by
  `ALLELE_END`. The adapter rejects multi-ALT records before annotation.
  Do not silently flatten them into a dictionary or split input for this test.
- Use only a fresh cache for this protocol and data snapshot. Additional
  protocols, caller-specific INFO, pre-annotated inputs and custom columns
  require their own equivalence checks.

Citation: Wang K, Li M, Hakonarson H. ANNOVAR: Functional annotation of genetic
variants from next-generation sequencing data. *Nucleic Acids Research*.
2010;38:e164.
