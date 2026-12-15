# Your first cache in five minutes

Use a real `bcftools annotate` lookup on the **synthetic** sites packaged with VCFcache.
You'll add a reference label (`INFO/CLNVAR`) to seven records and verify the result independently.
The labels are invented, not clinical evidence. No VEP, network or large download needed.

## 1. Prepare the example

Follow [Install](install.md) for Python and bcftools. Use this same Bash session throughout.
Start in an empty working directory; the sample and reference stay untouched.

```bash
mkdir first-cache
cd first-cache
DATA=$(python -c 'from vcfcache.demo import get_demo_data_dir; print(get_demo_data_dir())')
bcftools view -Ob -W -o sample.bcf "$DATA/demo_sample.vcf.gz"
bcftools view -Ob -W -o reference.bcf "$DATA/demo_bpext.bcf"
```

## 2. Define the lookup

Save the two files below in the working directory. The recipe says **what** to compute;
the parameters say **where** to find the program and reference. The reference needs an
absolute path because the command runs in a temporary directory.

```yaml title="annotation.yaml"
genome_build: "GRCh38"
annotation_cmd: |
  ${params.annotation_tool_cmd} annotate -a "${params.reference}" \
    -c INFO/CLNVAR --pair-logic exact -Ob -W -o "${OUTPUT_BCF}" "${INPUT_BCF}"
must_contain_info_tag: CLNVAR
required_tool_version: ""
```

```yaml title="params.yaml"
genome_build: "GRCh38"
annotation_tool_cmd: "bcftools"
bcftools_cmd: "bcftools"
reference: "${EXAMPLE_REFERENCE}"
threads: 2
temp_dir: "/tmp"
```

The empty version pin is for this portable example only. Pin your tool and data releases
for real work.

## 3. Build once

```bash
export EXAMPLE_REFERENCE="$PWD/reference.bcf"
vcfcache blueprint-init -i "$DATA/demo_bp.bcf" -o sites -y params.yaml
vcfcache cache-build -d sites -n identifiers -a annotation.yaml -y params.yaml
CACHE=sites/cache/identifiers
```

## 4. Annotate and verify

```bash
vcfcache annotate -a "$CACHE" -y params.yaml -i sample.bcf -o cached.bcf --stats-dir cached
vcfcache annotate -a "$CACHE" -y params.yaml -i sample.bcf -o direct.bcf --stats-dir direct --uncached
bcftools query -f '%CHROM\t%POS\t%CLNVAR\n' cached.bcf
bcftools view -H cached.bcf > cached.records
bcftools view -H direct.bcf > direct.records
diff -u direct.records cached.records
vcfcache compare cached/sample_vcstats direct/sample_vcstats
```

Expect seven rows. The first two positions, `chr1:5` and `chr1:7`, have labels `benign`
and `pathogenic`. The first came from the cache; the second was absent from the blueprint
and got its label from the reference during this run. A dot means no label was assigned.
No output from `diff` means the records match; headers include different command histories.

Look in `cached/sample_vcstats/compare_stats.yaml` for `input_variants`, `missing_variants`
and `total_output`. Here 7 inputs minus 6 misses gives 1 hit. A miss does **not** mean a missing output record.
At this scale setup dominates, so compare correctness, not speed.

Next: [Ensembl VEP](quickstart.md), [fastVEP](fastvep.md) or [your own pipeline](../guides/own-pipeline.md).

## Optional: a public human sample

For either annotator quick start, try a small region from
[Genome in a Bottle HG002, GRCh38 v4.2.1](https://ftp.ncbi.nlm.nih.gov/giab/ftp/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/).
Start a fresh directory, with an internet connection and an HTTPS-enabled bcftools.

```bash
mkdir hg002-example
cd hg002-example
URL=https://ftp.ncbi.nlm.nih.gov/giab/ftp/release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz
bcftools view -r chr22:20000001-20100000 -Ob -W -o sample.bcf "$URL"
bcftools index -n sample.bcf
```

Expect **193 records**. If your bcftools cannot read HTTPS, download the VCF (~156 MB)
and its `.tbi` from the directory above and use the local filename in place of `"$URL"`.
Now run either quick start here, then [compare cached and direct output](../guides/verify-output.md).
Both outputs should still have 193 records. This is a correctness check, not a speed benchmark.
