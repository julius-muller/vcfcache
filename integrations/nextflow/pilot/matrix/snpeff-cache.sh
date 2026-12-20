#!/usr/bin/env bash
# Private reconstruction of the campaign blueprint, never edit a published cache.
set -euo pipefail
export LC_ALL=C.UTF-8
src=../snpeff/mission
test ! -e snpeff-utf8
mkdir snpeff-utf8
cd snpeff-utf8
src=../$src
sha256sum "$src/src/clinvar.vcf" "$src"/parts/bp-{0..11}.bcf > sources.sha256
# Select UTF-8 ClinVar records from the original annotation resource, independently
# of any evaluation sample. The original cache replaced non-ASCII characters by '?'.
LC_ALL=C grep -E '^#|[^ -~[:space:]]' "$src/src/clinvar.vcf" |
    bcftools view -Ob -W -o labels.bcf
bcftools query -f '%CHROM\t%POS\n' labels.bcf | uniq > positions.tsv
parts=("$src"/parts/bp-{0..11}.bcf)
for part in "${parts[@]}"; do
    bcftools view -H -R positions.tsv --regions-overlap 0 "$part"
done > before.tsv
bcftools concat --naive "${parts[@]}" -o raw.bcf
bcftools index raw.bcf
bcftools annotate raw.bcf -a labels.bcf -c INFO/CV_CLNDN --pair-logic exact \
       -Ob -W --threads 2 -o cache.bcf
test "$(bcftools index -n cache.bcf)" = 18869857
bcftools view -H -R positions.tsv --regions-overlap 0 cache.bcf > after.tsv
python3 - <<'PY'
from pathlib import Path
# bcftools annotate may reorder distinct alleles at the same coordinate
# inside this indexed reference, not the sample. Pair by unique allele.
def by_allele(f):
    rows = Path(f + ".tsv").read_text().splitlines()
    def allele(row):
        return tuple(row.split("\t")[:5])
    assert len(set(map(allele, rows))) == len(rows)
    return sorted(rows, key=allele)
before, after = map(by_allele, ("before","after"))
assert len(before)==len(after)
changed=0
for old, new in zip(before, after):
    if old == new:
        continue
    a, b = old.split("\t"), new.split("\t")
    assert a[:7]==b[:7]
    def tags(r):
        return dict(x.partition("=")[::2] for x in r[7].split(";"))
    x, y = tags(a), tags(b)
    assert x.pop("CV_CLNDN")==y.pop("CV_CLNDN").encode("ascii","replace").decode()
    assert x==y
    changed+=1
assert changed==93, changed
print("Only UTF-8 label restorations:",changed)
PY
sha256sum cache.bcf cache.bcf.csi > cache.sha256
touch READY
