"""Fail each paired benchmark on any unexplained record or schema change."""

import collections
import json
import subprocess
import sys
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "benchmarks/campaign"))
import vep116_compare as comparator  # noqa: E402


def header(path):
    """Extract the exact CSQ declaration and ordered sample names."""
    lines = subprocess.check_output(["bcftools", "view", "-h", str(path)], text=True)
    return [
        s for s in lines.splitlines() if s.startswith(("##INFO=<ID=CSQ,", "#CHROM"))
    ]


def check(out, keys, expected):
    """Compare every record with the first arm, retaining exception counts."""
    paths = [key + ".vcf.gz" for key in keys]
    first = header(paths[0])
    if len(first) != 2 or any(header(p) != first for p in paths[1:]):
        raise ValueError("CSQ or sample header mismatch")
    fmt = comparator.csq_format(paths[0])
    missing = set()
    for key in keys:
        if key.startswith("D"):
            continue
        if key.startswith("A"):
            count = yaml.safe_load((out / (key + ".yaml")).read_text())[
                "variant_counts"
            ]["missing_variants"]
        else:
            count = json.loads((out / (key + ".lookup.json")).read_text())[
                "missing_variants"
            ]
        missing.add(count)
    if len(missing) != 1 or not 0 < next(iter(missing)) < expected:
        raise ValueError(f"Inconsistent miss counts: {missing}")
    counts = {key: collections.Counter() for key in keys[1:]}
    n = 0
    for group in zip(*(comparator.records(p) for p in paths), strict=True):
        n += 1
        a = group[0]
        for key, b in zip(keys[1:], group[1:], strict=True):
            if a == b:
                label = "identical"
            elif a[:7] != b[:7] or a[8:] != b[8:]:
                raise ValueError(
                    f"{key}: changed fixed columns, order or FORMAT at record {n}"
                )
            else:
                x, y = comparator.info(a), comparator.info(b)
                left, right = x.pop("CSQ", ""), y.pop("CSQ", "")
                if x != y:
                    raise ValueError(f"{key}: changed supplementary INFO at record {n}")
                fields, real = comparator.csq_diff(left, right, fmt)
                if real - {"HGNC_ID"} or fields - {"HGNC_ID", "CLIN_SIG"}:
                    raise ValueError(
                        f"{key}: unexpected CSQ change at record {n}: {fields}"
                    )
                label = "+".join(sorted(fields)) or "INFO order"
            counts[key][label] += 1
    if n != expected:
        raise ValueError(f"Expected {expected} records, compared {n}")
    result = dict(
        reference=keys[0], records=n, misses=missing.pop(), comparisons=counts
    )
    (out / (keys[0] + ".comparison.json")).write_text(json.dumps(result, indent=2))
    print(result)


if __name__ == "__main__":
    check(Path(sys.argv[1]), sys.argv[3:], int(sys.argv[2]))
