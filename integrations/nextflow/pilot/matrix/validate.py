"""Audit both cached paths against direct annotation before accepting timings."""

import collections
import csv
import json
import subprocess
import sys
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / "benchmarks/campaign"))
import snpeff_compare as eff  # noqa: E402
import vep116_compare as vep  # noqa: E402


def header(path):
    """Read annotation declarations and sample names, excluding command metadata."""
    lines = subprocess.check_output(["bcftools", "view", "-h", path], text=True)
    return sorted(
        s
        for s in lines.splitlines()
        if s.startswith(("##INFO=", "##FORMAT=", "##FILTER=", "#CHROM"))
    )


def tags(row):
    """Parse INFO without losing repeated keys silently."""
    values = row[7].split(";")
    result = dict(x.partition("=")[::2] for x in values)
    if len(result) != len(values):
        raise ValueError("Duplicate INFO tag")
    return result


def compare(a, b, tool, fmt):
    """Classify one ordered pair, rejecting unexplained differences."""
    if a == b:
        return "identical"
    if a[:7] != b[:7] or a[8:] != b[8:]:
        raise ValueError("Changed order, fixed fields or sample data")
    x, y = tags(a), tags(b)
    if x == y:
        return "INFO_order"
    if tool == "vep116":
        fields, real = vep.csq_diff(x.pop("CSQ", ""), y.pop("CSQ", ""), fmt)
        if (
            x == y
            and fields
            and not real - {"HGNC_ID"}
            and not fields - {"HGNC_ID", "CLIN_SIG"}
        ):
            return "+".join(sorted(fields))
    if tool == "snpeff":
        warnings = eff.ann_diff(x.pop("ANN", ""), y.pop("ANN", ""))
        if x == y and warnings == {"WARNING_TRANSCRIPT_MULTIPLE_STOP_CODONS"}:
            return "ANN_warning"
    raise ValueError("Unexpected INFO difference")


def audit(out, tool, expected):
    """Check execution, variant counts and both outputs against direct annotation."""
    stats = json.loads((out / "C.lookup.json").read_text())
    misses = yaml.safe_load((out / "S.yaml").read_text())["variant_counts"][
        "missing_variants"
    ]
    if not (
        0 < misses == stats["missing_variants"] < expected
        and stats["hits"] + misses == expected
    ):
        raise ValueError("Hit/miss count mismatch")
    for arm, count in (("C", 3), ("D", 1)):
        with (out / f"{arm}.trace").open() as stream:
            tasks = list(csv.DictReader(stream, delimiter="\t"))
        if len(tasks) != count or any(t["status"] != "COMPLETED" for t in tasks):
            raise ValueError("Unexpected or reused task")
    paths = [f"{arm}.vcf.gz" for arm in "DCS"]
    if not header(paths[0]) == header(paths[1]) == header(paths[2]):
        raise ValueError("INFO, FORMAT, FILTER or samples differ")
    fmt = vep.csq_format(paths[0]) if tool == "vep116" else []
    counts = {arm: collections.Counter() for arm in "CS"}
    n = 0
    for rows in zip(*(vep.records(p) for p in paths), strict=True):
        n += 1
        for arm, row in zip("CS", rows[1:], strict=True):
            try:
                counts[arm][compare(rows[0], row, tool, fmt)] += 1
            except ValueError as exc:
                raise ValueError(f"{arm} record {n}: {exc}") from exc
    if n != expected:
        raise ValueError(f"Only {n}/{expected} records")
    (out / "comparison.json").write_text(json.dumps(counts, indent=2))
    print(counts)


if __name__ == "__main__":
    audit(Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]))
