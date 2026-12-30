"""Read existing paired BCFs and logs. No annotator calls."""

import datetime as dt
import json
import math
import re
import tempfile
from collections import Counter
from contextlib import ExitStack
from itertools import zip_longest
from pathlib import Path

import pysam
import yaml
from common import note, schema, timed, write


def info_tags(text):
    tags = {}
    if text != ".":
        for item in text.split(";"):
            key, eq, value = item.partition("=")
            if key in tags:
                raise ValueError("Duplicate INFO tag; inspect locally")
            tags[key] = value if eq else None
    return tags


def compare_rendered(a, b):
    if a == b:
        return "identical"
    x, y = [r.rstrip("\n").split("\t") for r in (a, b)]
    if x[:7] != y[:7] or x[8:] != y[8:]:
        return "fixed_or_sample_difference"
    ia, ib = info_tags(x[7]), info_tags(y[7])
    order = list(ia) != list(ib)
    if ia.keys() != ib.keys():
        return "info_difference"
    if any(ia[k] != ib[k] for k in ia if k != "CSQ"):
        return "info_difference"
    if ia.get("CSQ") != ib.get("CSQ"):
        # Whole allele|gene|consequence|scores tuples, with multiplicities intact.
        if (
            not ia["CSQ"]
            or not ib["CSQ"]
            or Counter(ia["CSQ"].split(",")) != Counter(ib["CSQ"].split(","))
        ):
            return "csq_difference"
        return "both_orders_only" if order else "csq_order_only"
    return "info_order_only" if order else "other_difference"


def same_value(x, y):
    """Compare decoded scalars and vectors exactly, including each NaN position."""
    if x == y:
        return True
    if isinstance(x, tuple) and isinstance(y, tuple):
        return len(x) == len(y) and all(
            same_value(i, j) for i, j in zip(x, y, strict=True)
        )
    return (
        isinstance(x, float)
        and isinstance(y, float)
        and math.isnan(x)
        and math.isnan(y)
    )


def decoded_checks(a, b, names):
    """Return field classes only, never sample names, positions or values."""
    changed = set()
    matched_nan = set()

    def check(field, x, y):
        if x != y:
            if same_value(x, y):
                matched_nan.add(field)
            else:
                changed.add(field)

    check("QUAL", a.qual, b.qual)
    # END is reserved in pysam. Its presence and spelling are checked in
    # compare_rendered; the decoded interval end is exposed as record.stop.
    check("END", a.stop, b.stop)
    for key in a.info:
        if key not in ("CSQ", "END"):
            check("INFO", a.info[key], b.info[key])
    for name in names:
        left, right = a.samples[name], b.samples[name]
        if left.phased != right.phased:
            changed.add("FORMAT")
        # Rendered checks already require the same FORMAT keys and sample order.
        for key, value in left.items():
            check("FORMAT", value, right[key])
    return changed, matched_nan


def compare(direct, cached, expected=None):
    counts = Counter()
    rendered = decoded_only = matched_nan_records = 0
    decoded_differences = Counter()
    nan_fields = Counter()
    with pysam.VariantFile(direct) as left, pysam.VariantFile(cached) as right:
        names = list(left.header.samples)
        if names != list(right.header.samples):
            raise ValueError("Sample names or order differ")
        if schema(left.header) != schema(right.header):
            raise ValueError("CSQ field layout differs")
        for group in ("info", "formats", "filters"):

            def definitions(header, group):
                return {
                    k: str(v.record).strip() for k, v in getattr(header, group).items()
                }

            if definitions(left.header, group) != definitions(right.header, group):
                raise ValueError(f"{group} declarations differ; inspect locally")
        for n, (a, b) in enumerate(zip_longest(left, right), 1):
            if a is None or b is None:
                raise ValueError("Different output record counts")
            kind = compare_rendered(str(a), str(b))
            same_text = kind == "identical"
            rendered += not same_text
            # Pysam can round floats during rendering. Check decoded values too.
            if kind in {
                "identical",
                "info_order_only",
                "csq_order_only",
                "both_orders_only",
            }:
                changed, matched_nan = decoded_checks(a, b, names)
                decoded_differences.update(changed)
                nan_fields.update(matched_nan)
                matched_nan_records += bool(matched_nan)
                if changed:
                    decoded_only += same_text
                    kind = (
                        "fixed_or_sample_difference"
                        if "FORMAT" in changed
                        else "numeric_or_info_difference"
                    )
            counts[kind] += 1
            if n % 10000 == 0:
                note(f"Compared {n:,} records")
    n = sum(counts.values())
    if not n or (expected is not None and n != expected):
        raise ValueError("Empty outputs or unexpected record count")
    order = sum(v for k, v in counts.items() if k.endswith("_only"))
    unexplained = n - counts["identical"] - order
    return dict(
        records=n,
        samples=len(names),
        categories=dict(counts),
        different_rendered_records=rendered,
        decoded_only_differences=decoded_only,
        decoded_difference_fields=dict(decoded_differences),
        matched_nan_records=matched_nan_records,
        matched_nan_fields=dict(nan_fields),
        order_only=order,
        unexplained=unexplained,
    )


def stages(pair, arm):
    logs = list((pair / arm).glob("*_vcstats/workflow.log")) + [pair / (arm + ".log")]
    result = {}
    for file in logs:
        if not file.is_file():
            continue
        stamps = {}
        with file.open(errors="replace") as log:
            for line in log:
                stamp = re.match(r"^\[(?:(\d{4}-\d\d-\d\d) )?(\d\d:\d\d:\d\d)", line)
                if stamp:
                    when = dt.datetime.fromisoformat(
                        (stamp[1] or "2000-01-01") + "T" + stamp[2]
                    )
                    for marker, token in (
                        ("Step 1/4:", "lookup"),
                        ("Step 2/4:", "select"),
                        ("Step 3/4:", "misses"),
                        ("Step 4/4:", "merge"),
                        ("Workflow completed successfully", "end"),
                    ):
                        if marker in line:
                            stamps[token] = when
                for field, pattern in (
                    ("workflow_s", r"Workflow completed successfully in ([\d.]+)s"),
                    (
                        "recipe_including_stream_wait_s",
                        r"Recipe finished ([\d.]+)s after",
                    ),
                    ("gather_s", r"Gathered .* in ([\d.]+)s"),
                    (
                        "validation_s",
                        r"Recipe identity/FORMAT validation completed in ([\d.]+)s",
                    ),
                    ("planning_s", r"Planned .* in ([\d.]+)s"),
                    ("recipe_command_s", r"Command completed in ([\d.]+)s: .+"),
                ):
                    if (
                        field == "recipe_command_s"
                        and arm == "cached"
                        and not ("misses" in stamps and "merge" not in stamps)
                    ):
                        continue
                    match = re.search(pattern, line)
                    if match:
                        result.setdefault(field, float(match[1]))
        for field, start, end in (
            ("overlay_interval_s", "lookup", "select"),
            ("select_interval_s", "select", "misses"),
            ("wait_for_recipe_s", "misses", "merge"),
            ("merge_to_end_s", "merge", "end"),
        ):
            if start in stamps and end in stamps:
                delta = (stamps[end] - stamps[start]).total_seconds()
                if delta < 0 and stamps[start].year == 2000:
                    delta += 86400
                if delta >= 0:
                    result.setdefault(field, delta)
    return result or None


def recorded(pair):
    results = {}
    path = pair / "result.json"
    if path.exists():
        data = json.loads(path.read_text())
        for key in (
            "first",
            "direct_s",
            "cached_s",
            "hits",
            "records",
            "samples",
            "different_rendered_records",
        ):
            if key in data:
                results[key] = data[key]
    files = list((pair / "cached").glob("*_vcstats/compare_stats.yaml"))
    if len(files) == 1:
        counts = yaml.safe_load(files[0].read_text())["variant_counts"]
        n = counts["input_variants"]
        for key, num in (("records", n), ("hits", n - counts["missing_variants"])):
            if key in results and results[key] != num:
                raise ValueError("Run statistics disagree; check pair directory")
            results[key] = num
    return results


def profile(rec):
    alts = rec.alts or ()
    symbolic = not alts or any(
        a == "*" or a.startswith("<") or "[" in a or "]" in a for a in alts
    )
    if symbolic:
        kind = "symbolic_or_other"
    elif all(len(a) == len(rec.ref) for a in alts):
        kind = "SNV" if len(rec.ref) == 1 else "MNV"
    else:
        delta = max(abs(len(a) - len(rec.ref)) for a in alts)
        kind = "indel_" + (
            "1"
            if delta == 1
            else "2-9" if delta < 10 else "10-49" if delta < 50 else "50+"
        )
    n = len(alts)
    carriers = sum(
        any(g is not None and g > 0 for g in (s.get("GT") or ()))
        for s in rec.samples.values()
    )
    return (
        "type:" + kind,
        "alt_count:" + (str(n) if n < 3 else "3+"),
        "carriers:"
        + (
            "unknown"
            if "GT" not in rec.format
            else (
                str(carriers)
                if carriers < 2
                else "2-5" if carriers <= 5 else "6-20" if carriers <= 20 else "21+"
            )
        ),
    )


def key(r):
    return r.contig, r.pos, r.ref, r.alts


def replay(pair, source, cache, out, summary, split=False):
    # Recreate actual routing without VEP. Miss records must be an ordered subsequence.
    if "hits" not in summary:
        raise ValueError("Need original hit counts to verify lookup replay")
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        bundle = Path(tmp) / "lookup"
        timed(
            "Lookup only (no VEP)",
            [
                "vcfcache",
                "lookup",
                "-a",
                cache,
                "-i",
                source,
                "-o",
                bundle,
                "--format",
                "bcf",
                "--threads",
                "2",
            ],
            out / "lookup.log",
        )
        stats = json.loads((bundle / "statistics.json").read_text())
        if (
            stats["hits"] != summary["hits"]
            or stats["input_variants"] != summary["records"]
        ):
            raise ValueError(
                "Replayed routing counts disagree with saved run; check cache and input"
            )
        groups = {"hit": Counter(), "miss": Counter()}
        with (
            ExitStack() as stack,
            pysam.VariantFile(source) as src,
            pysam.VariantFile(bundle / "misses.bcf") as missing,
            pysam.VariantFile(pair / "direct.bcf") as direct,
        ):
            if split:
                if min(summary["hits"], summary["misses"]) < 1:
                    raise ValueError("Both hits and misses required for cost probe")
                writers = {
                    k: stack.enter_context(
                        pysam.VariantFile(
                            Path(tmp) / (k + ".bcf"), "wb", header=src.header
                        )
                    )
                    for k in groups
                }
            if list(src.header.samples) != list(direct.header.samples):
                raise ValueError("Input samples differ from saved output")
            miss = next(missing, None)
            for rec, prev in zip_longest(src, direct):
                if rec is None or prev is None or key(rec) != key(prev):
                    raise ValueError(
                        "Input does not match saved record order and alleles"
                    )
                a, b = (str(r).rstrip("\n").split("\t") for r in (rec, prev))
                if a[:7] != b[:7] or a[8:] != b[8:]:
                    raise ValueError("Original input and direct record identity differ")
                is_miss = miss is not None and key(rec) == key(miss)
                group = "miss" if is_miss else "hit"
                groups[group].update(profile(rec))
                if split:
                    writers[group].write(rec)
                if is_miss:
                    miss = next(missing, None)
            if miss is not None:
                raise ValueError("Replayed misses are not an ordered input subset")
        if split:
            import subprocess

            for group in groups:
                part = Path(tmp) / (group + ".bcf")
                subprocess.run(["bcftools", "index", part], check=True)
                part.rename(out / part.name)
                Path(str(part) + ".csi").rename(out / (part.name + ".csi"))
    return groups


def review(pair, out, source=None, cache=None, original=None, split=False):
    note("Comparing all records and sample columns without launching VEP")
    old = recorded(pair) if original is None else original
    report = compare(pair / "direct.bcf", pair / "cached.bcf", old.get("records"))
    for k in ("records", "samples"):
        if k in old and old[k] != report[k]:
            raise ValueError(f"Original {k} count disagrees with saved files")
    if "hits" in old:
        if not 0 <= old["hits"] <= report["records"]:
            raise ValueError("Invalid hit count")
        report.update(
            hits=old["hits"],
            misses=report["records"] - old["hits"],
            hit_rate=old["hits"] / report["records"],
        )
    if old.get("direct_s") and old.get("cached_s"):
        report.update(
            direct_s=old["direct_s"],
            cached_s=old["cached_s"],
            speedup=old["direct_s"] / old["cached_s"],
        )
    if old.get("first") in ("direct", "cached"):
        report["first"] = old["first"]
    if "different_rendered_records" in old:
        report["original_difference_count"] = old["different_rendered_records"]
    report["log_intervals"] = {arm: stages(pair, arm) for arm in ("direct", "cached")}
    write(out / ("result.json" if original is not None else "review.json"), report)
    print(json.dumps(report, indent=2), flush=True)
    if source:
        groups = replay(pair, source, cache, out, report, split)
        write(out / "composition.json", groups)
        print(json.dumps(groups, indent=2), flush=True)
    if report["unexplained"]:
        raise ValueError("Unexplained differences: review locally before scaling up")
    note(
        "No unexplained record differences; review timing and reference checks separately"
    )
