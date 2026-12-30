"""Review existing VEP pairs first. Run new timings only on request."""

import argparse
import math
import subprocess as sp
from pathlib import Path

import pysam
import yaml
from common import SCORES, check_ref, main, note, schema, settings, timed
from review import review


def check(path):
    # Four SpliceAI delta scores are separate columns in VEP 115 VCF output.
    expected = [field for fields in SCORES.values() for field in fields]
    seen = set()
    note("Checking that plugin fields contain actual numeric scores")
    with pysam.VariantFile(path) as vcf:
        fields = schema(vcf.header)
        absent = set(expected) - set(fields)
        if absent:
            raise ValueError(f"Missing CSQ fields: {sorted(absent)}")
        indices = {k: fields.index(k) for k in expected}
        for rec in vcf:
            for csq in rec.info.get("CSQ") or ():
                if not csq or csq == ".":
                    continue
                row = csq.split("|")
                for name, i in indices.items():
                    if name in seen or i >= len(row):
                        continue
                    for value in row[i].split("&"):
                        try:
                            if math.isfinite(float(value)):
                                seen.add(name)
                        except ValueError:
                            pass
                if len(seen) == len(expected):
                    print(
                        "At least one numeric score for each of:", ", ".join(expected)
                    )
                    return
    raise ValueError(
        f"No numeric scores observed for {sorted(set(expected) - seen)}; check resources and coverage"
    )


def run(args):
    cache = args.cache.resolve()
    source = args.input.resolve()
    out = args.output.resolve()
    p = settings()
    with pysam.VariantFile(source) as variants:
        samples = len(variants.header.samples)
        if "CSQ" in variants.header.info:
            raise ValueError("Use unannotated input without a CSQ declaration")
    counts = {}
    for key, path in [("input", source), ("cache", cache / "vcfcache_annotated.bcf")]:
        listing = sp.check_output(["bcftools", "index", "-s", path], text=True)
        counts[key] = {
            line.split()[0]: int(line.split()[2]) for line in listing.splitlines()
        }
    total = sum(counts["input"].values())
    if set(counts["cache"]) == {"22"} and set(counts["input"]) != {"22"}:
        raise ValueError("Use only a chromosome 22 input with the pilot cache")
    if not total or not counts["input"].keys() & counts["cache"].keys():
        raise ValueError("Empty input or no contigs shared with cache")
    if any(c.startswith("chr") for c in counts["input"]):
        raise ValueError("Expected unprefixed GRCh37-lite input; check names first")
    if out.exists():
        raise ValueError("Choose a fresh output directory")
    check_ref(source, p)
    out.mkdir(parents=True)
    order = ["cached", "direct"] if args.cached_first else ["direct", "cached"]
    times = {}
    for arm in order:
        cmd = [
            "vcfcache",
            "annotate",
            "-i",
            source,
            "-o",
            out / (arm + ".bcf"),
            "-a",
            cache,
            "-y",
            "params.yaml",
            "--statistics",
            "light",
            "--stats-dir",
            out / arm,
        ]
        if arm == "direct":
            cmd.append("--uncached")
        times[arm] = timed(arm, cmd, out / (arm + ".log"))["wall_s"]
    (stats,) = (out / "cached").glob("*_vcstats/compare_stats.yaml")
    data = yaml.safe_load(stats.read_text())["variant_counts"]
    if data["input_variants"] != total:
        raise ValueError("Inconsistent counts")
    review(
        out,
        out,
        original=dict(
            samples=samples,
            records=total,
            first=order[0],
            direct_s=times["direct"],
            cached_s=times["cached"],
            hits=total - data["missing_variants"],
        ),
    )


def subset(args):
    """Prepare a separate, untimed selected cohort; no sample names in reports."""
    ids = args.samples.read_text().splitlines()
    if not ids or any(not name.strip() for name in ids) or len(set(ids)) != len(ids):
        raise ValueError("Supply one distinct sample name per line")
    if args.output.suffix != ".bcf" or any(
        Path(str(args.output) + suffix).exists() for suffix in ("", ".csi", ".tbi")
    ):
        raise ValueError("Choose a fresh .bcf output path")
    with pysam.VariantFile(args.input) as src:
        if "GT" not in src.header.formats or "CSQ" in src.header.info:
            raise ValueError("Expected unannotated, genotyped input")
        if not set(ids) <= set(src.header.samples):
            raise ValueError("One or more requested samples are absent")
    import tempfile

    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        selected = Path(tmp) / "selected.bcf"
        ready = Path(tmp) / "ready.bcf"
        # Select first so the filter uses recalculated AC/AN, not cohort-wide INFO.
        sp.run(
            [
                "bcftools",
                "view",
                "--no-version",
                "-S",
                args.samples,
                "-a",
                "-Ob",
                "-o",
                selected,
                args.input,
            ],
            check=True,
        )
        sp.run(
            [
                "bcftools",
                "view",
                "--no-version",
                "-c",
                "1:nref",
                "-Ob",
                "-W",
                "-o",
                ready,
                selected,
            ],
            check=True,
        )
        with pysam.VariantFile(ready) as src:
            if list(src.header.samples) != ids:
                raise ValueError("Unexpected sample selection or order")
            n = 0
            for rec in src:
                if not any(
                    g and g > 0
                    for sample in rec.samples.values()
                    for g in (sample.get("GT") or ())
                ):
                    raise ValueError(
                        "Retained site lacks a called ALT; inspect GT and AC locally"
                    )
                n += 1
            if not n:
                raise ValueError("No ALT calls in selected subset")
        ready.rename(args.output)
        Path(str(ready) + ".csi").rename(str(args.output) + ".csi")
    note(
        f"Prepared {len(ids)} samples, {n} records; review cohort-specific INFO locally"
    )


def cli():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    checkp = sub.add_parser("check")
    checkp.add_argument("file", type=Path)
    audit = sub.add_parser(
        "review", help="Reassess a saved v1 or v2 pair without running VEP"
    )
    audit.add_argument("pair", type=Path)
    audit.add_argument("output", type=Path)
    audit.add_argument("--input", type=Path)
    audit.add_argument("--cache", type=Path)
    audit.add_argument(
        "--save-groups",
        action="store_true",
        help="Save private hit and miss input BCFs for an optional matched-size cost probe",
    )
    select = sub.add_parser(
        "subset", help="Select donors and called ALT alleles before timing"
    )
    for arg in ("input", "samples", "output"):
        select.add_argument(arg, type=Path)
    pair = sub.add_parser("run")
    for arg in ("cache", "input", "output"):
        pair.add_argument(arg, type=Path)
    pair.add_argument("--cached-first", action="store_true")
    args = parser.parse_args()
    if args.action == "check":
        check(args.file)
    elif args.action == "subset":
        subset(args)
    elif args.action == "review":
        if bool(args.input) != bool(args.cache) or (
            args.save_groups and not args.input
        ):
            parser.error("Supply both --input and --cache for optional lookup replay")
        if (
            not (args.pair / "direct.bcf").is_file()
            or not (args.pair / "cached.bcf").is_file()
        ):
            raise ValueError(
                "Point to the original pair directory with direct.bcf and cached.bcf"
            )
        args.output.mkdir(parents=True, exist_ok=False)
        review(args.pair, args.output, args.input, args.cache, split=args.save_groups)
    else:
        run(args)


if __name__ == "__main__":
    main(cli)
