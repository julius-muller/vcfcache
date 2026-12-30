"""Bounded direct-only diagnostics. Never use these cells as a cached speedup."""

import argparse
import re
import shlex
import subprocess as sp
from pathlib import Path

import pysam
import yaml
from common import SCORES, check_ref, count, main, note, schema, settings, timed, write
from review import compare

CELLS = {
    "all38": (38, list(SCORES)),
    "all8": (8, list(SCORES)),
    "all1": (1, list(SCORES)),
    "base8": (8, []),
    "cadd8": (8, ["CADD"]),
    "splice8": (8, ["SpliceAI"]),
    "alpha8": (8, ["AlphaMissense"]),
}


def sample(source, out, size):
    n = count(source)
    if n == 0:
        raise ValueError("Empty input")
    keep = min(size, n)
    # Evenly spaced indices, including the full range of the chromosome.
    indices = {((2 * i + 1) * n) // (2 * keep) for i in range(keep)}
    with pysam.VariantFile(source) as src:
        if "CSQ" in src.header.info:
            raise ValueError("Expected unannotated input")
        with pysam.VariantFile(out, "wb", header=src.header) as dst:
            for j, rec in enumerate(src):
                if rec.contig != "22":
                    raise ValueError("Use only chromosome 22 for these diagnostics")
                if j in indices:
                    dst.write(rec)
    sp.run(["bcftools", "index", out], check=True)
    if count(out) != keep or j + 1 != n:
        raise ValueError("Check input index and record count")
    return keep


def recipe(cell, p, folder):
    # Derive direct diagnostic commands from this kit's recipe, never from a cache.
    forks, wanted = CELLS[cell]
    template = yaml.safe_load(Path(__file__).with_name("annotation.yaml").read_text())[
        "annotation_cmd"
    ]
    lines = []
    found = set()
    for line in template.splitlines():
        if line.strip().startswith("--plugin "):
            name = line.split('"')[1].split(",")[0]
            if name not in wanted:
                continue
            found.add(name)
        lines.append(line)
    if set(wanted) != found:
        raise ValueError("Unexpected plugin template")
    cmd = "\n".join(lines)
    for k, v in dict(p, vep_forks=forks).items():
        if "${params." + k + "}" not in cmd:
            continue
        if not re.fullmatch(r"[a-zA-Z0-9_./:+-]+", str(v)):
            raise ValueError(f"Use simple paths and commands for {k}")
        cmd = cmd.replace("${params." + k + "}", str(v))
    cmd = (
        cmd.replace("${INPUT_BCF}", "../subset.bcf")
        .replace("${OUTPUT_BCF}", "output.bcf")
        .replace("${AUXILIARY_DIR}", ".")
    )
    if "${" in cmd:
        raise ValueError("Unresolved VEP recipe parameter")
    return [
        "bash",
        "-euo",
        "pipefail",
        "-c",
        "cd " + shlex.quote(str(folder)) + "\n" + cmd,
    ]


def diagnose():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--records", type=int, default=1000)
    parser.add_argument("--timeout", type=int, default=900, help="Seconds per VEP cell")
    parser.add_argument("--cells", nargs="+", choices=CELLS, default=["all38", "all8"])
    parser.add_argument("--params", default="params.yaml")
    parser.add_argument(
        "--compare-to",
        type=Path,
        help="A prior diagnostic directory using exactly the same subset",
    )
    args = parser.parse_args()
    if (
        not 1 <= args.records <= 1000
        or args.timeout < 1
        or len(set(args.cells)) != len(args.cells)
    ):
        parser.error("Use 1–1000 records, positive timeout and distinct cells")
    out = args.output.resolve()
    p = settings(args.params)
    version = sp.check_output(
        ["bash", "-eo", "pipefail", "-c", p["tool_version_command"]], text=True
    ).strip()
    if version != "115.2":
        raise ValueError("Check VEP version: expected 115.2")
    out.mkdir(parents=True, exist_ok=False)
    subset = out / "subset.bcf"
    n = sample(args.input, subset, args.records)
    if args.compare_to:
        with (
            pysam.VariantFile(subset) as a,
            pysam.VariantFile(args.compare_to / "subset.bcf") as b,
        ):
            if list(a.header.samples) != list(b.header.samples) or list(
                map(str, a)
            ) != list(map(str, b)):
                raise ValueError(
                    "Storage comparison requires the identical input subset"
                )
    check_ref(subset, p)
    results = {"records": n, "cells": {}}
    baseline = None
    for cell in args.cells:
        folder = out / cell
        folder.mkdir()
        note(f"Direct-only diagnostic: {cell}, {n} records, timeout {args.timeout}s")
        metrics = timed(
            cell, recipe(cell, p, folder), folder / "vep.log", timeout=args.timeout
        )
        output = folder / "output.bcf"
        if count(output) != n:
            raise ValueError("VEP record count changed")
        with pysam.VariantFile(output) as v:
            fields = schema(v.header)
            if not all(
                name in fields for plugin in CELLS[cell][1] for name in SCORES[plugin]
            ):
                raise ValueError("Missing expected plugin fields")
        if cell.startswith("all"):
            if baseline:
                metrics["vs_first_full_recipe"] = compare(baseline, output, n)
            else:
                baseline = output
        if args.compare_to:
            metrics["vs_previous"] = compare(
                args.compare_to / cell / "output.bcf", output, n
            )
        results["cells"][cell] = metrics
        write(folder / "cell.json", metrics)
        if any(
            metrics[k]["unexplained"]
            for k in ("vs_first_full_recipe", "vs_previous")
            if k in metrics
        ):
            raise ValueError("Diagnostic outputs changed; review locally")
    write(out / "diagnostics.json", results)
    note("Diagnostics complete. Only timings with the same input are comparable.")


if __name__ == "__main__":
    main(diagnose)
