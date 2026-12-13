#!/usr/bin/env python3
"""Collect the benchmark results from the two Slurm clusters into data/.

Every timed job (campaign/cohort40.sh, measure mode) leaves one folder per genome with
  runs.tsv     sample, arm, records, misses, wall_s, digest, host, peak_gb   (no header)
  compare.tsv  sample, arm, category, value                                   (no header)
This script fetches those folders (read only, over ssh) and writes three tidy tables:

  data/runs.tsv     one row per timed run (also arms that were killed, status != ok)
  data/compare.tsv  one row per cached run and comparison category (cached vs direct output)
  data/genomes.tsv  the genomes and their misses against both caches (campaign/cohort40_prep.sh)
  data/builds.tsv   one row per cache part annotated before the campaign (cohort40.sh part mode, and
                    the VEP 116.3 and SnpEff mission parts): records, wall time, node (16 threads)
  data/caches.tsv   records of the caches: the blueprint, the annotated sites beyond it, and those of
                    the 6 training genomes (the cohort cache = blueprint + training sites)

Experiments (column `experiment`):
  campaign     ITCCprod (Intel Broadwell, 16 cores, 30 GB per node): 40 genomes x 4 annotators,
               scenarios full / light / vanilla; results/cohort40/<annotator>[_<scenario>]/wgs_<sample>;
               and (full scenario) the same genomes restricted to an exome and a panel (column assay:
               wgs, wes, panel), results/cohort40/<annotator>/{wes_<sample>,panel_<sample>_r<repeat>}
  calibration  ITCCdev (AMD EPYC Rome, 16 cores, 31 GB per node): 6 of the 40 genomes, full scenario,
               the same script; results/cohort40/<annotator>/wgs_<sample>
  scaling      ITCCdev: 2 genomes, full scenario, cores 1-16 and memory limits (campaign/scale_submit.sh);
               results/scale/<annotator>/c<cores>[_m<GB>][_r<repeat>]/wgs_<sample>

A scenario or assay of the campaign is written only when all 40 genomes of all 4 annotators are complete
(--partial writes what there is). Usage: python benchmarks/harvest.py [--partial] [--raw DIR]
"""

from __future__ import annotations

import argparse
import io
import re
import subprocess
import sys
import tarfile
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
ROOT = "/mnt/data/slurm-results"  # on both head nodes (= /results on the workers)
CLUSTERS = {  # name: ssh target, paths (globs below ROOT)
    "itccprod": (
        "ubuntu@10.133.241.128",
        [
            "cohort40/*/wgs_*/runs.tsv",
            "cohort40/*/wgs_*/compare.tsv",
            "cohort40/*/wes_*/runs.tsv",
            "cohort40/*/wes_*/compare.tsv",
            "cohort40/*/panel_*/runs.tsv",
            "cohort40/*/panel_*/compare.tsv",
            "cohort40/prep/missrate.tsv",
            "cohort40/*/parts/*.tsv",
            "vep116/mission/parts.tsv",
            "snpeff/mission/parts.tsv",
            "cohort40/logs/measure-fastvep-*.out",
        ],
    ),
    "itccdev": (
        "ubuntu@10.133.255.21",
        [
            "cohort40/*/wgs_*/runs.tsv",
            "cohort40/*/wgs_*/compare.tsv",
            "scale/*/*/wgs_*/runs.tsv",
            "scale/*/*/wgs_*/compare.tsv",
            "cohort40/logs/scale-*.out",
        ],
    ),
}
ANNOTATORS = ["fastvep", "veprs", "vep116", "snpeff"]
PARTS = [
    "full",
    "light",
    "vanilla",
    "wes",
    "panel",
]  # scenarios on whole genomes, then assays
PANEL_REPS = 3
THREADS = (
    8  # annotator and bcftools threads of campaign and calibration runs (16-core nodes)
)
RUN_COLS = [
    "experiment",
    "cluster",
    "scenario",
    "assay",
    "annotator",
    "sample",
    "cores",
    "threads",
    "mem_gb",
    "repeat",
    "arm",
    "status",
    "records",
    "misses",
    "wall_s",
    "peak_gb",
    "digest",
    "host",
]
CMP_COLS = [
    "experiment",
    "cluster",
    "scenario",
    "assay",
    "annotator",
    "sample",
    "cores",
    "mem_gb",
    "repeat",
    "arm",
    "category",
    "value",
]


def fetch(cluster: str, dest: Path) -> None:
    """Copy the result files of one cluster into dest/<cluster>, keeping their paths."""
    target, globs = CLUSTERS[cluster]
    inner = f"cd {ROOT} && tar cf - $(ls -d {' '.join(globs)} 2>/dev/null)"
    cmd = [
        "ssh",
        "-o",
        "ConnectTimeout=40",
        target,
        "sudo -n -u appuser bash -c " + quote(inner),
    ]
    for _attempt in range(3):  # a running job may rewrite a file while tar reads it
        r = subprocess.run(cmd, capture_output=True)
        if r.returncode == 0:
            break
    else:
        sys.exit(f"{cluster}: fetch failed: {r.stderr.decode(errors='replace')[-500:]}")
    tar = r.stdout
    out = dest / cluster
    out.mkdir(parents=True, exist_ok=True)
    with tarfile.open(fileobj=io.BytesIO(tar)) as t:
        t.extractall(out, filter="data")


def quote(s: str) -> str:
    """Quote a string for a remote shell."""
    return "'" + s.replace("'", "'\"'\"'") + "'"


def read_tsv(p: Path) -> list[list[str]]:
    """Rows of a headerless tsv."""
    return [
        line.rstrip("\n").split("\t")
        for line in p.read_text().splitlines()
        if line.strip()
    ]


def failed_arms(logs: Path, annotator: str, tag: str, sample: str) -> dict[str, str]:
    """Arms a scaling job reported as FAILED (latest job of that tag), with the reason."""
    jobs = sorted(
        logs.glob(f"scale-{annotator}-{tag}-{sample}-*.out"),
        key=lambda p: int(p.stem.rsplit("-", 1)[1]),
    )
    if not jobs:
        return {}
    text = jobs[-1].read_text(errors="replace")
    reason = "oom_killed" if "oom_kill" in text else "failed"
    return {a: reason for a in re.findall(r"^FAILED (\S+)$", text, re.M) if a != "arms"}


def collect(raw: Path) -> tuple[list[dict], list[dict]]:
    """Runs and comparisons of every fetched folder, as table rows."""
    runs: list[dict] = []
    cmps: list[dict] = []

    def add(
        base: dict,
        folder: Path,
        expected: list[str] | None = None,
        logs: Path | None = None,
        tag: str = "",
    ) -> None:
        """Rows of one genome folder (and the arms its job log reports as failed)."""
        rows = read_tsv(folder / "runs.tsv") if (folder / "runs.tsv").exists() else []
        seen = set()
        for sample, arm, records, misses, wall, digest, host, peak in rows:
            seen.add(arm)
            runs.append(
                {
                    **base,
                    "sample": sample,
                    "arm": arm,
                    "status": "ok",
                    "records": records,
                    "misses": misses,
                    "wall_s": f"{float(wall):.1f}",
                    "peak_gb": peak,
                    "digest": digest,
                    "host": host,
                }
            )
        if expected and logs is not None:
            sample = folder.name.removeprefix("wgs_")
            for arm, why in failed_arms(logs, base["annotator"], tag, sample).items():
                if arm in expected and arm not in seen:
                    runs.append(
                        {
                            **base,
                            "sample": sample,
                            "arm": arm,
                            "status": why,
                            "records": "NA",
                            "misses": "NA",
                            "wall_s": "NA",
                            "peak_gb": "NA",
                            "digest": "NA",
                            "host": "NA",
                        }
                    )
        if (folder / "compare.tsv").exists():
            for f in read_tsv(folder / "compare.tsv"):
                sample, arm, category = f[0], f[1], f[2]
                value = f[3] if len(f) > 3 else ""
                cmps.append(
                    {
                        **base,
                        "sample": sample,
                        "arm": arm,
                        "category": category,
                        "value": value,
                    }
                )

    for cluster, experiment in (("itccprod", "campaign"), ("itccdev", "calibration")):
        for d in sorted((raw / cluster / "cohort40").glob("*/*_*")):
            an, _, scenario = d.parent.name.partition("_")
            m = re.fullmatch(r"(wgs|wes|panel)_(.+?)(?:_r(\d+))?", d.name)
            if an not in ANNOTATORS or not m:
                continue
            add(
                {
                    "experiment": experiment,
                    "cluster": cluster,
                    "scenario": scenario or "full",
                    "assay": m[1],
                    "annotator": an,
                    "cores": "16",
                    "threads": str(THREADS),
                    "mem_gb": "NA",
                    "repeat": m[3] or "1",
                },
                d,
            )
    logs = raw / "itccdev" / "cohort40" / "logs"
    for d in sorted((raw / "itccdev" / "scale").glob("*/*/wgs_*")):
        an, tag = d.parent.parent.name, d.parent.name
        m = re.fullmatch(r"c(\d+)(?:_m(\d+))?(?:_r(\d+))?", tag)
        if not m:
            sys.exit(f"unknown scaling tag {tag}")
        arms = ["uncached", "af001", "rerun"] + (
            ["af001_n10"] if an == "fastvep" else []
        )
        add(
            {
                "experiment": "scaling",
                "cluster": "itccdev",
                "scenario": "full",
                "assay": "wgs",
                "annotator": an,
                "cores": m[1],
                "threads": m[1],
                "mem_gb": m[2] or "NA",
                "repeat": m[3] or "1",
            },
            d,
            arms,
            logs,
            tag,
        )
    return runs, cmps


BUILD_COLS = ["scenario", "annotator", "set", "part", "records", "wall_s", "host"]
MISSION_PARTS = {
    "vep116",
    "snpeff",
}  # full scenario: their bp and new parts come from the mission


def builds(raw: Path) -> list[dict]:
    """Annotated cache parts per scenario and annotator (16 threads, one exclusive node each)."""
    rows: list[dict] = []
    base = raw / "itccprod"

    def add(scenario: str, an: str, rec: list[str]) -> None:
        name, records, wall, host = rec
        kind, _, k = name.partition("-")
        rows.append(
            {
                "scenario": scenario,
                "annotator": an,
                "set": kind,
                "part": k,
                "records": records,
                "wall_s": wall,
                "host": host,
            }
        )

    for f in sorted((base / "cohort40").glob("*/parts/*.tsv")):
        an, _, scenario = f.parent.parent.name.partition("_")
        if an not in ANNOTATORS:
            continue
        for rec in read_tsv(f):
            add(scenario or "full", an, rec)
    for an in sorted(MISSION_PARTS):
        for rec in read_tsv(base / an / "mission" / "parts.tsv"):
            if rec[0].split("-")[0] in ("bp", "new"):
                add("full", an, rec)
    have = defaultdict(set)
    for r in rows:
        have[(r["scenario"], r["annotator"])].add(r["set"])
    for k, sets in sorted(have.items()):
        if sets != {"bp", "new", "extra"}:
            sys.exit(f"cache parts of {k}: only {sorted(sets)}")
    return rows


def cache_records(raw: Path) -> dict[str, str]:
    """Records of the blueprint, of the annotated sites beyond it and of the training genomes'
    sites beyond it, as logged by every campaign node (they must agree).
    """
    pat = re.compile(
        r"caches: blueprint (\d+), beyond it (\d+), of the training genomes (\d+)"
    )
    seen = {
        m.groups()
        for f in (raw / "itccprod" / "cohort40" / "logs").glob("measure-fastvep-*.out")
        for m in pat.finditer(f.read_text(errors="replace"))
    }
    if len(seen) != 1:
        sys.exit(f"cache record counts: {len(seen)} different values in the logs")
    bp, beyond, train = seen.pop()
    return {
        "blueprint": bp,
        "beyond_blueprint": beyond,
        "training_beyond_blueprint": train,
    }


def part(r: dict) -> str:
    """The part of the campaign a row belongs to: its scenario (whole genomes) or its assay."""
    return r["scenario"] if r["assay"] == "wgs" else r["assay"]


def complete_parts(runs: list[dict]) -> dict[str, int]:
    """Campaign scenarios and assays -> number of finished genome x annotator units (panels: all
    PANEL_REPS repeats).
    """
    done: dict[str, dict] = {s: defaultdict(set) for s in PARTS}
    for r in runs:
        if (
            r["experiment"] == "campaign"
            and r["arm"] == "uncached"
            and r["status"] == "ok"
        ):
            done[part(r)][(r["annotator"], r["sample"])].add(r["repeat"])
    need = {s: (PANEL_REPS if s == "panel" else 1) for s in PARTS}
    return {s: sum(len(v) >= need[s] for v in d.values()) for s, d in done.items()}


def write(path: Path, cols: list[str], rows: list[dict]) -> None:
    """Write a table sorted by its key columns."""
    key = [
        c
        for c in cols
        if c
        not in (
            "records",
            "misses",
            "wall_s",
            "peak_gb",
            "digest",
            "host",
            "value",
            "status",
            "threads",
        )
    ]

    def nat(v: str) -> tuple:
        """Sort key: numbers numerically."""
        return (0, int(v), "") if v.isdigit() else (1, 0, v)

    rows = sorted(rows, key=lambda r: tuple(nat(r[c]) for c in key))
    path.write_text(
        "\t".join(cols)
        + "\n"
        + "".join("\t".join(r[c] for c in cols) + "\n" for r in rows)
    )
    print(f"{path.relative_to(HERE)}: {len(rows)} rows")


def main() -> None:
    """Fetch, check completeness, write data/."""
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument(
        "--partial",
        action="store_true",
        help="also write unfinished campaign scenarios",
    )
    ap.add_argument(
        "--raw", type=Path, help="use files fetched earlier into DIR/<cluster> (no ssh)"
    )
    a = ap.parse_args()
    raw = a.raw or Path(
        subprocess.run(["mktemp", "-d"], capture_output=True, text=True).stdout.strip()
    )
    if not a.raw:
        for c in CLUSTERS:
            fetch(c, raw)
    genomes = read_tsv(raw / "itccprod" / "cohort40" / "prep" / "missrate.tsv")
    n_eval = sum(1 for g in genomes[1:] if g[2] == "evaluation" and g[4] == "GRCh38")
    runs, cmps = collect(raw)
    # a genome run still in progress (no direct run yet) is left out; scaling keeps killed arms
    key = (
        "experiment",
        "cluster",
        "scenario",
        "assay",
        "annotator",
        "sample",
        "repeat",
    )
    fin = {
        tuple(r[c] for c in key)
        for r in runs
        if r["arm"] == "uncached" and r["status"] == "ok"
    }
    runs = [
        r
        for r in runs
        if r["experiment"] == "scaling" or tuple(r[c] for c in key) in fin
    ]
    cmps = [
        r
        for r in cmps
        if r["experiment"] == "scaling" or tuple(r[c] for c in key) in fin
    ]
    done = complete_parts(runs)
    keep = {
        s for s, n in done.items() if n == n_eval * len(ANNOTATORS) or (a.partial and n)
    }
    for s, n in done.items():
        print(
            f"campaign {s}: {n} of {n_eval * len(ANNOTATORS)} genome runs"
            + ("" if s in keep else " (not written)")
        )
    runs = [r for r in runs if r["experiment"] != "campaign" or part(r) in keep]
    cmps = [r for r in cmps if r["experiment"] != "campaign" or part(r) in keep]
    DATA.mkdir(exist_ok=True)
    (DATA / "genomes.tsv").write_text("".join("\t".join(g) + "\n" for g in genomes))
    print(f"data/genomes.tsv: {len(genomes) - 1} genomes")
    write(DATA / "runs.tsv", RUN_COLS, runs)
    write(DATA / "compare.tsv", CMP_COLS, cmps)
    write(DATA / "builds.tsv", BUILD_COLS, builds(raw))
    (DATA / "caches.tsv").write_text(
        "cache\trecords\n"
        + "".join(f"{k}\t{v}\n" for k, v in cache_records(raw).items())
    )
    print("data/caches.tsv: 3 rows")


if __name__ == "__main__":
    main()
