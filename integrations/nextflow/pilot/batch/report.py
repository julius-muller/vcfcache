"""Generate aggregate, per-sample and task data from a validated comparison."""

import csv
import json
import re
import statistics
import subprocess
import sys
from pathlib import Path


def write(target, rows):
    """Emit one rectangular TSV with no filesystem paths."""
    with target.open("w") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def tasks(log, cluster, arm):
    """Attribute worker runtime and coordinator-observed delay separately."""
    with (log / f"{arm}.first.trace").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            process, key = re.search(
                r"(\w+) \(([^:)]+)(?::af001)?\)$", row["name"]
            ).groups()
            stage = {
                "DIRECT_VEP": "direct",
                "VCFCACHE_LOOKUP": "lookup",
                "ENSEMBLVEP_VEP": "miss",
                "VCFCACHE_MERGE": "merge",
            }[process]
            (folder,) = Path(arm, "work").glob(row["hash"] + "*")
            host = (folder / ".pilot-node").read_text().strip()
            if host == "sl-w5":
                raise ValueError("Atypical production node in measured path")
            real = int(row["realtime"]) / 1000
            elapsed = int(row["duration"]) / 1000
            yield dict(
                cluster=cluster,
                arm=arm,
                sample=key,
                stage=stage,
                host=host,
                job=row["native_id"],
                status=row["status"],
                runtime_s=real,
                duration_s=elapsed,
                delay_s=round(elapsed - real, 3),
                cpu_s=(
                    round(float(row["%cpu"]) * real / 100, 2)
                    if row["%cpu"] != "-"
                    else "NA"
                ),
                peak_rss_bytes=row["peak_rss"],
                retained_bytes=subprocess.check_output(
                    ["du", "-sb", folder], text=True
                ).split()[0],
            )


def report(log, cluster):
    """Require the comparison for each record before producing timing estimates."""
    elapsed = {}
    for line in (log / "elapsed_ns.tsv").read_text().splitlines():
        arm, mode, ns = line.split()
        elapsed[arm, mode] = int(ns) / 1e9
    task_rows = [r for arm in ("direct", "cached") for r in tasks(log, cluster, arm)]
    samples = []
    for key in sorted({r["sample"] for r in task_rows}):
        comparison = json.loads((log / key / "D.comparison.json").read_text())
        stats = comparison["comparisons"]["C"]
        n = comparison["records"]
        if sum(stats.values()) != n:
            raise ValueError(f"{key}: incomplete comparison")
        rows = [r for r in task_rows if r["sample"] == key]
        times = {r["stage"]: r["runtime_s"] for r in rows}
        cached = sum(times[s] for s in ("lookup", "miss", "merge"))
        samples.append(
            dict(
                cluster=cluster,
                sample=key,
                assay=key.split("_")[0],
                records=n,
                misses=comparison["misses"],
                hit_rate=1 - comparison["misses"] / n,
                identical=stats.get("identical", 0),
                hgnc=sum(v for k, v in stats.items() if "HGNC_ID" in k),
                clin_order=sum(v for k, v in stats.items() if "CLIN_SIG" in k),
                info_order=stats.get("INFO order", 0),
                direct_s=times["direct"],
                lookup_s=times["lookup"],
                miss_s=times["miss"],
                merge_s=times["merge"],
                cached_s=cached,
                delay_s=sum(r["delay_s"] for r in rows if r["arm"] == "cached"),
                speedup=times["direct"] / cached,
                saved_s=times["direct"] - cached,
            )
        )
    workflow = []
    for arm in ("direct", "cached"):
        wall = elapsed[arm, "first"]
        rows = [r for r in task_rows if r["arm"] == arm]
        complete = all(r["status"] == "COMPLETED" for r in rows)
        workflow.append(
            dict(
                cluster=cluster,
                arm=arm,
                samples=len(samples),
                tasks=len(rows),
                elapsed_s=wall if complete else "NA",
                samples_hour=3600 * len(samples) / wall if complete else "NA",
                resume_s=elapsed[arm, "resume"],
                retained_bytes=sum(int(r["retained_bytes"]) for r in rows),
            )
        )
    write(log / "tasks.tsv", task_rows)
    write(log / "samples.tsv", samples)
    write(log / "workflow.tsv", workflow)
    for assay in sorted({r["assay"] for r in samples}):
        print(
            cluster,
            assay,
            "median task speedup",
            statistics.median(r["speedup"] for r in samples if r["assay"] == assay),
        )


if __name__ == "__main__":
    report(Path(sys.argv[1]), sys.argv[2])
