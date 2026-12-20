"""Summarize paired times only for validated jobs; no third-party dependencies."""

import csv
import json
import statistics
import sys
from pathlib import Path


def table(path):
    """Read a headerless job manifest or timing log."""
    with path.open() as handle:
        return list(csv.reader(handle, delimiter="\t"))


def collect(root, cluster):
    """Include the first successful control run separately from timed panels."""
    manifest = table(root / "campaign.tsv")
    pending = []
    summaries = []
    for path in sorted((root / "jobs").glob("*/job.tsv")):
        folder = path.parent
        job, host, sample, assay, _ = table(path)[0]
        if assay == "smoke" and (folder / "PASS").is_file():
            manifest.append([job, assay, sample, "0"])
            break
    for job, assay, sample, rotation in manifest:
        folder = root / "jobs" / job
        if not (folder / "PASS").is_file():
            pending.append(job)
            continue
        meta = table(folder / "job.tsv")[0]
        if [meta[0], meta[3], meta[2], meta[4]] != [job, assay, sample, rotation]:
            raise ValueError(f"{job}: job/manifest mismatch")
        times = table(folder / "runs.tsv")
        wall = {key: int(ns) / 1e9 for key, ns, _, _ in times}
        repeats = 3 if assay in ("panel", "wes") else 1
        if len(times) != repeats * 3 + int(assay == "smoke") or len(wall) != len(times):
            raise ValueError(f"{job}: incomplete or duplicate times")
        for i in range(repeats):
            ref = "D0" if assay == "smoke" else f"A{i}"
            result = json.loads((folder / f"{ref}.comparison.json").read_text())
            if not all(int(n) == result["records"] for _, _, n, _ in times):
                raise ValueError(f"{job}: inconsistent record counts")
            expected_keys = {f"B{i}", f"C{i}"}
            if assay == "smoke":
                expected_keys.add(f"A{i}")
            if (
                result["reference"] != ref
                or set(result["comparisons"]) != expected_keys
                or any(
                    sum(counts.values()) != result["records"]
                    for counts in result["comparisons"].values()
                )
            ):
                raise ValueError(f"{job}: incomplete output comparison")
            a, b, c = (wall[f"{arm}{i}"] for arm in "ABC")
            summaries.append(
                dict(
                    cluster=cluster,
                    job=job,
                    host=meta[1],
                    assay=assay,
                    sample=sample,
                    replicate=i + 1,
                    records=result["records"],
                    misses=result["misses"],
                    standalone=a,
                    bash=b,
                    nextflow=c,
                    uncached=wall.get("D0", "NA"),
                    split_ratio=b / a,
                    nextflow_ratio=c / b,
                    total_ratio=c / a,
                    extra_seconds=c - a,
                )
            )
    print(cluster, "pending or failed:", ", ".join(pending) or "none")
    return summaries


def report(rows, target):
    """Write all replicates and median of per-sample medians."""
    if not rows:
        raise SystemExit("No validated results")
    target.mkdir(exist_ok=True, parents=True)
    with (target / "paired.tsv").open("w") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
    with (target / "summary.tsv").open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        metrics = [
            "standalone",
            "bash",
            "nextflow",
            "split_ratio",
            "nextflow_ratio",
            "total_ratio",
            "extra_seconds",
        ]
        writer.writerow(["cluster", "assay", "samples", *metrics, "decision"])
        for cluster, assay in sorted({(r["cluster"], r["assay"]) for r in rows}):
            subset = [r for r in rows if (r["cluster"], r["assay"]) == (cluster, assay)]
            samples = sorted({r["sample"] for r in subset})
            med = {
                m: statistics.median(
                    statistics.median(r[m] for r in subset if r["sample"] == s)
                    for s in samples
                )
                for m in metrics
            }
            status = "descriptive"
            if assay in ("wes", "wgs"):
                ok = med["total_ratio"] <= (1.15 if assay == "wgs" else 1.20)
                if assay == "wgs":
                    ok = ok and med["nextflow_ratio"] <= 1.05
                status = (
                    ("within" if ok else "above") if len(samples) == 3 else "partial"
                )
            writer.writerow(
                [
                    cluster,
                    assay,
                    len(samples),
                    *[round(med[m], 4) for m in metrics],
                    status,
                ]
            )


def resources(rows, target, roots):
    """Report retained work and sampled node memory, not process peaks."""
    with (target / "resources.tsv").open("w") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "cluster",
                "job",
                "arm",
                "node_max_kib",
                "retained_bytes",
                "lookup_seconds",
                "merge_seconds",
            ]
        )
        for row in rows:
            if row["replicate"] != 1:
                continue
            cluster, job = row["cluster"], row["job"]
            folder = roots[cluster] / "jobs" / job
            for key, _, _, size in table(folder / "runs.tsv"):
                memory = folder / f"{key}.memory_kib"
                mem = memory.read_text().split() if memory.is_file() else []
                stages = []
                for step in ("lookup", "merge"):
                    path = folder / f"{key}.{step}.json"
                    stages.append(
                        json.loads(path.read_text())[step + "_seconds"]
                        if path.exists()
                        else "NA"
                    )
                writer.writerow(
                    [cluster, job, key, max(map(int, mem), default="NA"), size, *stages]
                )


if __name__ == "__main__":
    target = Path(sys.argv[1])
    roots = {}
    for arg in sys.argv[2:]:
        name, sep, path = arg.partition("=")
        roots[name if sep else Path(arg).name] = Path(path if sep else arg)
    rows = [item for name, root in roots.items() for item in collect(root, name)]
    report(rows, target)
    resources(rows, target, roots)
