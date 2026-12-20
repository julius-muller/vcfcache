"""Read the site job ledger; report only fully validated triplets."""

import csv
import json
import subprocess
import sys
from pathlib import Path


def results(folder, expected):
    """Extract times and counts only after checking job identity and completeness."""
    job, site, host, tool, assay, sample, order, _ = (
        (folder / "job.tsv").read_text().strip().split("\t")
    )
    if [job, site, tool, assay, sample, order] != expected or host == "sl-w5":
        raise ValueError(f"{job}: inconsistent manifest or ineligible worker")
    runs = list(
        csv.reader((folder / "runs.tsv").read_text().splitlines(), delimiter="\t")
    )
    stats = json.loads((folder / "C.lookup.json").read_text())
    n = stats["input_variants"]
    if "".join(row[0] for row in runs) != order or any(int(r[2]) != n for r in runs):
        raise ValueError(f"{job}: run order or record count changed")
    times = {key: int(ns) / 1e9 for key, ns, _ in runs}
    compare = json.loads((folder / "comparison.json").read_text())
    for arm in "CS":
        if sum(compare[arm].values()) != n:
            raise ValueError(f"{job}: incomplete comparison")
    with (folder / "C.trace").open() as stream:
        stages = {
            r["name"].split()[0].split(":")[-1]: int(r["realtime"]) / 1000
            for r in csv.DictReader(stream, delimiter="\t")
        }
    sha = (folder / "versions.sha256").read_text().split()[0]
    return [
        host,
        n,
        stats["hits"],
        stats["missing_variants"],
        *[times[k] for k in "DCS"],
        *[stages[k] for k in ("VCFCACHE_LOOKUP", "ANNOTATE", "VCFCACHE_MERGE")],
        sha,
        json.dumps(compare, sort_keys=True),
    ]


def main():
    """Emit one status row per ledger entry, never dropping missing jobs."""
    active = set(
        subprocess.check_output(["squeue", "-h", "-o", "%i"], text=True).split()
    )
    rows = list(
        csv.reader(Path("submitted.tsv").read_text().splitlines(), delimiter="\t")
    )
    w = csv.writer(
        sys.stdout,
        delimiter="\t",
        lineterminator="\n",
        quoting=csv.QUOTE_NONE,
        quotechar=None,
    )
    w.writerow(
        "job site tool assay sample order status host records hits misses direct cached standalone lookup external merge input_sha256 comparison".split()
    )
    for row in rows:
        job = row[0]
        folder = Path("jobs", job)
        if (folder / "PASS").is_file():
            w.writerow(row + ["PASS"] + results(folder, row))
        else:
            status = "ACTIVE" if job in active else "INCOMPLETE"
            w.writerow(row + [status] + ["NA"] * 12)


if __name__ == "__main__":
    main()
