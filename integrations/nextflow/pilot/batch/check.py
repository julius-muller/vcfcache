"""Audit paired batch records, task identities and resume traces outside timers."""

import csv
import json
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import validate  # noqa: E402


def read(path):
    """Read one TSV with a header."""
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def audit(row):
    """Compare every record via the same comparator as the single-sample pilot."""
    key = row["id"]
    total = int(row["records"])
    folder = log / key
    folder.mkdir()
    prefix = key + ".af001"
    cached = folders["cached", key] / prefix
    paths = {
        "D": folders["direct", key] / (prefix + ".vep.vcf.gz"),
        "C": Path(str(cached) + ".vcf.gz"),
    }
    declarations = []
    for arm, path in paths.items():
        count = int(subprocess.check_output(["bcftools", "index", "-n", path]))
        if count != total or not Path(str(path) + ".tbi").is_file():
            raise ValueError(f"{path}: missing index or incorrect count")
        header = subprocess.check_output(["bcftools", "view", "-h", path], text=True)
        declarations.append(
            sorted(
                s
                for s in header.splitlines()
                if s.startswith(("##INFO=", "##FORMAT=", "##FILTER=", "#CHROM"))
            )
        )
        (folder / (arm + ".vcf.gz")).symlink_to(path.resolve())
    if declarations[0] != declarations[1]:
        raise ValueError(f"{key}: INFO, FILTER, FORMAT or sample schema mismatch")
    for suffix in ("lookup.json", "vcf.gz.statistics.json"):
        (folder / ("C." + suffix)).write_bytes(
            Path(str(cached) + "." + suffix).read_bytes()
        )
    # validate.check uses relative paths to the VCFs, so isolate each comparison.
    subprocess.run(
        [sys.executable, validate.__file__, folder, str(total), "D", "C"],
        cwd=folder,
        check=True,
    )
    stats = json.loads((folder / "C.lookup.json").read_text())
    if stats["hits"] + stats["missing_variants"] != total:
        raise ValueError(f"{key}: bad lookup counts")


def trace(arm, mode, ids):
    """Require one completed or reused task for every intended sample and stage."""
    rows = read(log / f"{arm}.{mode}.trace")
    stages = (
        {"DIRECT_VEP"}
        if arm == "direct"
        else {"VCFCACHE_LOOKUP", "ENSEMBLVEP_VEP", "VCFCACHE_MERGE"}
    )
    expected = {(key, stage) for key in ids for stage in stages}
    actual = {}
    for task in rows:
        stage, key = re.search(r"(\w+) \(([^:)]+)(?::af001)?\)$", task["name"]).groups()
        allowed = {"COMPLETED", "CACHED"} if mode == "first" else {"CACHED"}
        if task["status"] not in allowed:
            raise ValueError(f"{arm} {mode}: {task['name']} {task['status']}")
        actual[key, stage] = task["hash"]
    if set(actual) != expected or len(rows) != len(expected):
        raise ValueError(f"{arm} {mode}: duplicate, missing or unexpected tasks")
    return actual


if __name__ == "__main__":
    samples = read(Path(sys.argv[1]))
    log = Path(sys.argv[2]).resolve()
    # A resume can replace published files. Audit the original timed tasks.
    ids = [row["id"] for row in samples]
    folders = {}
    first = {}
    for arm in ("direct", "cached"):
        first[arm] = trace(arm, "first", ids)
        for (key, stage), task_hash in first[arm].items():
            if stage in {"DIRECT_VEP", "VCFCACHE_MERGE"}:
                (folders[arm, key],) = Path(arm, "work").glob(task_hash + "*")
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(audit, samples))
    print("Validated", sys.argv[3], len(samples), "original output pairs")
    (log / "OUTPUTS_VALIDATED").touch()
    for arm in ("direct", "cached"):
        if first[arm] != trace(arm, "resume", ids):
            raise ValueError(f"{arm}: task hashes changed")
