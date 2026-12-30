"""Private validation helpers. No network or scheduler access."""

import datetime as dt
import json
import os
import signal
import subprocess as sp
import sys
import time
from pathlib import Path

import pysam
import yaml


def note(message):
    print(f"[{dt.datetime.now():%F %T}] {message}", file=sys.stderr, flush=True)


def main(action):
    os.umask(0o077)

    def terminate(signum, frame):
        raise InterruptedError("Interrupted; stopping current task")

    signal.signal(signal.SIGTERM, terminate)
    try:
        action()
    except (Exception, KeyboardInterrupt) as exc:
        note(f"ERROR: {exc or type(exc).__name__}")
        raise SystemExit(1) from None


def write(path, data):
    with path.open("x") as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write("\n")


def timed(label, cmd, log, *, timeout=None):
    """Measure whole child tree via GNU time. Log commands privately, not to the console."""
    raw = log.with_suffix(".time")
    timer = Path("/usr/bin/time")
    if not timer.exists():
        raise ValueError(
            "Install GNU time (/usr/bin/time) to collect CPU, RSS and I/O."
        )
    note(f"{label}: starting; local log: {log}")
    start = time.monotonic()
    with log.open("x") as fd:
        child = sp.Popen(
            [timer, "-f", "%U %S %M %I %O", "-o", raw, "--", *cmd],
            stdout=fd,
            stderr=sp.STDOUT,
            start_new_session=True,
            env={**os.environ, "LC_NUMERIC": "C"},
        )
        try:
            while True:
                elapsed = time.monotonic() - start
                if timeout and elapsed >= timeout:
                    raise RuntimeError(
                        f"{label} reached {timeout}s limit. Review {log}; no timing accepted."
                    )
                try:
                    code = child.wait(
                        timeout=min(60, timeout - elapsed) if timeout else 60
                    )
                    break
                except sp.TimeoutExpired:
                    note(
                        f"{label}: still running ({time.monotonic()-start:.0f} s elapsed)"
                    )
        except BaseException:
            try:
                os.killpg(child.pid, signal.SIGTERM)
                time.sleep(0.5)
                os.killpg(child.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            child.wait()
            raise
    seconds = time.monotonic() - start
    if code:
        raise RuntimeError(f"{label} exited {code}; inspect {log} locally")
    user, system, rss, reads, writes = raw.read_text().strip().split()
    metrics = dict(
        wall_s=seconds,
        user_s=float(user),
        system_s=float(system),
        avg_cpus=(float(user) + float(system)) / seconds,
        max_process_rss_kib=int(rss),
        fs_input_blocks=int(reads),
        fs_output_blocks=int(writes),
    )
    write(log.with_suffix(".resources.json"), metrics)
    note(f"{label}: finished in {seconds:.2f} s")
    return metrics


def settings(path="params.yaml"):
    p = yaml.safe_load(Path(path).read_text())
    for k in (
        "vep_dir",
        "fasta",
        "cadd_snv",
        "cadd_indel",
        "alphamissense",
        "spliceai_snv",
        "spliceai_indel",
    ):
        f = Path(p.get(k, ""))
        if not f.is_absolute() or not (f.is_dir() if k == "vep_dir" else f.is_file()):
            raise ValueError(
                f"{path}: {k} must be an existing absolute {'directory' if k=='vep_dir' else 'file'}; check mount and permissions"
            )
        if k not in ("fasta", "vep_dir") and not any(
            Path(str(f) + suffix).is_file() for suffix in (".tbi", ".csi")
        ):
            raise ValueError(f"Missing index for {k} in {path}")
    if not (Path(p["vep_dir"]) / "Plugins").is_dir():
        raise ValueError("Expected Plugins/ inside vep_dir")
    if p.get("genome_build") != "GRCh37" or not Path(p["fasta"] + ".fai").is_file():
        raise ValueError(
            "Set genome_build: GRCh37 and provide an indexed matching FASTA (.fai)"
        )
    with pysam.FastaFile(p["fasta"]) as fa:
        if "22" not in fa.references:
            raise ValueError(
                "FASTA lacks contig 22. Check GRCh37-lite assembly and bare labels, not just filenames."
            )
    return p


def check_ref(path, p):
    note("Verifying REF against the local FASTA; normalized output is discarded")
    sp.run(
        [
            "bcftools",
            "norm",
            "-f",
            p["fasta"],
            "-c",
            "e",
            "-Ou",
            "-o",
            os.devnull,
            path,
        ],
        check=True,
    )


def count(path):
    return int(sp.check_output(["bcftools", "index", "-n", path], text=True))


def schema(header):
    if "CSQ" not in header.info or "Format: " not in header.info["CSQ"].description:
        raise ValueError("Missing or malformed CSQ declaration")
    return header.info["CSQ"].description.split("Format: ")[-1].split("|")


SCORES = {
    "CADD": ["CADD_PHRED"],
    "AlphaMissense": ["am_pathogenicity"],
    "SpliceAI": ["SpliceAI_pred_DS_" + x for x in ("AG", "AL", "DG", "DL")],
}
