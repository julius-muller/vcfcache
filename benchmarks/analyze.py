#!/usr/bin/env python3
"""Tables and figures from data/ (written by harvest.py) into results/.

Checks first, for every genome run: all arms on one node, every cached output compared with the
direct one and equal to it as far as the annotator allows (fastVEP, vep-rs: identical digest;
Ensembl VEP: identical except HGNC_ID, a known VEP bug; SnpEff: identical up to INFO tag order),
and the direct outputs of a genome equal across clusters and core counts. Then:

  campaign_<scenario>_table.{tsv,md}, campaign_<scenario>_figure.{png,pdf}
      40 genomes on ITCCprod: speed-up D / C per cache, against the ideal D / (R + m D)
  calibration_table.{tsv,md}, calibration_figure.{png,pdf}
      the same 6 genomes on ITCCprod (Intel Broadwell) and ITCCdev (AMD EPYC Rome)
  scenarios_table.{tsv,md}, scenarios_figure.{png,pdf}
      the three scenarios (vanilla, light, full) side by side: speed-up and time per genome
  scaling_table.{tsv,md}, scaling_figure.{png,pdf}
      2 genomes on ITCCdev with 1-16 cores and with memory limits
  builds_table.{tsv,md}
      the cost of building the caches (annotating their sites) against the time they save per
      genome: break-even and node-days returned for 100 and 1,000 genomes

D = direct (uncached) time, C = cached time, R = rerun time (a cache holding all of the genome's
variants: vcfcache's own cost), m = miss fraction.

Usage: python benchmarks/analyze.py [--no-figure]
"""

from __future__ import annotations

import csv
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA, RES = HERE / "data", HERE / "results"
ANNOTATORS = {
    "fastvep": "fastVEP 0.5.0",
    "veprs": "vep-rs 0.5.0",
    "vep116": "Ensembl VEP 116.3",
    "snpeff": "SnpEff 5.4c",
}
SOURCES = {
    "full": {"fastvep": 11, "veprs": 11, "vep116": 11, "snpeff": 8},
    "light": {"fastvep": 5, "veprs": 5, "vep116": 5, "snpeff": 3},
    "vanilla": {"fastvep": 0, "veprs": 0, "vep116": 0, "snpeff": 0},
}
ARMS = {  # arm: (cache, block width of fastVEP's sources for the misses)
    "af001": ("gnomAD AF>=1%", "65 kb"),
    "af001_n10": ("gnomAD AF>=1%", "1 kb"),
    "cohort": ("cohort", "65 kb"),
    "cohort_n10": ("cohort", "1 kb"),
    "rerun": ("rerun (all hits)", "-"),
}
ALLOWED = {
    "records",
    "identical",
    "HGNC_ID only",
    "HGNC_ID genes",
    "identical (INFO tag order only)",
}
UNIT = (
    "experiment",
    "cluster",
    "scenario",
    "annotator",
    "sample",
    "cores",
    "mem_gb",
    "repeat",
    "assay",  # last, so that the indices above stay
)


def read(name: str) -> list[dict]:
    """Rows of a tsv in data/ as dicts."""
    with open(DATA / name, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def med(xs) -> float:
    """Median (nan for no data, e.g. a group missing from partial data)."""
    v = list(xs)
    return st.median(v) if v else float("nan")


# ---------------------------------------------------------------- loading and checks
def units() -> dict[tuple, dict]:
    """One entry per genome run (all arms of a genome in one job): key UNIT -> arm -> run."""
    out: dict[tuple, dict] = defaultdict(dict)
    for r in read("runs.tsv"):
        k = tuple(r[c] for c in UNIT)
        assert r["arm"] not in out[k], f"{k}: {r['arm']} twice"
        ok = r["status"] == "ok"
        out[k][r["arm"]] = dict(
            status=r["status"],
            n=int(r["records"]) if ok else 0,
            miss=int(r["misses"]) if ok and r["misses"] != "NA" else None,
            t=float(r["wall_s"]) if ok else float("nan"),
            digest=r["digest"],
            host=r["host"],
            peak=float(r["peak_gb"]) if ok else float("nan"),
        )
    cmp: dict[tuple, list] = defaultdict(list)
    for r in read("compare.tsv"):
        cmp[tuple(r[c] for c in UNIT)].append(r)
    for k, runs in out.items():
        check(k, runs, cmp.get(k, []))
    return dict(out)


def check(k: tuple, runs: dict, cmp: list) -> None:
    """Check one genome run: one node, every cached output compared and equal as allowed."""
    an = k[3]
    ok = {a: r for a, r in runs.items() if r["status"] == "ok"}
    assert len({r["host"] for r in ok.values()}) == 1, f"{k}: several nodes"
    if "uncached" not in ok:
        assert k[0] == "scaling", f"{k}: no direct run"
        return
    cached = set(ok) - {"uncached"}
    assert {r["arm"] for r in cmp} == cached, (
        f"{k}: compared {sorted({r['arm'] for r in cmp})}"
    )
    rec: dict[str, int] = {}
    same: dict[str, int] = defaultdict(int)
    for r in cmp:
        if an in ("fastvep", "veprs"):
            assert r["category"] == "identical", f"{k}: {r}"
            assert ok[r["arm"]]["digest"] == ok["uncached"]["digest"], (
                f"{k}: {r['arm']} digest"
            )
        else:
            assert r["category"] in ALLOWED, f"{k}: {r}"
            if r["category"] == "records":
                rec[r["arm"]] = int(r["value"])
            elif r["category"] != "HGNC_ID genes":
                same[r["arm"]] += int(r["value"])
    assert all(rec[a] == same[a] == ok["uncached"]["n"] for a in rec), (
        f"{k}: record counts"
    )


def direct_digests(u: dict) -> list[str]:
    """Genomes whose direct output digest differs between jobs (clusters, core counts, repeats).
    Ensembl VEP fills HGNC_ID depending on which variants share a fork (the known VEP bug), so its
    direct outputs are compared only between runs with the same number of forks.
    """
    d: dict[tuple, set] = defaultdict(set)
    for k, runs in u.items():
        r = runs.get("uncached")
        if r and r["status"] == "ok" and k[2] == "full":
            forks = ("8" if k[0] != "scaling" else k[5]) if k[3] == "vep116" else ""
            d[(k[3], k[4], forks, k[8])].add(r["digest"])
    return [
        f"{an} {s} {f} {a}: {sorted(v)}"
        for (an, s, f, a), v in sorted(d.items())
        if len(v) > 1
    ]


def genomes() -> dict[str, dict]:
    """data/genomes.tsv by sample."""
    return {r["sample"]: r for r in read("genomes.tsv")}


# ---------------------------------------------------------------- campaign
def campaign_points(
    u: dict, scenario: str, experiment: str = "campaign", assay: str = "wgs"
) -> list[dict]:
    """One point per annotator x genome x cached arm; times are medians over repeats (panels)."""
    g = genomes()
    jobs: dict[tuple, list] = defaultdict(list)
    for k, runs in u.items():
        if k[0] == experiment and k[2] == scenario and k[8] == assay:
            jobs[(k[3], k[4])].append((k, runs))
    out = []
    for (an, s), js in jobs.items():
        for k, runs in js:
            assert {"uncached", "af001", "cohort", "rerun"} <= set(runs), (
                f"{k}: arms {sorted(runs)}"
            )
        arms = set.intersection(*(set(runs) for _, runs in js))

        def t(arm: str, js: list = js) -> float:
            """Median time of an arm over the repeats."""
            return med(runs[arm]["t"] for _, runs in js)

        dt, rt = t("uncached"), t("rerun")
        for arm in sorted(arms - {"uncached"}):
            r = js[0][1][arm]
            assert all(runs[arm]["miss"] == r["miss"] for _, runs in js), (
                f"{an} {s} {arm}: misses differ between repeats"
            )
            m, c = r["miss"] / r["n"], t(arm)
            out.append(
                dict(
                    an=an,
                    sample=s,
                    cohort=g[s]["cohort"],
                    arm=arm,
                    D=dt,
                    R=rt,
                    C=c,
                    m=m,
                    n=r["n"],
                    reps=len(js),
                    obs=dt / c,
                    ideal=dt / (rt + m * dt),
                    ratio=(c - rt) / (m * dt) if m else float("nan"),
                    peak=max(
                        max(runs[arm]["peak"], runs["uncached"]["peak"])
                        for _, runs in js
                    ),
                )
            )
    return out


def campaign_rows(pts: list[dict], scenario: str) -> list[dict]:
    """Summary per annotator and cache: medians, IQR and range over genomes."""
    out = []
    for an, label in ANNOTATORS.items():
        for arm, (cache, width) in ARMS.items():
            g = [x for x in pts if x["an"] == an and x["arm"] == arm]
            if not g:
                continue
            obs = [x["obs"] for x in g]
            q = st.quantiles(obs, n=4) if len(obs) > 1 else [obs[0]] * 3
            out.append(
                dict(
                    annotator=label,
                    sources=SOURCES[scenario][an],
                    cache=cache,
                    miss_width=width if an == "fastvep" else "-",
                    genomes=len(g),
                    D=med(x["D"] for x in g),
                    C=med(x["C"] for x in g),
                    m=med(x["m"] for x in g),
                    m_min=min(x["m"] for x in g),
                    m_max=max(x["m"] for x in g),
                    obs=med(obs),
                    obs_min=min(obs),
                    obs_max=max(obs),
                    obs_q1=q[0],
                    obs_q3=q[2],
                    ideal=med(x["ideal"] for x in g),
                    share=med(x["obs"] / x["ideal"] for x in g),
                    ratio=med(x["ratio"] for x in g if x["m"])  # panels: some have none
                    if arm != "rerun"
                    else float("nan"),
                    kpgp=med(x["obs"] for x in g if x["cohort"] == "kpgp"),
                    sgdp=med(x["obs"] for x in g if x["cohort"] == "sgdp"),
                    peak=max(x["peak"] for x in g),
                )
            )
    return out


ASSAY_NOUN = {"wgs": "genome", "wes": "exome", "panel": "panel"}
ASSAY_TITLE = {
    "wgs": "40 whole genomes",
    "wes": "exomes: the 40 genomes restricted to the Twist core exome (pad 125)",
    "panel": "panels: the 40 genomes restricted to the ACMG SF v3.3 CDS (pad 20)",
}


def table_name(scenario: str, assay: str) -> str:
    """File name stem of a campaign part: campaign_<scenario> (genomes) or assay_<assay>."""
    return f"campaign_{scenario}" if assay == "wgs" else f"assay_{assay}"


def write_campaign(
    rs: list[dict], pts: list[dict], scenario: str, assay: str = "wgs"
) -> None:
    """Write campaign_<scenario>_table.{tsv,md} (assay_<assay>_table for exomes and panels)."""
    head = [
        "annotator",
        "sources",
        "cache",
        "miss_width",
        "genomes",
        "direct_s",
        "cached_s",
        "miss_pct",
        "miss_pct_min",
        "miss_pct_max",
        "speedup",
        "speedup_q1",
        "speedup_q3",
        "speedup_min",
        "speedup_max",
        "speedup_kpgp",
        "speedup_sgdp",
        "ideal_speedup",
        "share_of_ideal",
        "cost_per_miss",
        "peak_gb",
    ]
    lines = ["\t".join(head)]
    md = [
        (
            f"# Campaign, {scenario} scenario: {ASSAY_TITLE[assay]} on ITCCprod"
            if assay == "wgs"
            else f"# {ASSAY_TITLE[assay][0].upper()}{ASSAY_TITLE[assay][1:]} (full scenario), on ITCCprod"
        ),
        "",
        "| Annotator | Sources | Cache | Miss-step blocks | Direct (s) | Cached (s) | Misses (range) | "
        "Speed-up | IQR | Range | KPGP | SGDP | Ideal | Share of ideal | Cost per miss |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for r in rs:
        ratio = "" if r["ratio"] != r["ratio"] else f"{r['ratio']:.2f}"
        lines.append(
            "\t".join(
                map(
                    str,
                    [
                        r["annotator"],
                        r["sources"],
                        r["cache"],
                        r["miss_width"],
                        r["genomes"],
                        f"{r['D']:.0f}",
                        f"{r['C']:.1f}",
                        f"{100 * r['m']:.2f}",
                        f"{100 * r['m_min']:.2f}",
                        f"{100 * r['m_max']:.2f}",
                        f"{r['obs']:.2f}",
                        f"{r['obs_q1']:.2f}",
                        f"{r['obs_q3']:.2f}",
                        f"{r['obs_min']:.2f}",
                        f"{r['obs_max']:.2f}",
                        f"{r['kpgp']:.2f}",
                        f"{r['sgdp']:.2f}",
                        f"{r['ideal']:.2f}",
                        f"{r['share']:.2f}",
                        ratio,
                        f"{r['peak']:.1f}",
                    ],
                )
            )
        )
        mr = (
            "0"
            if r["m_max"] == 0
            else f"{100 * r['m']:.1f}% ({100 * r['m_min']:.1f}-{100 * r['m_max']:.1f})"
        )
        md.append(
            f"| {r['annotator']} | {r['sources']} | {r['cache']} | {r['miss_width']} | {r['D']:.0f} | "
            f"{r['C']:.0f} | {mr} | **{r['obs']:.2f}x** | {r['obs_q1']:.2f}-{r['obs_q3']:.2f} | "
            f"{r['obs_min']:.2f}-{r['obs_max']:.2f} | {r['kpgp']:.2f}x | {r['sgdp']:.2f}x | "
            f"{r['ideal']:.1f}x | {100 * r['share']:.0f}% | {ratio + 'x' if ratio else '-'} |"
        )
    n = [x["n"] for x in pts if x["arm"] == "rerun"]
    reps = max(x["reps"] for x in pts)
    size = (
        f"{min(n) / 1e6:.2f}-{max(n) / 1e6:.2f} M"
        if assay == "wgs"
        else f"{min(n):,}-{max(n):,}"
    )
    runs = (
        "one run per arm"
        if reps == 1
        else f"{reps} repeats per arm (time = their median)"
    )
    warm = (
        ""
        if assay == "wgs"
        else " after untimed warm-up runs (the direct run; fastVEP also its 1 kb arm)"
    )
    md += [
        "",
        f"40 {'whole ' if assay == 'wgs' else ''}genomes (20 KPGP, 20 SGDP; GRCh38; {size} variants), {runs}, all arms of a genome "
        f"on one node with the direct run last{warm}; median over genomes, IQR and range. Caches: gnomAD v4.1 joint AF>=1% blueprint (18.9 M "
        "sites); cohort = the blueprint plus 6 training genomes (3 KPGP, 3 SGDP, not among the 40); "
        "rerun = a cache holding all of the genome's variants. Ideal = D / (R + m D) (every miss "
        "costs what one variant costs in the direct run); cost per miss = (C - R) / (m D). peak_gb "
        "(tsv): highest node memory in use in any run of the row.",
    ]
    name = table_name(scenario, assay)
    (RES / f"{name}_table.tsv").write_text("\n".join(lines) + "\n")
    (RES / f"{name}_table.md").write_text("\n".join(md) + "\n")


# ---------------------------------------------------------------- scenarios
SCENARIO_ORDER = ["vanilla", "light", "full"]
ASSAY_ORDER = ["panel", "wes", "wgs"]  # full scenario


def part_rows(u: dict, parts: list[tuple[str, str, str]]) -> list[dict]:
    """Medians per part (key, scenario, assay), annotator and cache; empty unless all are there."""
    out = []
    for key, sc, assay in parts:
        pts = campaign_points(u, sc, assay=assay)
        if not pts:
            return []
        for an in ANNOTATORS:
            for arm in ARMS:
                g = [x for x in pts if x["an"] == an and x["arm"] == arm]
                if not g:
                    continue
                obs = [x["obs"] for x in g]
                q = st.quantiles(obs, n=4)
                out.append(
                    dict(
                        part=key,
                        an=an,
                        arm=arm,
                        sources=SOURCES[sc][an],
                        D=med(x["D"] for x in g),
                        R=med(x["R"] for x in g),
                        C=med(x["C"] for x in g),
                        saved=med(x["D"] - x["C"] for x in g),
                        n=med(x["n"] for x in g),
                        obs=med(obs),
                        obs_q1=q[0],
                        obs_q3=q[2],
                    )
                )
    return out


def write_scenarios(rows: list[dict]) -> None:
    """Write scenarios_table.{tsv,md}: the three scenarios side by side."""
    head = [
        "scenario",
        "annotator",
        "sources",
        "cache",
        "miss_width",
        "direct_s",
        "rerun_s",
        "cached_s",
        "saved_s",
        "speedup",
        "speedup_q1",
        "speedup_q3",
    ]
    lines = ["\t".join(head)]
    for r in rows:
        cache, width = ARMS[r["arm"]]
        lines.append(
            "\t".join(
                map(
                    str,
                    [
                        r["part"],
                        ANNOTATORS[r["an"]],
                        r["sources"],
                        cache,
                        width if r["an"] == "fastvep" else "-",
                        f"{r['D']:.0f}",
                        f"{r['R']:.1f}",
                        f"{r['C']:.1f}",
                        f"{r['saved']:.0f}",
                        f"{r['obs']:.2f}",
                        f"{r['obs_q1']:.2f}",
                        f"{r['obs_q3']:.2f}",
                    ],
                )
            )
        )
    by = {(r["part"], r["an"], r["arm"]): r for r in rows}
    sc = SCENARIO_ORDER
    md = [
        "# Campaign: the three scenarios side by side (40 whole genomes on ITCCprod)",
        "",
        "## Time per genome (median)",
        "",
        "| Annotator | Sources ("
        + " / ".join(sc)
        + ") | Direct D, min | vcfcache's own cost R "
        "(rerun), s |",
        "|---|---|---|---|",
    ]
    for an, label in ANNOTATORS.items():
        md.append(
            f"| {label} | {' / '.join(str(SOURCES[s][an]) for s in sc)} | "
            + " / ".join(f"{by[(s, an, 'rerun')]['D'] / 60:.1f}" for s in sc)
            + " | "
            + " / ".join(f"{by[(s, an, 'rerun')]['R']:.0f}" for s in sc)
            + " |"
        )
    md += [
        "",
        "## Speed-up D / C and time saved per genome (median)",
        "",
        "| Annotator | Cache | Miss-step blocks | Speed-up (" + " / ".join(sc) + ") | "
        "Saved, min (" + " / ".join(sc) + ") |",
        "|---|---|---|---|---|",
    ]
    for an, label in ANNOTATORS.items():
        for arm, (cache, width) in ARMS.items():
            if not any((s, an, arm) in by for s in sc):
                continue
            cell = [by.get((s, an, arm)) for s in sc]
            md.append(
                f"| {label} | {cache} | {width if an == 'fastvep' else '-'} | "
                + " / ".join(f"{r['obs']:.2f}x" if r else "-" for r in cell)
                + " | "
                + " / ".join(f"{r['saved'] / 60:.1f}" if r else "-" for r in cell)
                + " |"
            )
    md += [
        "",
        "Scenarios: vanilla = the annotator alone; light = ClinVar, gnomAD, dbSNP, REVEL and "
        "AlphaMissense (SnpEff: the first three); full = the reference pipeline (11 sources, "
        "SnpEff 8). fastVEP's 1 kb miss step needs sources, so it has no vanilla arm. Medians over "
        "the 40 genomes; saved = D - C per genome. Per-genome values: campaign_<scenario>_table.",
    ]
    (RES / "scenarios_table.tsv").write_text("\n".join(lines) + "\n")
    (RES / "scenarios_table.md").write_text("\n".join(md) + "\n")


def write_assays(rows: list[dict]) -> None:
    """Write assays_table.{tsv,md}: panel, exome and genome side by side (full scenario)."""
    head = [
        "assay",
        "annotator",
        "cache",
        "miss_width",
        "variants",
        "direct_s",
        "rerun_s",
    ]
    head += ["cached_s", "saved_s", "speedup", "speedup_q1", "speedup_q3"]
    lines = ["\t".join(head)]
    for r in rows:
        cache, width = ARMS[r["arm"]]
        v = [
            r["part"],
            ANNOTATORS[r["an"]],
            cache,
            width if r["an"] == "fastvep" else "-",
        ]
        v += [f"{r['n']:.0f}", f"{r['D']:.1f}", f"{r['R']:.1f}", f"{r['C']:.1f}"]
        v += [f"{r['saved']:.1f}", f"{r['obs']:.2f}", f"{r['obs_q1']:.2f}"]
        lines.append("\t".join(v + [f"{r['obs_q3']:.2f}"]))
    by = {(r["part"], r["an"], r["arm"]): r for r in rows}
    sc = ASSAY_ORDER
    n = [by[(a, "fastvep", "rerun")]["n"] for a in sc]
    md = [
        "# Campaign: panel, exome and genome side by side (40 genomes, full scenario, ITCCprod)",
        "",
        f"Median variants per input: panel {n[0]:,.0f}, exome {n[1]:,.0f}, genome {n[2]:,.0f}.",
        "",
        "## Time per input (median)",
        "",
        "| Annotator | Direct D (panel / exome / genome) | vcfcache's own cost R, rerun "
        "(panel / exome / genome) |",
        "|---|---|---|",
    ]
    for an, label in ANNOTATORS.items():
        md.append(
            f"| {label} | "
            + " / ".join(duration(by[(a, an, "rerun")]["D"]) for a in sc)
            + " | "
            + " / ".join(duration(by[(a, an, "rerun")]["R"]) for a in sc)
            + " |"
        )
    md += [
        "",
        "## Speed-up D / C (median)",
        "",
        "| Annotator | Cache | Miss-step blocks | Speed-up (panel / exome / genome) | "
        "Saved per input (panel / exome / genome) |",
        "|---|---|---|---|---|",
    ]
    for an, label in ANNOTATORS.items():
        for arm, (cache, width) in ARMS.items():
            cell = [by.get((a, an, arm)) for a in sc]
            if not any(cell):
                continue
            md.append(
                f"| {label} | {cache} | {width if an == 'fastvep' else '-'} | "
                + " / ".join(f"{r['obs']:.2f}x" if r else "-" for r in cell)
                + " | "
                + " / ".join(duration(r["saved"]) if r else "-" for r in cell)
                + " |"
            )
    md += [
        "",
        "Exome: the Twist core exome targets padded by 125 bp; panel: the ACMG SF v3.3 genes' MANE "
        "Select CDS padded by 20 bp; both cut from each genome. Panels ran 3 times (median taken), "
        "exomes and genomes once; exomes and panels after untimed warm-up runs. A negative saving "
        "means the cached run took longer. Per-genome values: assay_<assay>_table, "
        "campaign_full_table.",
    ]
    (RES / "assays_table.tsv").write_text("\n".join(lines) + "\n")
    (RES / "assays_table.md").write_text("\n".join(md) + "\n")


# ---------------------------------------------------------------- cache builds
BUILD_ARMS = ["af001", "af001_n10", "cohort", "cohort_n10"]


def builds(u: dict) -> list[dict]:
    """Write builds_table.{tsv,md}: build cost of each cache against its saving per genome.

    A cache is built by annotating its sites in parts, each part on one exclusive node with 16
    threads (data/builds.tsv); the timed runs also have a node each, so both are node time. The
    AF >= 1% cache annotates the blueprint. The cohort cache adds the training genomes' sites beyond
    the blueprint; they were annotated as part of all sites beyond it (the new and extra parts), so
    their cost is estimated as their records x the time per record of those parts.
    """
    parts: dict[tuple, dict] = defaultdict(lambda: {"bp": [0.0, 0], "beyond": [0.0, 0]})
    for r in read("builds.tsv"):
        acc = parts[(r["scenario"], r["annotator"])][
            "bp" if r["set"] == "bp" else "beyond"
        ]
        acc[0] += float(r["wall_s"])
        acc[1] += int(r["records"])
    n = {r["cache"]: int(r["records"]) for r in read("caches.tsv")}
    rows = []
    for scenario in SOURCES:
        pts = campaign_points(u, scenario)
        for an in ANNOTATORS:
            if (scenario, an) not in parts:
                continue
            bp_s, bp_n = parts[(scenario, an)]["bp"]
            be_s, be_n = parts[(scenario, an)]["beyond"]
            assert bp_n == n["blueprint"], (
                f"{scenario} {an}: blueprint parts incomplete"
            )
            ext = n["training_beyond_blueprint"] * be_s / be_n
            for arm in BUILD_ARMS:
                g = [x for x in pts if x["an"] == an and x["arm"] == arm]
                if not g:
                    continue
                build = bp_s + (ext if arm.startswith("cohort") else 0.0)
                saved = med(x["D"] - x["C"] for x in g)
                rows.append(
                    dict(
                        scenario=scenario,
                        an=an,
                        arm=arm,
                        records=n["blueprint"]
                        + (
                            n["training_beyond_blueprint"]
                            if arm.startswith("cohort")
                            else 0
                        ),
                        bp_s=bp_s,
                        bp_us=bp_s / bp_n * 1e6,
                        beyond_us=be_s / be_n * 1e6,
                        ext_s=ext if arm.startswith("cohort") else 0.0,
                        build_s=build,
                        D=med(x["D"] for x in g),
                        saved=saved,
                        even=build / saved,
                        net100=(100 * saved - build) / 86400,
                        net1000=(1000 * saved - build) / 86400,
                    )
                )
    head = [
        "scenario", "annotator", "cache", "miss_width", "cache_records", "blueprint_build_s",
        "us_per_record_blueprint", "us_per_record_beyond", "training_sites_build_s", "build_s",
        "direct_s", "saved_per_genome_s", "break_even_genomes", "node_days_net_100",
        "node_days_net_1000",
    ]  # fmt: skip
    lines = ["\t".join(head)]
    for r in rows:
        cache, width = ARMS[r["arm"]]
        lines.append(
            "\t".join(
                [
                    r["scenario"],
                    ANNOTATORS[r["an"]],
                    cache,
                    width if r["an"] == "fastvep" else "-",
                ]
                + [str(r["records"]), f"{r['bp_s']:.0f}", f"{r['bp_us']:.0f}"]
                + [f"{r['beyond_us']:.0f}", f"{r['ext_s']:.0f}", f"{r['build_s']:.0f}"]
                + [f"{r['D']:.1f}", f"{r['saved']:.1f}", f"{r['even']:.2f}"]
                + [f"{r['net100']:.2f}", f"{r['net1000']:.1f}"]
            )
        )
    md = [
        "# Cache builds: cost against the time saved per genome (ITCCprod)",
        "",
        "| Scenario | Annotator | Cache | Miss-step blocks | Build, node-hours | Saved per genome, min "
        "| Break-even, genomes | Node-days returned, 100 / 1,000 genomes |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        cache, width = ARMS[r["arm"]]
        md.append(
            f"| {r['scenario']} | {ANNOTATORS[r['an']]} | {cache} | "
            f"{width if r['an'] == 'fastvep' else '-'} | {r['build_s'] / 3600:.2f} | "
            f"{r['saved'] / 60:.1f} | {r['even']:.1f} | {r['net100']:.1f} / {r['net1000']:.0f} |"
        )
    md += [
        "",
        f"Build = annotating the cache's sites with the scenario's pipeline, in parts of about 1.3-1.6 M "
        f"records, each on one exclusive node with 16 threads. AF >= 1% cache: the "
        f"{n['blueprint']:,} blueprint sites. Cohort cache: plus the "
        f"{n['training_beyond_blueprint']:,} sites of the 6 training genomes beyond the blueprint, "
        f"costed at the time per record of all {n['beyond_blueprint']:,} annotated sites beyond the "
        f"blueprint. Saved = median over the 40 genomes of D - C (each run on its own node, 8 "
        f"threads); break-even = build / saved; returned = (genomes x saved - build) in node-days. "
        f"fastVEP's 1 kb rows use the same cache; preparing its 1 kb source copy is not included.",
    ]
    (RES / "builds_table.tsv").write_text("\n".join(lines) + "\n")
    (RES / "builds_table.md").write_text("\n".join(md) + "\n")
    return rows


# ---------------------------------------------------------------- calibration
def calibration(u: dict) -> tuple[list[dict], list[dict]]:
    """Pair calibration genomes with their campaign runs; write calibration_table.{tsv,md}."""
    prod = {(x["an"], x["sample"], x["arm"]): x for x in campaign_points(u, "full")}
    dev = campaign_points(u, "full", "calibration")
    pairs = [dict(**x, prod=prod[(x["an"], x["sample"], x["arm"])]) for x in dev]
    rows = []
    for an, label in ANNOTATORS.items():
        for arm, (cache, width) in ARMS.items():
            g = [p for p in pairs if p["an"] == an and p["arm"] == arm]
            if not g:
                continue
            rows.append(
                dict(
                    annotator=label,
                    cache=cache,
                    miss_width=width if an == "fastvep" else "-",
                    genomes=len(g),
                    direct_prod=med(p["prod"]["D"] for p in g),
                    direct_dev=med(p["D"] for p in g),
                    cached_prod=med(p["prod"]["C"] for p in g),
                    cached_dev=med(p["C"] for p in g),
                    speedup_prod=med(p["prod"]["obs"] for p in g),
                    speedup_dev=med(p["obs"] for p in g),
                    dev_faster_direct=med(p["prod"]["D"] / p["D"] for p in g),
                    dev_faster_cached=med(p["prod"]["C"] / p["C"] for p in g),
                )
            )
    head = list(rows[0])
    tsv = ["\t".join(head)] + [
        "\t".join(f"{r[h]:.2f}" if isinstance(r[h], float) else str(r[h]) for h in head)
        for r in rows
    ]
    md = [
        "# Calibration: the same 6 genomes on two CPU generations",
        "",
        "| Annotator | Cache | Miss-step blocks | Speed-up ITCCprod | Speed-up ITCCdev | "
        "Direct (s) prod / dev | Cached (s) prod / dev | dev faster, direct | dev faster, cached |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    md += [
        f"| {r['annotator']} | {r['cache']} | {r['miss_width']} | {r['speedup_prod']:.2f}x | "
        f"{r['speedup_dev']:.2f}x | {r['direct_prod']:.0f} / {r['direct_dev']:.0f} | "
        f"{r['cached_prod']:.0f} / {r['cached_dev']:.0f} | {r['dev_faster_direct']:.2f}x | "
        f"{r['dev_faster_cached']:.2f}x |"
        for r in rows
    ]
    md += [
        "",
        "ITCCprod: Intel Xeon (Broadwell), ITCCdev: AMD EPYC (Rome); both 16 cores per node, "
        "8 annotator threads, full scenario, one run per arm. Genomes: KPGP-00086, KPGP-00128, "
        "LP6005442-DNA_B03, LP6005443-DNA_A07, LP6005677-DNA_G01, LP6005592-DNA_C05 (5.3-21% misses "
        "against the AF>=1% cache). Medians over the 6 genomes.",
    ]
    (RES / "calibration_table.tsv").write_text("\n".join(tsv) + "\n")
    (RES / "calibration_table.md").write_text("\n".join(md) + "\n")
    return rows, pairs


# ---------------------------------------------------------------- scaling
def scaling(u: dict) -> list[dict]:
    """Mean over repeats per annotator x genome x cores x memory limit x arm."""
    acc: dict[tuple, list] = defaultdict(list)
    for k, runs in u.items():
        if k[0] != "scaling":
            continue
        for arm, r in runs.items():
            acc[(k[3], k[4], int(k[5]), k[6], arm)].append(r)
    rows = []
    for (an, s, c, mem, arm), rs in acc.items():
        ok = [r["t"] for r in rs if r["status"] == "ok"]
        rows.append(
            dict(
                annotator=an,
                sample=s,
                cores=c,
                mem_gb=mem,
                arm=arm,
                repeats=len(rs),
                status="ok"
                if len(ok) == len(rs)
                else ",".join(sorted({r["status"] for r in rs})),
                t=st.mean(ok) if ok else float("nan"),
                t_min=min(ok, default=float("nan")),
                t_max=max(ok, default=float("nan")),
                peak=max(
                    (r["peak"] for r in rs if r["status"] == "ok"), default=float("nan")
                ),
            )
        )
    by = {
        (r["annotator"], r["sample"], r["cores"], r["mem_gb"], r["arm"]): r
        for r in rows
    }
    for r in rows:
        d = by.get((r["annotator"], r["sample"], r["cores"], r["mem_gb"], "uncached"))
        r["speedup"] = d["t"] / r["t"] if d and r["arm"] != "uncached" else float("nan")
    order = list(ANNOTATORS)
    rows.sort(
        key=lambda r: (
            order.index(r["annotator"]),
            r["sample"],
            r["mem_gb"] != "NA",
            r["mem_gb"].zfill(3),
            r["cores"],
            r["arm"],
        )
    )
    head = [
        "annotator",
        "sample",
        "cores",
        "mem_gb",
        "arm",
        "repeats",
        "status",
        "wall_s",
        "wall_min",
        "wall_max",
        "speedup",
        "peak_gb",
    ]
    f = lambda v: "NA" if v != v else f"{v:.2f}"  # noqa: E731
    tsv = ["\t".join(head)] + [
        "\t".join(
            [
                r["annotator"],
                r["sample"],
                str(r["cores"]),
                r["mem_gb"],
                r["arm"],
                str(r["repeats"]),
                r["status"],
                f(r["t"]),
                f(r["t_min"]),
                f(r["t_max"]),
                f(r["speedup"]),
                f(r["peak"]),
            ]
        )
        for r in rows
    ]
    (RES / "scaling_table.tsv").write_text("\n".join(tsv) + "\n")
    g = genomes()
    md = ["# Scaling with cores and memory (ITCCdev)", ""]
    for s in sorted({r["sample"] for r in rows}):
        pct = 100 * int(g[s]["beyond_blueprint"]) / int(g[s]["sites"])
        md += [
            f"## {s} ({int(g[s]['sites']) / 1e6:.2f} M variants, {pct:.1f}% misses against the AF>=1% cache)",
            "",
            "| Annotator | Cores | Direct (s) | 1% cache (s) | 1% cache, misses at 1 kb (s) | Rerun (s) | "
            "Speed-up 1% | Speed-up 1% at 1 kb | Speed-up rerun |",
            "|---|---|---|---|---|---|---|---|---|",
        ]
        for an, label in ANNOTATORS.items():
            for c in sorted(
                {r["cores"] for r in rows if r["annotator"] == an and r["sample"] == s}
            ):
                x = {
                    r["arm"]: r
                    for r in rows
                    if r["annotator"] == an
                    and r["sample"] == s
                    and r["cores"] == c
                    and r["mem_gb"] == "NA"
                }
                if not x:
                    continue
                t = [
                    f"{x[a]['t']:.0f}" if a in x else "-"
                    for a in ("uncached", "af001", "af001_n10", "rerun")
                ]
                sp = [
                    f"{x[a]['speedup']:.2f}x" if a in x else "-"
                    for a in ("af001", "af001_n10", "rerun")
                ]
                md.append(f"| {label} | {c} | {' | '.join(t)} | {' | '.join(sp)} |")
        md.append("")
    md += [
        "## Memory limits (16 cores, KPGP-00128)",
        "",
        "| Annotator | Limit | Direct | 1% cache | 1% cache, misses at 1 kb | Rerun |",
        "|---|---|---|---|---|---|",
    ]
    for an, label in ANNOTATORS.items():
        for mem in ["NA", "16", "8", "4"]:
            x = {
                r["arm"]: r
                for r in rows
                if r["annotator"] == an
                and r["sample"] == "KPGP-00128"
                and r["cores"] == 16
                and r["mem_gb"] == mem
            }
            if not x or (mem == "NA" and an == "snpeff"):
                continue
            cells = [
                "-"
                if a not in x
                else (
                    f"{x[a]['t']:.0f} s"
                    if x[a]["status"] == "ok"
                    else x[a]["status"].replace("_", " ")
                )
                for a in ("uncached", "af001", "af001_n10", "rerun")
            ]
            md.append(
                f"| {label} | {'none (node: 31 GB)' if mem == 'NA' else mem + ' GB'} | {' | '.join(cells)} |"
            )
    md += [
        "",
        "Every process of a run confined to the first n cores (taskset), annotator threads or forks "
        "and bcftools threads set to n; memory: Slurm cgroup limit (page cache included). Times are "
        "means over the repeats (KPGP-00128: 2 runs at every core count; their spread is in the tsv). "
        "Arms of a job run in the order 1% cache, 1 kb, rerun, direct; fastVEP's rerun at 8 GB was "
        "killed right after the 1 kb run (probably by its leftover processes): alone it fits in 4 GB.",
    ]
    (RES / "scaling_table.md").write_text("\n".join(md) + "\n")
    return rows


# ---------------------------------------------------------------- figures
BLUE, ORANGE, AQUA, GREY, VIOLET, YELLOW = (
    "#2a78d6",
    "#eb6834",
    "#1baf7a",
    "#8a8984",
    "#7a4fc4",
    "#f2a600",
)
INK, INK2, GRID, SURFACE = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
COLOUR = {"fastvep": BLUE, "veprs": AQUA, "vep116": VIOLET, "snpeff": YELLOW}


def plt_setup():
    """Import matplotlib (headless) with the shared style."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.5,
            "axes.edgecolor": INK2,
            "axes.labelcolor": INK,
            "xtick.color": INK2,
            "ytick.color": INK2,
            "axes.linewidth": 0.8,
        }
    )
    return plt


def style(ax) -> None:
    """Shared axis style."""
    ax.grid(True, color=GRID, lw=0.6, zorder=0)
    ax.set_axisbelow(True)
    ax.minorticks_off()
    ax.set_facecolor(SURFACE)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def logticks(ax, lo: float, hi: float, axis: str = "y") -> None:
    """Speed-up ticks (1x, 2x, ...) within [lo, hi]."""
    ticks = [
        t
        for t in [0.1, 0.2, 0.3, 0.5, 1, 2, 3, 5, 10, 20, 50, 100, 200, 500, 1000, 2000]
        + [5000, 10000, 20000]
        if lo <= t <= hi
    ]
    (ax.set_yticks if axis == "y" else ax.set_xticks)(ticks, [f"{t:g}x" for t in ticks])


def save(fig, name: str) -> None:
    """Write a figure as png and pdf."""
    for ext in ("png", "pdf"):
        meta = {"CreationDate": None} if ext == "pdf" else {}  # reproducible files
        fig.savefig(RES / f"{name}.{ext}", dpi=300, facecolor=SURFACE, metadata=meta)


def duration(sec: float) -> str:
    """Seconds below 2 minutes, else minutes."""
    return f"{sec:.0f} s" if sec < 120 else f"{sec / 60:.0f} min"


def campaign_figure(pts: list[dict], scenario: str, assay: str = "wgs") -> None:
    """Speed-up against miss rate per genome, one panel per annotator."""
    plt = plt_setup()
    from matplotlib.lines import Line2D

    fig, axes = plt.subplots(1, 4, figsize=(13, 4.2), sharex=True, facecolor=SURFACE)
    xmax = 100 * max(x["m"] for x in pts) * 1.05
    for ax, (an, label) in zip(axes, ANNOTATORS.items(), strict=True):
        g = [x for x in pts if x["an"] == an]
        rd = med(x["R"] / x["D"] for x in g if x["arm"] == "rerun")
        ms = [i / 200 * xmax / 100 for i in range(201)]
        ax.plot(
            [100 * m for m in ms],
            [1 / (rd + m) for m in ms],
            color=INK2,
            lw=1,
            ls=(0, (4, 3)),
            zorder=1,
        )
        for arm, mk in [
            ("af001", "o"),
            ("cohort", "s"),
            ("af001_n10", "o"),
            ("cohort_n10", "s"),
            ("rerun", "^"),
        ]:
            p = [x for x in g if x["arm"] == arm]
            c = ORANGE if arm.endswith("_n10") else COLOUR[an]
            filled = arm.startswith("cohort") or arm == "rerun"
            ax.scatter(
                [100 * x["m"] for x in p],
                [x["obs"] for x in p],
                s=22,
                marker=mk,
                zorder=3,
                facecolor=c if filled else SURFACE,
                edgecolor=c,
                linewidth=1.1,
                alpha=0.9,
            )
        ax.set_yscale("log")
        top = max(x["obs"] for x in g) * 1.6
        lo = min(1, min(x["obs"] for x in g) * 0.8)
        ax.set_ylim(lo, top)
        logticks(ax, lo, top)
        if lo < 1:
            ax.axhline(1, color=INK2, lw=0.8, zorder=1)
        ax.set_xlim(-0.5, xmax)
        style(ax)
        d = med(x["D"] for x in g if x["arm"] == "rerun")
        ax.set_title(
            f"{label}\n{SOURCES[scenario][an]} sources, direct {duration(d)} (median)",
            loc="left",
            fontsize=9,
            color=INK,
        )
        ax.set_xlabel(f"Misses (% of the {ASSAY_NOUN[assay]}'s variants)")
    axes[0].set_ylabel("Speed-up over direct annotation  D / C")
    h = [
        Line2D(
            [],
            [],
            ls="",
            marker="o",
            ms=6,
            mfc=SURFACE,
            mec=INK2,
            mew=1.1,
            label="gnomAD AF≥1% cache",
        ),
        Line2D(
            [],
            [],
            ls="",
            marker="s",
            ms=6,
            mfc=INK2,
            mec=INK2,
            label="cohort cache (+6 genomes)",
        ),
        Line2D(
            [],
            [],
            ls="",
            marker="^",
            ms=6,
            mfc=INK2,
            mec=INK2,
            label="rerun (all hits)",
        ),
        Line2D(
            [],
            [],
            ls="",
            marker="o",
            ms=6,
            mfc=ORANGE,
            mec=ORANGE,
            label="fastVEP, misses at 1 kb",
        ),
        Line2D(
            [],
            [],
            color=INK2,
            lw=1,
            ls=(0, (4, 3)),
            label="ideal: a miss costs one direct variant",
        ),
    ]
    fig.legend(
        handles=h,
        loc="lower center",
        ncol=5,
        frameon=False,
        fontsize=7.6,
        labelcolor=INK,
        bbox_to_anchor=(0.5, -0.01),
    )
    fig.suptitle(
        (
            f"{scenario.capitalize()} scenario, 40 whole genomes (20 KPGP, 20 SGDP)"
            if assay == "wgs"
            else f"{ASSAY_NOUN[assay].capitalize()}s of the 40 genomes (full scenario)"
        )
        + ": speed-up against miss rate, one point per genome and cache",
        x=0.01,
        ha="left",
        fontsize=10,
        color=INK,
        fontweight="bold",
    )
    fig.tight_layout(rect=(0, 0.06, 1, 0.97), w_pad=1.5)
    save(fig, f"{table_name(scenario, assay)}_figure")


def comparison_figure(
    rows: list[dict],
    order: list[str],
    ticks: dict[str, list[str]],
    name: str,
    title: str,
    logtime: bool = False,
) -> None:
    """Speed-up (top) and time per input (bottom) against the parts in order (scenarios or
    assays), one column per annotator. logtime: time on a log scale, in seconds.
    """
    plt = plt_setup()
    from matplotlib.lines import Line2D

    fig, axes = plt.subplots(2, 4, figsize=(13, 6.6), facecolor=SURFACE)
    by = {(r["part"], r["an"], r["arm"]): r for r in rows}
    xs = range(len(order))
    tu = 1 if logtime else 60  # seconds per unit of the time axis
    for j, (an, label) in enumerate(ANNOTATORS.items()):
        top, bot = axes[0, j], axes[1, j]
        for arm, mk, filled, c in [
            ("af001", "o", False, COLOUR[an]),
            ("cohort", "s", True, COLOUR[an]),
            ("rerun", "^", True, COLOUR[an]),
            ("af001_n10", "o", False, ORANGE),
            ("cohort_n10", "s", True, ORANGE),
        ]:
            p = [
                (i, by[(s, an, arm)]) for i, s in enumerate(order) if (s, an, arm) in by
            ]
            if not p:
                continue
            x = [i for i, _ in p]
            y = [r["obs"] for _, r in p]
            top.plot(x, y, color=c, lw=1.2, zorder=2)
            top.errorbar(
                x,
                y,
                yerr=[
                    [r["obs"] - r["obs_q1"] for _, r in p],
                    [r["obs_q3"] - r["obs"] for _, r in p],
                ],
                fmt="none",
                ecolor=c,
                elinewidth=1,
                capsize=0,
                zorder=2,
            )
            top.scatter(
                x,
                y,
                s=52 if mk == "^" else 34,
                marker=mk,
                zorder=3,
                facecolor=c if filled else SURFACE,
                edgecolor=SURFACE if filled else c,
                linewidth=1.3,
            )
        top.set_yscale("log")
        hi = max(r["obs_q3"] for r in rows if r["an"] == an) * 1.5
        lo = min(1, min(r["obs_q1"] for r in rows if r["an"] == an) * 0.8)
        top.set_ylim(lo, hi)
        logticks(top, lo, hi)
        if lo < 1:
            top.axhline(1, color=INK2, lw=0.8, zorder=1)
        top.set_title(label, loc="left", fontsize=9, color=INK)
        for arm, ls, mk, filled in [
            (
                "rerun",
                "-",
                "D",
                True,
            ),  # D is the same in every arm: take it from the rerun row
            ("af001", (0, (4, 3)), "o", False),
        ]:
            y = [by[(s, an, arm)]["D" if filled else "C"] / tu for s in order]
            bot.plot(list(xs), y, color=COLOUR[an], lw=1.2, ls=ls, zorder=2)
            bot.scatter(
                list(xs),
                y,
                s=34,
                marker=mk,
                zorder=3,
                facecolor=COLOUR[an] if filled else SURFACE,
                edgecolor=SURFACE if filled else COLOUR[an],
                linewidth=1.3,
            )
        n10 = [
            (i, by[(s, an, "af001_n10")])
            for i, s in enumerate(order)
            if (s, an, "af001_n10") in by
        ]
        if n10:
            x = [i for i, _ in n10]
            y = [r["C"] / tu for _, r in n10]
            bot.plot(x, y, color=ORANGE, lw=1.2, ls=(0, (4, 3)), zorder=2)
            bot.scatter(
                x,
                y,
                s=34,
                marker="o",
                zorder=3,
                facecolor=SURFACE,
                edgecolor=ORANGE,
                linewidth=1.3,
            )
        if logtime:
            bot.set_yscale("log")
            v = [r[c] for r in rows if r["an"] == an for c in ("D", "C")]
            lo_t, hi_t = min(v) / 1.6, max(v) * 1.6
            bot.set_ylim(lo_t, hi_t)
            tt = [
                (t, lab)
                for t, lab in [
                    (1, "1 s"),
                    (3, "3 s"),
                    (10, "10 s"),
                    (30, "30 s"),
                    (60, "1 min"),
                    (180, "3 min"),
                    (600, "10 min"),
                    (1800, "30 min"),
                    (3600, "1 h"),
                    (3 * 3600, "3 h"),
                    (10 * 3600, "10 h"),
                ]
                if lo_t <= t <= hi_t
            ]
            bot.set_yticks([t for t, _ in tt], [lab for _, lab in tt])
        else:
            bot.set_ylim(0, max(by[(s, an, "rerun")]["D"] for s in order) / tu * 1.12)
        for ax in (top, bot):
            style(ax)
            ax.set_xlim(-0.35, len(order) - 0.65)
            ax.set_xticks(list(xs), ticks[an])
    axes[0, 0].set_ylabel("Speed-up  D / C  (median, IQR)")
    axes[1, 0].set_ylabel(
        "Time per input (median)" if logtime else "Time per genome, min (median)"
    )
    h = [
        Line2D(
            [],
            [],
            ls="",
            marker="o",
            ms=6,
            mfc=SURFACE,
            mec=INK2,
            mew=1.2,
            label="gnomAD AF≥1% cache",
        ),
        Line2D(
            [],
            [],
            ls="",
            marker="s",
            ms=6,
            mfc=INK2,
            mec=SURFACE,
            label="cohort cache (+6 genomes)",
        ),
        Line2D(
            [],
            [],
            ls="",
            marker="^",
            ms=6,
            mfc=INK2,
            mec=SURFACE,
            label="rerun (all hits)",
        ),
        Line2D(
            [],
            [],
            ls="",
            marker="o",
            ms=6,
            mfc=SURFACE,
            mec=ORANGE,
            mew=1.2,
            label="fastVEP, misses at 1 kb",
        ),
        Line2D(
            [],
            [],
            color=INK2,
            lw=1.2,
            marker="D",
            ms=5,
            mfc=INK2,
            mec=SURFACE,
            label="direct annotation (bottom)",
        ),
        Line2D(
            [],
            [],
            color=INK2,
            lw=1.2,
            ls=(0, (4, 3)),
            marker="o",
            ms=5,
            mfc=SURFACE,
            mec=INK2,
            label="with the AF≥1% cache (bottom)",
        ),
    ]
    fig.legend(
        handles=h,
        loc="lower center",
        ncol=6,
        frameon=False,
        fontsize=7.6,
        handlelength=3.6,
        labelcolor=INK,
        bbox_to_anchor=(0.5, -0.005),
    )
    fig.suptitle(
        title,
        x=0.01,
        ha="left",
        fontsize=10,
        color=INK,
        fontweight="bold",
    )
    fig.tight_layout(rect=(0, 0.05, 1, 0.97), w_pad=1.5, h_pad=1.2)
    save(fig, name)


def calibration_figure(pairs: list[dict]) -> None:
    """Speed-up on ITCCdev against ITCCprod, per genome and cache."""
    plt = plt_setup()
    from matplotlib.lines import Line2D

    fig, axes = plt.subplots(1, 4, figsize=(13, 3.9), facecolor=SURFACE)
    for ax, (an, label) in zip(axes, ANNOTATORS.items(), strict=True):
        g = [p for p in pairs if p["an"] == an]
        lo = min(min(p["obs"], p["prod"]["obs"]) for p in g) / 1.3
        hi = max(max(p["obs"], p["prod"]["obs"]) for p in g) * 1.3
        ax.plot([lo, hi], [lo, hi], color=INK2, lw=1, ls=(0, (4, 3)), zorder=1)
        for arm, mk in [
            ("af001", "o"),
            ("cohort", "s"),
            ("af001_n10", "o"),
            ("cohort_n10", "s"),
            ("rerun", "^"),
        ]:
            p = [x for x in g if x["arm"] == arm]
            c = ORANGE if arm.endswith("_n10") else COLOUR[an]
            filled = arm.startswith("cohort") or arm == "rerun"
            ax.scatter(
                [x["prod"]["obs"] for x in p],
                [x["obs"] for x in p],
                s=24,
                marker=mk,
                zorder=3,
                facecolor=c if filled else SURFACE,
                edgecolor=c,
                linewidth=1.1,
            )
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        logticks(ax, lo, hi)
        logticks(ax, lo, hi, "x")
        style(ax)
        f = med(p["prod"]["D"] / p["D"] for p in g if p["arm"] == "rerun")
        ax.set_title(
            f"{label}\ndirect run {f:.1f}x faster on EPYC",
            loc="left",
            fontsize=9,
            color=INK,
        )
        ax.set_xlabel("Speed-up on ITCCprod (Broadwell)")
    axes[0].set_ylabel("Speed-up on ITCCdev (EPYC Rome)")
    h = [
        Line2D(
            [],
            [],
            ls="",
            marker="o",
            ms=6,
            mfc=SURFACE,
            mec=INK2,
            mew=1.1,
            label="gnomAD AF≥1% cache",
        ),
        Line2D(
            [], [], ls="", marker="s", ms=6, mfc=INK2, mec=INK2, label="cohort cache"
        ),
        Line2D(
            [],
            [],
            ls="",
            marker="^",
            ms=6,
            mfc=INK2,
            mec=INK2,
            label="rerun (all hits)",
        ),
        Line2D(
            [],
            [],
            ls="",
            marker="o",
            ms=6,
            mfc=ORANGE,
            mec=ORANGE,
            label="fastVEP, misses at 1 kb",
        ),
        Line2D([], [], color=INK2, lw=1, ls=(0, (4, 3)), label="same speed-up on both"),
    ]
    fig.legend(
        handles=h,
        loc="lower center",
        ncol=5,
        frameon=False,
        fontsize=7.6,
        labelcolor=INK,
        bbox_to_anchor=(0.5, -0.01),
    )
    fig.suptitle(
        "Same 6 genomes, two CPU generations: speed-up of each cache, one point per genome",
        x=0.01,
        ha="left",
        fontsize=10,
        color=INK,
        fontweight="bold",
    )
    fig.tight_layout(rect=(0, 0.07, 1, 0.97), w_pad=1.5)
    save(fig, "calibration_figure")


def scaling_figure(rows: list[dict]) -> None:
    """Wall time and speed-up against cores, one column per annotator."""
    plt = plt_setup()
    from matplotlib.lines import Line2D

    samples = sorted({r["sample"] for r in rows}, key=lambda s: s != "KPGP-00128")
    fig, axes = plt.subplots(2, 4, figsize=(13, 7), facecolor=SURFACE)
    arms = [
        ("uncached", INK2, "-"),
        ("af001", None, "-"),
        ("af001_n10", ORANGE, "-"),
        ("rerun", None, (0, (4, 3))),
    ]
    for j, (an, label) in enumerate(ANNOTATORS.items()):
        g = [r for r in rows if r["annotator"] == an and r["mem_gb"] == "NA"]
        ax = axes[0, j]
        for arm, c, ls in arms:
            p = sorted(
                (r for r in g if r["arm"] == arm and r["sample"] == samples[0]),
                key=lambda r: r["cores"],
            )
            if p:
                ax.plot(
                    [r["cores"] for r in p],
                    [r["t"] for r in p],
                    color=c or COLOUR[an],
                    ls=ls,
                    lw=1.6,
                    marker="o",
                    ms=4,
                    zorder=3,
                )
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        ts = [r["t"] for r in g if r["sample"] == samples[0] and r["t"] == r["t"]]
        ticks = [
            t
            for t in [20, 50, 100, 200, 500, 1000, 2000, 5000, 10000, 20000]
            if min(ts) / 1.3 <= t <= max(ts) * 1.3
        ]
        ax.set_yticks(ticks, [f"{t:,}" for t in ticks])
        ax.set_ylim(min(ts) / 1.3, max(ts) * 1.3)
        ax.set_title(
            f"{label}\nwall time, {samples[0]}", loc="left", fontsize=9, color=INK
        )
        ax.set_ylabel("Wall time (s)" if j == 0 else "")
        ax = axes[1, j]
        for s, ls in zip(samples, ["-", (0, (2, 2))], strict=False):
            for arm, c, _ls in arms[1:]:
                p = sorted(
                    (r for r in g if r["arm"] == arm and r["sample"] == s),
                    key=lambda r: r["cores"],
                )
                if p:
                    ax.plot(
                        [r["cores"] for r in p],
                        [r["speedup"] for r in p],
                        color=c or COLOUR[an],
                        ls=ls,
                        lw=1.6,
                        marker="^" if arm == "rerun" else "o",
                        ms=4,
                        zorder=3,
                    )
            if s == samples[0]:
                for arm, _c, _ls in arms[1:]:
                    p = [
                        r
                        for r in g
                        if r["arm"] == arm and r["sample"] == s and r["cores"] == 16
                    ]
                    if p:
                        ax.annotate(
                            "rerun"
                            if arm == "rerun"
                            else ("1 kb" if arm.endswith("n10") else "1%"),
                            (16, p[0]["speedup"]),
                            xytext=(5, 0),
                            textcoords="offset points",
                            va="center",
                            fontsize=7.5,
                            color=INK2,
                        )
        ax.set_xscale("log", base=2)
        ax.set_yscale("log")
        sp = [r["speedup"] for r in g if r["speedup"] == r["speedup"]]
        logticks(ax, 1, max(sp) * 1.3)
        ax.set_ylim(min(1, min(sp) / 1.2), max(sp) * 1.3)
        ax.set_title("speed-up over direct", loc="left", fontsize=9, color=INK)
        ax.set_ylabel("Speed-up  D / C" if j == 0 else "")
        for a in axes[:, j]:
            a.set_xticks([1, 2, 4, 8, 16], ["1", "2", "4", "8", "16"])
            a.set_xlim(0.8, 26)
            a.set_xlabel("Cores")
            style(a)
    h = [
        Line2D([], [], color=INK2, lw=1.6, marker="o", ms=4, label="direct"),
        Line2D([], [], color=INK, lw=1.6, marker="o", ms=4, label="gnomAD AF≥1% cache"),
        Line2D(
            [],
            [],
            color=ORANGE,
            lw=1.6,
            marker="o",
            ms=4,
            label="fastVEP, misses at 1 kb",
        ),
        Line2D(
            [],
            [],
            color=INK,
            lw=1.6,
            ls=(0, (4, 3)),
            marker="^",
            ms=4,
            label="rerun (all hits)",
        ),
        Line2D([], [], color=INK2, lw=1.6, label=f"speed-up: {samples[0]} (8% misses)"),
        Line2D(
            [],
            [],
            color=INK2,
            lw=1.6,
            ls=(0, (2, 2)),
            label=f"speed-up: {samples[-1]} (21% misses)",
        ),
    ]
    fig.legend(
        handles=h,
        loc="lower center",
        ncol=3,
        frameon=False,
        fontsize=7.6,
        labelcolor=INK,
        bbox_to_anchor=(0.5, -0.005),
    )
    fig.suptitle(
        "Scaling with cores (ITCCdev): every process of a run on n cores, n annotator threads",
        x=0.01,
        ha="left",
        fontsize=10,
        color=INK,
        fontweight="bold",
    )
    fig.tight_layout(rect=(0, 0.07, 1, 0.97), w_pad=1.5, h_pad=1.5)
    save(fig, "scaling_figure")


def main() -> None:
    """Check the data, then write every table and figure."""
    u = units()
    bad = direct_digests(u)
    assert not bad, "direct outputs differ:\n" + "\n".join(bad)
    RES.mkdir(exist_ok=True)
    fig = "--no-figure" not in sys.argv
    for scenario in SOURCES:
        pts = campaign_points(u, scenario)
        if not pts:
            continue
        write_campaign(campaign_rows(pts, scenario), pts, scenario)
        if fig:
            campaign_figure(pts, scenario)
        print(
            f"campaign {scenario}: {len({(x['an'], x['sample']) for x in pts})} genome runs"
        )
    for assay in ASSAY_ORDER[:2]:
        pts = campaign_points(u, "full", assay=assay)
        if not pts:
            continue
        write_campaign(campaign_rows(pts, "full"), pts, "full", assay)
        if fig:
            campaign_figure(pts, "full", assay)
        print(f"{assay}: {len({(x['an'], x['sample']) for x in pts})} genome runs")
    srows = part_rows(u, [(s, s, "wgs") for s in SCENARIO_ORDER])
    if srows:
        write_scenarios(srows)
        if fig:
            comparison_figure(
                srows,
                SCENARIO_ORDER,
                {
                    an: [f"{s}\n{SOURCES[s][an]} sources" for s in SCENARIO_ORDER]
                    for an in ANNOTATORS
                },
                "scenarios_figure",
                "Annotation sources and the gain from vcfcache: 40 whole genomes per scenario",
            )
        print("scenarios: full, light and vanilla side by side")
    arows = part_rows(u, [(a, "full", a) for a in ASSAY_ORDER])
    if arows:
        write_assays(arows)
        if fig:
            comparison_figure(
                arows,
                ASSAY_ORDER,
                {an: ["panel", "exome", "genome"] for an in ANNOTATORS},
                "assays_figure",
                "Panel, exome and genome: the 40 genomes, full scenario",
                logtime=True,
            )
        print("assays: panel, exome and genome side by side")
    if (DATA / "builds.tsv").exists():
        print(f"builds: {len(builds(u))} rows")
    if any(k[0] == "calibration" for k in u):
        _, pairs = calibration(u)
        if fig:
            calibration_figure(pairs)
        print(
            f"calibration: {len({(p['an'], p['sample']) for p in pairs})} genome runs"
        )
    if any(k[0] == "scaling" for k in u):
        rows = scaling(u)
        if fig:
            scaling_figure(rows)
        print(f"scaling: {len(rows)} rows")
    print(
        f"checked {len(u)} genome runs; direct outputs equal across clusters and core counts"
        " (Ensembl VEP: across runs with the same number of forks)"
    )


if __name__ == "__main__":
    main()
