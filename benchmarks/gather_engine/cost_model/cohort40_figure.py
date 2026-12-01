"""Table and figure of the 40-genome campaign (cohort40.sh).

Reads results/cohort40/<annotator>/wgs_<sample>/{runs,compare}.tsv and results/cohort40/prep/samples.tsv
(20 KPGP and 20 SGDP whole genomes, GRCh38; one run per arm; all arms of a genome on one node, the
direct run last) and writes
  results/cohort40_table.tsv / .md     one row per annotator x cache x miss-step width
  results/cohort40_figure.png / .pdf   speed-up against miss rate per genome (needs matplotlib)

Per genome and arm, with D = direct (uncached) time, R = rerun time (no misses: vcfcache's own cost),
m = miss fraction, C = cached time: speed-up D / C, ideal speed-up D / (R + m D) and cost per miss
(C - R) / (m D), as in figure.py. The table gives the median over genomes and the range.

Usage: python cohort40_figure.py [--no-figure]
"""

from __future__ import annotations

import statistics as st
import sys
from pathlib import Path

RES = Path(__file__).resolve().parent / "results"
C40 = RES / "cohort40"
ANNOTATORS = [  # (directory, label, sources)
    ("fastvep", "fastVEP 0.5.0", 11),
    ("veprs", "vep-rs 0.5.0", 11),
    ("vep116", "Ensembl VEP 116.3", 11),
    ("snpeff", "SnpEff 5.4c", 8),  # the 8 VCF sources of the VEP stack, through SnpSift
]
ARMS = {
    "af001": ("gnomAD AF>=1%", "65 kb"),
    "af001_n10": ("gnomAD AF>=1%", "1 kb"),
    "cohort": ("cohort", "65 kb"),
    "cohort_n10": ("cohort", "1 kb"),
    "rerun": ("rerun (all hits)", "-"),
}
# What a cached run may differ in from the direct run (see figure.py): Ensembl VEP's HGNC_ID
# (Ensembl/ensembl-vep#1959) and the order of INFO tags in SnpEff + SnpSift output.
ALLOWED = {"records", "identical", "HGNC_ID only", "HGNC_ID genes", "identical (INFO tag order only)"}


def samples() -> dict[str, tuple[str, str]]:
    """Evaluation genomes: sample -> (cohort, superpopulation)."""
    out = {}
    for line in (C40 / "prep" / "samples.tsv").read_text().splitlines():
        f = line.split("\t")
        if f[2] == "evaluation" and f[4] == "GRCh38":
            out[f[1]] = (f[0], f[3])
    assert len(out) == 40, len(out)
    return out


def genome(an: str, s: str) -> dict:
    """Runs of one genome, checked: one node, every arm present once, outputs as allowed."""
    d = C40 / an / f"wgs_{s}"
    runs = {}
    for line in (d / "runs.tsv").read_text().splitlines():
        f = line.split("\t")
        assert f[0] == s and f[1] not in runs, f"{an} {s}: {line}"
        runs[f[1]] = dict(n=int(f[2]), miss=None if f[3] == "NA" else int(f[3]), t=float(f[4]),
                          digest=f[5], host=f[6], peak=float(f[7]))
    cached = set(runs) - {"uncached"}
    want = {"af001", "cohort", "rerun"} | ({"af001_n10", "cohort_n10"} if an == "fastvep" else set())
    assert cached == want and "uncached" in runs, f"{an} {s}: arms {sorted(runs)}"
    assert len({r["host"] for r in runs.values()}) == 1, f"{an} {s}: several nodes"
    seen, rec, ok = set(), {}, {}
    for line in (d / "compare.tsv").read_text().splitlines():
        f = line.split("\t")
        seen.add(f[1])
        if an in ("fastvep", "veprs"):
            assert f[2] == "identical", f"{an} {s}: {line}"
            assert runs[f[1]]["digest"] == runs["uncached"]["digest"]
            continue
        assert f[2] in ALLOWED, f"{an} {s}: {line}"
        if f[2] == "records":
            rec[f[1]] = int(f[3])
        elif f[2] != "HGNC_ID genes":
            ok[f[1]] = ok.get(f[1], 0) + int(f[3])
    assert seen == cached, f"{an} {s}: compared {seen}"
    assert all(rec[a] == ok[a] == runs["uncached"]["n"] for a in rec), f"{an} {s}: records"
    return runs


def per_genome() -> list[dict]:
    """One dict per annotator x genome x cached arm."""
    out = []
    for an, label, _ in ANNOTATORS:
        for s, (cohort, pop) in samples().items():
            runs = genome(an, s)
            dt, rt = runs["uncached"]["t"], runs["rerun"]["t"]
            for arm, r in runs.items():
                if arm == "uncached":
                    continue
                m = r["miss"] / r["n"]
                out.append(dict(an=an, label=label, sample=s, cohort=cohort, pop=pop, arm=arm, D=dt,
                                R=rt, C=r["t"], m=m, n=r["n"], obs=dt / r["t"], ideal=dt / (rt + m * dt),
                                ratio=(r["t"] - rt) / (m * dt) if m else float("nan"),
                                host=r["host"], peak=r["peak"], peak_direct=runs["uncached"]["peak"]))
    return out


def med(xs) -> float:
    return st.median(list(xs))


def rows(pg: list[dict]) -> list[dict]:
    out = []
    for an, label, nsrc in ANNOTATORS:
        for arm, (cache, width) in ARMS.items():
            g = [x for x in pg if x["an"] == an and x["arm"] == arm]
            if not g:
                continue
            obs = [x["obs"] for x in g]
            r = dict(annotator=label, sources=nsrc, cache=cache,
                     miss_width=width if an == "fastvep" else "-", genomes=len(g),
                     D=med(x["D"] for x in g), C=med(x["C"] for x in g), m=med(x["m"] for x in g),
                     m_min=min(x["m"] for x in g), m_max=max(x["m"] for x in g),
                     obs=med(obs), obs_min=min(obs), obs_max=max(obs),
                     obs_q1=st.quantiles(obs, n=4)[0], obs_q3=st.quantiles(obs, n=4)[2],
                     ideal=med(x["ideal"] for x in g),
                     share=med(x["obs"] / x["ideal"] for x in g),
                     ratio=med(x["ratio"] for x in g) if arm != "rerun" else float("nan"),
                     kpgp=med(x["obs"] for x in g if x["cohort"] == "kpgp"),
                     sgdp=med(x["obs"] for x in g if x["cohort"] == "sgdp"),
                     peak=max(max(x["peak"], x["peak_direct"]) for x in g))
            out.append(r)
    return out


def write_tables(rs: list[dict], pg: list[dict]) -> None:
    head = ["annotator", "sources", "cache", "miss_width", "genomes", "direct_s", "cached_s",
            "miss_pct", "miss_pct_min", "miss_pct_max", "speedup", "speedup_q1", "speedup_q3",
            "speedup_min", "speedup_max", "speedup_kpgp", "speedup_sgdp", "ideal_speedup",
            "share_of_ideal", "miss_cost_ratio", "peak_gb"]
    lines = ["\t".join(head)]
    md = ["| Annotator | Cache | Miss-step blocks | Direct (s) | Cached (s) | Misses (range) | "
          "Speed-up | IQR | Range | KPGP | SGDP | Ideal | Share of ideal | Cost per miss |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    nan = lambda v: v != v  # noqa: E731
    for r in rs:
        ratio = "" if nan(r["ratio"]) else f"{r['ratio']:.2f}"
        lines.append("\t".join(map(str, [
            r["annotator"], r["sources"], r["cache"], r["miss_width"], r["genomes"], f"{r['D']:.0f}",
            f"{r['C']:.1f}", f"{100 * r['m']:.2f}", f"{100 * r['m_min']:.2f}", f"{100 * r['m_max']:.2f}",
            f"{r['obs']:.2f}", f"{r['obs_q1']:.2f}", f"{r['obs_q3']:.2f}", f"{r['obs_min']:.2f}",
            f"{r['obs_max']:.2f}", f"{r['kpgp']:.2f}", f"{r['sgdp']:.2f}", f"{r['ideal']:.2f}",
            f"{r['share']:.2f}", ratio, f"{r['peak']:.1f}"])))
        mr = "0" if r["m_max"] == 0 else f"{100 * r['m']:.1f}% ({100 * r['m_min']:.1f}-{100 * r['m_max']:.1f})"
        md.append(
            f"| {r['annotator']} | {r['cache']} | {r['miss_width']} | {r['D']:.0f} | {r['C']:.0f} | {mr} | "
            f"**{r['obs']:.2f}x** | {r['obs_q1']:.2f}-{r['obs_q3']:.2f} | {r['obs_min']:.2f}-{r['obs_max']:.2f} | "
            f"{r['kpgp']:.2f}x | {r['sgdp']:.2f}x | {r['ideal']:.1f}x | {100 * r['share']:.0f}% | "
            f"{ratio + 'x' if ratio else '-'} |")
    (RES / "cohort40_table.tsv").write_text("\n".join(lines) + "\n")
    n = [x["n"] for x in pg if x["an"] == "fastvep" and x["arm"] == "rerun"]
    note = (
        f"\n40 whole genomes (20 KPGP, 20 SGDP; GRCh38; {min(n) / 1e6:.2f}-{max(n) / 1e6:.2f} M variants), "
        "one run per arm, every arm of a genome on one node with the direct run last; median over genomes, "
        "IQR and range. Annotator settings and threads as in the three-sample missions. Caches: gnomAD v4.1 joint AF>=1% "
        "blueprint (18.9 M sites); cohort = that blueprint plus 6 training genomes (3 KPGP, 3 SGDP; not "
        "among the 40); rerun = a cache that holds the genome's own sites. Outputs: fastVEP and vep-rs "
        "identical to direct annotation in every arm (digest); Ensembl VEP identical except HGNC_ID in "
        "a few hundred records per genome (known VEP bug Ensembl/ensembl-vep#1959); SnpEff identical up to "
        "the order of INFO tags. Ideal = D / (R + m D), cost per miss = (C - R) / (m D), as in "
        "cost_model_table.md. The .tsv adds peak_gb: the highest node memory in use (GB) in any run of that row, direct run "
        "included.\n")
    (RES / "cohort40_table.md").write_text("\n".join(md) + "\n" + note)


BLUE, ORANGE, AQUA, GREY, VIOLET, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#8a8984", "#7a4fc4", "#f2a600"
INK, INK2, GRID, SURFACE = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
COLOUR = {"veprs": AQUA, "vep116": VIOLET, "snpeff": YELLOW}


def figure(pg: list[dict]) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "axes.edgecolor": INK2,
                         "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
                         "axes.linewidth": 0.8})
    fig, axes = plt.subplots(1, 4, figsize=(13, 4.2), sharex=True, facecolor=SURFACE)
    xmax = 100 * max(x["m"] for x in pg) * 1.05
    for ax, (an, label, nsrc) in zip(axes, ANNOTATORS, strict=True):
        g = [x for x in pg if x["an"] == an]
        rd = med(x["R"] / x["D"] for x in g if x["arm"] == "rerun")
        ms = [i / 200 * xmax / 100 for i in range(201)]
        ax.plot([100 * m for m in ms], [1 / (rd + m) for m in ms], color=INK2, lw=1, ls=(0, (4, 3)),
                zorder=1)
        series = [("af001", "o"), ("cohort", "s")]
        if an == "fastvep":
            series += [("af001_n10", "o"), ("cohort_n10", "s")]
        for arm, mk in series + [("rerun", "^")]:
            pts = [x for x in g if x["arm"] == arm]
            c = (ORANGE if arm.endswith("_n10") else BLUE) if an == "fastvep" else COLOUR[an]
            filled = arm.startswith("cohort") or arm == "rerun"
            ax.scatter([100 * x["m"] for x in pts], [x["obs"] for x in pts], s=22, marker=mk, zorder=3,
                       facecolor=c if filled else SURFACE, edgecolor=c, linewidth=1.1, alpha=0.9)
        ax.set_yscale("log")
        top = max(x["obs"] for x in g) * 1.6
        ax.set_ylim(1, top)
        ticks = [t for t in [1, 2, 3, 5, 10, 20, 50, 100, 200, 500] if t <= top]
        ax.set_yticks(ticks, [f"{t}x" for t in ticks])
        ax.minorticks_off()
        ax.set_xlim(-0.5, xmax)
        ax.grid(True, color=GRID, lw=0.6, zorder=0)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        d = med(x["D"] for x in g if x["arm"] == "rerun")
        ax.set_title(f"{label}\n{nsrc} sources, direct {d / 60:.0f} min (median)", loc="left",
                     fontsize=9, color=INK)
        ax.set_xlabel("Misses (% of the genome's variants)")
        ax.set_facecolor(SURFACE)
    axes[0].set_ylabel("Speed-up over direct annotation  D / C")
    h = [Line2D([], [], ls="", marker="o", ms=6, mfc=SURFACE, mec=INK2, mew=1.1, label="gnomAD AF≥1% cache"),
         Line2D([], [], ls="", marker="s", ms=6, mfc=INK2, mec=INK2, label="cohort cache (+6 genomes)"),
         Line2D([], [], ls="", marker="^", ms=6, mfc=INK2, mec=INK2, label="rerun (all hits)"),
         Line2D([], [], ls="", marker="o", ms=6, mfc=BLUE, mec=BLUE, label="fastVEP, misses at 65 kb"),
         Line2D([], [], ls="", marker="o", ms=6, mfc=ORANGE, mec=ORANGE, label="fastVEP, misses at 1 kb"),
         Line2D([], [], color=INK2, lw=1, ls=(0, (4, 3)), label="ideal: every miss costs one direct variant")]
    fig.legend(handles=h, loc="lower center", ncol=6, frameon=False, fontsize=7.6, labelcolor=INK,
               bbox_to_anchor=(0.5, -0.01))
    fig.suptitle("40 whole genomes (20 KPGP, 20 SGDP): speed-up against miss rate, one point per genome and cache",
                 x=0.01, ha="left", fontsize=10, color=INK, fontweight="bold")
    fig.tight_layout(rect=(0, 0.06, 1, 0.97), w_pad=1.5)
    for ext in ("png", "pdf"):
        fig.savefig(RES / f"cohort40_figure.{ext}", dpi=300, facecolor=SURFACE)


if __name__ == "__main__":
    pg = per_genome()
    rs = rows(pg)
    write_tables(rs, pg)
    print((RES / "cohort40_table.md").read_text())
    if "--no-figure" not in sys.argv:
        figure(pg)
