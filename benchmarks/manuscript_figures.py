#!/usr/bin/env python3
"""Main figures of the vcfcache 0.6.0 manuscript, from data/ via analyze.py's functions.

  fig1  (A) how a cached run works; (B) time per genome, direct and cached, 4 annotators
  fig2  40 genomes: speed-up against miss rate, per annotator, with the ideal D / (R + m D)
  fig3  what decides the gain: annotation sources (scenarios) and cores
  fig4  (A) panel, exome and genome; (B) building your own cache: node-hours returned

Writes results/manuscript_fig<n>.{png,pdf} (journal width, 7 in). The supplementary figures are
analyze.py's own (campaign, scenarios, assays, calibration, scaling).
Usage: python benchmarks/manuscript_figures.py   (needs matplotlib, e.g. /usr/bin/python3)
"""

from __future__ import annotations

from decimal import ROUND_HALF_UP, Decimal

import analyze as A

OUT = A.RES
W = 7.0  # inches, two-column journal width
ORDER = list(A.ANNOTATORS)
NAME = {
    "fastvep": "fastVEP",
    "veprs": "vep-rs",
    "vep116": "Ensembl VEP",
    "snpeff": "SnpEff",
}
N10 = A.ORANGE  # fastVEP with its misses read from 1 kb sources


def fold(x: float) -> str:
    """Speed-up with one decimal, rounded half up (6.85 -> 6.9x)."""
    return f"{Decimal(repr(x)).quantize(Decimal('0.1'), ROUND_HALF_UP)}x"


def setup():
    """Set up matplotlib with the shared style, a bit smaller for print."""
    plt = A.plt_setup()
    plt.rcParams.update({"font.size": 7, "axes.titlesize": 7.5, "legend.fontsize": 6.5})
    return plt


def letter(ax, s: str, x: float = -0.16, y: float = 1.06) -> None:
    """Panel letter."""
    ax.text(
        x, y, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom"
    )


def save(fig, name: str) -> None:
    """Write png (300 dpi) and pdf without a creation date, so reruns give identical files."""
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        meta = {"CreationDate": None} if ext == "pdf" else {}
        fig.savefig(
            OUT / f"manuscript_{name}.{ext}", dpi=300, facecolor="white", metadata=meta
        )
    print(f"results/manuscript_{name}.png")


# ---------------------------------------------------------------- figure 1
def fig1(plt, pts: list[dict]) -> None:
    """(A) schematic of a cached run; (B) time per genome direct vs cached."""
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

    fig = plt.figure(figsize=(W, 3.0))
    ax = fig.add_axes([0.0, 0.0, 0.5, 0.93])
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 10)
    ax.axis("off")
    letter(ax, "A", 0.0, 1.0)

    def box(x, y, w, h, text, fc, ec=A.INK2, bold=False):
        ax.add_patch(
            FancyBboxPatch(
                (x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.25", fc=fc, ec=ec,
                lw=0.8,
            )
        )  # fmt: skip
        ax.text(
            x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=6.5,
            fontweight="bold" if bold else "normal", color=A.INK,
        )  # fmt: skip

    def arrow(x0, y0, x1, y1, text="", dx=0.0, dy=0.0, ha="center"):
        ax.add_patch(
            FancyArrowPatch(
                (x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=8, lw=0.9, color=A.INK2,
                shrinkA=0, shrinkB=0,
            )
        )  # fmt: skip
        if text:
            ax.text(
                (x0 + x1) / 2 + dx, (y0 + y1) / 2 + dy, text, fontsize=6, ha=ha, va="center",
                color=A.INK2,
            )  # fmt: skip

    light, blue, grey = "#eef4fc", "#d9e8fa", "#f1f0ed"
    # once: blueprint + recipe -> cache
    ax.text(1.0, 9.55, "Once", fontsize=7, fontweight="bold", color=A.INK)
    box(0.3, 7.6, 2.9, 1.5, "Blueprint\ne.g. gnomAD AF ≥ 1%\n18.9 M sites", grey)
    box(3.9, 7.6, 2.4, 1.5, "Your recipe\nannotator, flags,\nsources", grey)
    box(
        7.0,
        7.6,
        2.7,
        1.5,
        "Cache\nannotated sites\n(or download one)",
        blue,
        bold=False,
    )
    arrow(3.2, 8.35, 3.9, 8.35)
    arrow(6.3, 8.35, 7.0, 8.35)
    # every sample
    ax.text(0.3, 6.55, "Every sample", fontsize=7, fontweight="bold", color=A.INK)
    box(0.3, 3.9, 2.2, 2.0, "Input\nVCF / BCF\n(records kept\nas they are)", light)
    box(3.6, 4.95, 2.9, 1.25, "Hits: annotations\ncopied from the cache", blue)
    box(3.6, 3.15, 2.9, 1.25, "Misses: the same\nrecipe, misses only", grey)
    box(
        7.2,
        3.9,
        2.5,
        2.0,
        "Output BCF\nsame records,\nsame order as\ndirect annotation",
        light,
    )
    arrow(2.5, 5.25, 3.6, 5.55)
    arrow(2.5, 4.55, 3.6, 3.8)
    arrow(6.5, 5.55, 7.2, 5.25)
    arrow(6.5, 3.8, 7.2, 4.55)
    arrow(8.35, 7.6, 5.4, 6.2)
    ax.text(
        0.3, 1.7,
        "Speed-up D / C ≤ D / (R + m·D)\n"
        "D direct time, R vcfcache's own cost (all hits),\n"
        "m miss fraction: the ideal when a miss costs\nwhat a variant costs in the direct run",
        fontsize=6.3, color=A.INK, va="center", linespacing=1.35,
    )  # fmt: skip

    # (B) time per genome
    bx = fig.add_axes([0.62, 0.24, 0.36, 0.63])
    letter(bx, "B", -0.32, 1.03)
    rows = []
    for an in ORDER:
        arm = "af001_n10" if an == "fastvep" else "af001"
        g = [x for x in pts if x["an"] == an and x["arm"] == arm]
        rows.append(
            (an, A.med(x["D"] for x in g) / 60, A.med(x["C"] for x in g) / 60,
             A.med(x["obs"] for x in g))
        )  # fmt: skip
    y = range(len(rows))
    for i, (an, d, c, sp) in enumerate(rows):
        bx.barh(i - 0.19, d, 0.36, color="#9a9994", zorder=3)
        bx.barh(i + 0.19, c, 0.36, color=A.COLOUR[an], zorder=3)
        bx.text(
            d + 4, i - 0.19, f"{d:.0f} min", va="center", fontsize=6.3, color=A.INK2
        )
        bx.text(
            c + 4, i + 0.19, f"{c:.0f} min  ({fold(sp)})", va="center", fontsize=6.3,
            color=A.INK,
        )  # fmt: skip
    bx.set_yticks(list(y), [NAME[r[0]] for r in rows])
    bx.invert_yaxis()
    bx.set_xlim(0, 300)
    bx.set_xlabel("Time per genome, min (median of 40)")
    A.style(bx)
    bx.set_facecolor("white")
    bx.grid(axis="y", visible=False)
    bx.set_title(
        "Whole genome, 11 sources: direct (grey)\nand with the public gnomAD AF ≥ 1% cache",
        loc="left", fontsize=7,
    )  # fmt: skip
    bx.text(
        0, -0.33, "fastVEP: misses read from 1 kb copies of its sources", transform=bx.transAxes,
        fontsize=5.8, color=A.INK2,
    )  # fmt: skip
    save(fig, "fig1")
    plt.close(fig)


# ---------------------------------------------------------------- figure 2
def fig2(plt, pts: list[dict]) -> None:
    """Speed-up against miss rate, one point per genome and cache, with the ideal curve."""
    from matplotlib.lines import Line2D

    fig, axes = plt.subplots(1, 4, figsize=(W, 2.45))
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.3, top=0.82, wspace=0.45)
    for i, (ax, an) in enumerate(zip(axes, ORDER, strict=True)):
        g = [x for x in pts if x["an"] == an]
        d = A.med(x["D"] for x in g)
        r = A.med(x["R"] for x in g)
        hi = max(x["obs"] for x in g) * 1.4
        mm = [k / 1000 for k in range(0, 231)]
        ax.plot([m * 100 for m in mm], [d / (r + m * d) for m in mm], ls="--", lw=0.8,
                color=A.INK2, zorder=2)  # fmt: skip
        for x in g:
            if x["arm"] == "rerun":
                kw = dict(marker="^", s=12, color=A.COLOUR[an], lw=0)
            elif x["arm"].startswith("af001"):
                kw = dict(marker="o", s=11, facecolor="white", lw=0.8,
                          edgecolor=N10 if x["arm"].endswith("n10") else A.COLOUR[an])  # fmt: skip
            else:
                kw = dict(marker="s", s=9, lw=0,
                          color=N10 if x["arm"].endswith("n10") else A.COLOUR[an])  # fmt: skip
            ax.scatter(x["m"] * 100, x["obs"], zorder=3, alpha=0.9, **kw)
        ax.set_yscale("log")
        ax.set_ylim(1, hi)
        A.logticks(ax, 1, hi)
        ax.set_xlim(-1, 23)
        ax.set_xlabel("Misses, % of variants")
        A.style(ax)
        ax.set_facecolor("white")
        af = [
            x["obs"]
            for x in g
            if x["arm"] == ("af001_n10" if an == "fastvep" else "af001")
        ]
        ax.set_title(
            f"{NAME[an]}\n{d / 60:.0f} min direct; {fold(A.med(af))}", loc="left", fontsize=7,
        )  # fmt: skip
        letter(ax, "ABCD"[i], -0.36, 1.1)
    axes[0].set_ylabel("Speed-up D / C")
    handles = [
        Line2D([], [], marker="o", ls="", mfc="white", mec=A.INK2, ms=4,
               label="gnomAD AF ≥ 1% cache"),
        Line2D([], [], marker="s", ls="", color=A.INK2, ms=3.6, label="cohort cache (+6 genomes)"),
        Line2D([], [], marker="^", ls="", color=A.INK2, ms=4, label="rerun (all hits)"),
        Line2D([], [], marker="o", ls="", mfc="white", mec=N10, ms=4,
               label="fastVEP, misses at 1 kb"),
        Line2D([], [], ls="--", color=A.INK2, lw=0.8, label="ideal D / (R + m·D)"),
    ]  # fmt: skip
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False, handletextpad=0.3,
               columnspacing=1.2)  # fmt: skip
    save(fig, "fig2")
    plt.close(fig)


# ---------------------------------------------------------------- figure 3
def fig3(plt, srows: list[dict], scal: list[dict]) -> None:
    """(A) direct time and (B) speed-up against the number of sources; (C) speed-up vs cores."""
    from matplotlib.lines import Line2D

    fig, axes = plt.subplots(1, 3, figsize=(W, 2.5))
    fig.subplots_adjust(left=0.075, right=0.99, bottom=0.3, top=0.86, wspace=0.38)
    sc = A.SCENARIO_ORDER
    by = {(r["part"], r["an"], r["arm"]): r for r in srows}
    xs = range(len(sc))
    for an in ORDER:
        col = A.COLOUR[an]
        axes[0].plot(xs, [by[(s, an, "af001")]["D"] / 60 for s in sc], "-o", color=col, ms=3.5,
                     lw=1.2)  # fmt: skip
        axes[1].plot(xs, [by[(s, an, "af001")]["obs"] for s in sc], "-o", color=col, ms=3.5,
                     lw=1.2)  # fmt: skip
    n10 = [(i, by[(s, "fastvep", "af001_n10")]["obs"]) for i, s in enumerate(sc)
           if (s, "fastvep", "af001_n10") in by]  # fmt: skip
    axes[1].plot(
        [p[0] for p in n10], [p[1] for p in n10], "-o", color=N10, ms=3.5, lw=1.2
    )
    labels = ["vanilla\n0 sources", "light\n5 (3)", "full\n11 (8)"]
    for ax in axes[:2]:
        ax.set_xticks(list(xs), labels)
        ax.set_xlim(-0.3, 2.3)
        ax.set_yscale("log")
        A.style(ax)
        ax.set_facecolor("white")
    axes[0].set_ylim(1, 400)
    axes[0].set_yticks([1, 2, 5, 10, 20, 50, 100, 200], ["1", "2", "5", "10", "20", "50", "100",
                                                          "200"])  # fmt: skip
    axes[0].set_ylabel("Direct time per genome, min")
    axes[0].set_title("Direct annotation", loc="left")
    axes[1].set_ylim(1, 20)
    A.logticks(axes[1], 1, 20)
    axes[1].set_ylabel("Speed-up, AF ≥ 1% cache")
    axes[1].set_title("Gain with the AF ≥ 1% cache", loc="left")
    # (C) cores
    ax = axes[2]
    s0 = "KPGP-00128"
    for an in ORDER:
        for arm, col in (("af001", A.COLOUR[an]),) + ((("af001_n10", N10),) if an == "fastvep"
                                                       else ()):  # fmt: skip
            r = sorted(
                (x for x in scal if x["annotator"] == an and x["sample"] == s0
                 and x["mem_gb"] == "NA" and x["arm"] == arm and x["status"] == "ok"),
                key=lambda x: x["cores"],
            )  # fmt: skip
            ax.plot([x["cores"] for x in r], [x["speedup"] for x in r], "-o", color=col, ms=3,
                    lw=1.2)  # fmt: skip
    ax.set_xscale("log", base=2)
    ax.set_xticks([1, 2, 4, 8, 16], ["1", "2", "4", "8", "16"])
    ax.set_yscale("log")
    ax.set_ylim(1, 20)
    A.logticks(ax, 1, 20)
    ax.set_xlabel("Cores")
    ax.set_ylabel("Speed-up, AF ≥ 1% cache")
    ax.set_title("Cores (one genome)", loc="left")
    A.style(ax)
    ax.set_facecolor("white")
    for i, a in enumerate(axes):
        letter(a, "ABC"[i], -0.22, 1.05)
    handles = [Line2D([], [], color=A.COLOUR[an], marker="o", ms=3.5, lw=1.2, label=NAME[an])
               for an in ORDER]  # fmt: skip
    handles.append(Line2D([], [], color=N10, marker="o", ms=3.5, lw=1.2,
                          label="fastVEP, misses at 1 kb"))  # fmt: skip
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False)
    save(fig, "fig3")
    plt.close(fig)


# ---------------------------------------------------------------- figure 4
def fig4(plt, arows: list[dict], brows: list[dict]) -> None:
    """(A) speed-up for panel, exome and genome; (B) node-hours returned by your own cache."""
    from matplotlib.lines import Line2D

    fig = plt.figure(figsize=(W, 2.8))
    ax = fig.add_axes([0.09, 0.3, 0.26, 0.5])
    letter(ax, "A", -0.33, 1.08)
    by = {(r["part"], r["an"], r["arm"]): r for r in arows}
    ao = A.ASSAY_ORDER
    xs = range(len(ao))
    for an in ORDER:
        ax.plot(xs, [by[(a, an, "af001")]["obs"] for a in ao], "-o", color=A.COLOUR[an], ms=3.5,
                lw=1.2)  # fmt: skip
    ax.plot(xs, [by[(a, "fastvep", "af001_n10")]["obs"] for a in ao], "-o", color=N10, ms=3.5,
            lw=1.2)  # fmt: skip
    n = [by[(a, "fastvep", "rerun")]["n"] for a in ao]
    ax.set_xticks(list(xs), [f"panel\n{n[0]:,.0f}", f"exome\n{n[1] / 1e3:,.0f} k",
                             f"genome\n{n[2] / 1e6:.1f} M"])  # fmt: skip
    ax.axhline(1, color=A.INK2, lw=0.7)
    ax.set_yscale("log")
    ax.set_ylim(0.3, 20)
    A.logticks(ax, 0.3, 20)
    ax.set_xlim(-0.3, 2.3)
    ax.set_ylabel("Speed-up, AF ≥ 1% cache")
    ax.set_title("Input size (median variants)", loc="left")
    A.style(ax)
    ax.set_facecolor("white")
    # (B) small multiples: net node-hours over the genomes annotated, full scenario, AF >= 1%
    rows = {
        r["an"]: r for r in brows if r["scenario"] == "full" and r["arm"] == "af001"
    }
    rows["fastvep"] = next(r for r in brows if r["scenario"] == "full" and r["an"] == "fastvep"
                           and r["arm"] == "af001_n10")  # fmt: skip
    for i, an in enumerate(ORDER):
        r = rows[an]
        b = fig.add_axes([0.47 + i * 0.135, 0.3, 0.095, 0.5])
        if i == 0:
            letter(b, "B", -0.75, 1.08)
            b.set_ylabel("Node-hours returned")
        top = 20
        g = list(range(0, top + 1))
        net = [(k * r["saved"] - r["build_s"]) / 3600 for k in g]
        b.plot(g, net, color=A.COLOUR[an], lw=1.4, zorder=3)
        b.axhline(0, color=A.INK2, lw=0.7)
        b.scatter(
            [r["even"]], [0], s=14, color="white", edgecolor=A.INK, lw=0.9, zorder=4
        )
        b.set_xlim(0, top)
        b.set_xticks([0, 10, 20])
        b.set_xlabel("Genomes")
        b.set_title(NAME[an], loc="left", fontsize=7)
        b.text(
            0.04, 0.97, f"build {r['build_s'] / 3600:.1f} h\neven at {r['even']:.1f}",
            transform=b.transAxes, va="top", fontsize=5.8, color=A.INK,
        )  # fmt: skip
        A.style(b)
        b.set_facecolor("white")
        b.tick_params(axis="y", labelsize=6)
    fig.text(0.47, 0.92, "The cache for your own pipeline (11 sources, AF ≥ 1% sites)",
             fontsize=7.5)  # fmt: skip
    handles = [Line2D([], [], color=A.COLOUR[an], marker="o", ms=3.5, lw=1.2, label=NAME[an])
               for an in ORDER]  # fmt: skip
    handles.append(Line2D([], [], color=N10, marker="o", ms=3.5, lw=1.2,
                          label="fastVEP, misses at 1 kb"))  # fmt: skip
    handles.append(Line2D([], [], marker="o", ls="", mfc="white", mec=A.INK, ms=4,
                          label="break-even"))  # fmt: skip
    fig.legend(handles=handles, loc="lower center", ncol=6, frameon=False)
    save(fig, "fig4")
    plt.close(fig)


def main() -> None:
    """Load and check the data as analyze.py does, then draw the four figures."""
    u = A.units()
    pts = A.campaign_points(u, "full")
    srows = A.part_rows(u, [(s, s, "wgs") for s in A.SCENARIO_ORDER])
    arows = A.part_rows(u, [(a, "full", a) for a in A.ASSAY_ORDER])
    scal = A.scaling(u)
    brows = A.builds(u)
    plt = setup()
    fig1(plt, pts)
    fig2(plt, pts)
    fig3(plt, srows, scal)
    fig4(plt, arows, brows)


if __name__ == "__main__":
    main()
