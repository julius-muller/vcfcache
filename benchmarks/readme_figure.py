"""Draw the README figure: annotation time per sample without and with vcfcache.

Reads benchmarks/results/assays_table.tsv (medians of the 40-genome campaign, full scenario) and
writes a light and a dark PNG (transparent background, for GitHub's <picture>). The values are the
public gnomAD AF >= 1% cache; fastVEP with the miss step its recipe advises (1 kb sources for exomes
and genomes, 65 kb for panels).

Usage: python3 benchmarks/readme_figure.py (matplotlib needed): writes
docs/vcfcache_speedup.png and docs/vcfcache_speedup_dark.png.
"""

import csv
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

HERE = Path(__file__).resolve().parent
TABLE = HERE / "results" / "assays_table.tsv"

ASSAYS = [
    ("panel", "Gene panel", "270 variants"),
    ("wes", "Exome", "82 k variants"),
    ("wgs", "Genome", "4.8 M variants"),
]
ANNOTATORS = [
    ("Ensembl VEP 116.3", "Ensembl VEP"),
    ("SnpEff 5.4c", "SnpEff"),
    ("vep-rs 0.5.0", "vep-rs"),
    ("fastVEP 0.5.0", "fastVEP"),
]
FOOT = (
    "Medians of 40 genomes (20 KPGP, 20 SGDP), also cut to the ACMG SF v3.3 genes and the Twist "
    "core exome. 11 annotation sources (SnpEff 8),\npublic gnomAD AF ≥ 1% cache, one 16-core "
    "node; fastVEP with 1 kb sources for the misses of exomes and genomes. "
    "Output identical to direct annotation."
)

MODES = {  # dataviz reference palette: series 1 blue, neutral grey for the direct run
    "light": {
        "ink": "#191919",
        "ink2": "#666666",
        "direct": "#8c8c8c",
        "cached": "#257de0",
    },
    "dark": {
        "ink": "#efefef",
        "ink2": "#9c9c9c",
        "direct": "#7a7a7a",
        "cached": "#338ced",
    },
}


def load():
    """Return {(assay, annotator): (direct_s, cached_s, speedup)} for the README's arms."""
    out = {}
    with open(TABLE) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["cache"] != "gnomAD AF>=1%":
                continue
            if r["annotator"].startswith("fastVEP") and r["miss_width"] != (
                "65 kb" if r["assay"] == "panel" else "1 kb"
            ):
                continue
            out[r["assay"], r["annotator"]] = (
                float(r["direct_s"]),
                float(r["cached_s"]),
                float(r["speedup"]),
            )
    assert len(out) == 12, sorted(out)
    return out


def dur(s):
    """Format seconds as s, min or h with two significant digits."""
    if s < 90:
        return f"{s:.2g} s"
    if s < 90 * 60:
        m = s / 60
        return f"{m:.2g} min" if m < 10 else f"{m:.0f} min"
    h = s / 3600
    return f"{h:.2g} h" if h < 10 else f"{h:.0f} h"


def fold(x):
    """Format a speed-up, e.g. 12x or 2.3x (half up, as in the tables: 6.85 -> 6.9x)."""
    d = Decimal(str(x))
    q = Decimal("1") if d >= 10 else Decimal("0.1")
    return f"{d.quantize(q, rounding=ROUND_HALF_UP).normalize():f}x"


def frame(mode, title, h=5.0):
    """Return a figure with title and footnote in the given colour mode."""
    c = MODES[mode]
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 11,
            "text.color": c["ink"],
            "axes.labelcolor": c["ink"],
        }
    )
    fig = plt.figure(figsize=(11, h))
    fig.text(0.012, 0.965, title, fontsize=15, fontweight="bold", va="top")
    fig.text(
        0.012, 0.02, FOOT, fontsize=8.6, color=c["ink2"], va="bottom", linespacing=1.4
    )
    return fig, c


def bars(d, mode):
    """Draw direct and cached time per annotator for panel, exome and genome."""
    fig, c = frame(mode, "Annotation time per sample, without and with vcfcache")
    axes = fig.subplots(
        1,
        3,
        gridspec_kw={
            "wspace": 0.08,
            "left": 0.115,
            "right": 0.99,
            "top": 0.78,
            "bottom": 0.14,
        },
    )
    for j, (ax, (a, name, n)) in enumerate(zip(axes, ASSAYS, strict=True)):
        top = max(d[a, an][0] for an, _ in ANNOTATORS)
        for i, (an, _) in enumerate(ANNOTATORS):
            D, C, S = d[a, an]
            y = len(ANNOTATORS) - 1 - i
            ax.barh(y + 0.19, D, height=0.34, color=c["direct"])
            ax.barh(y - 0.19, C, height=0.34, color=c["cached"])
            ax.text(
                D + top * 0.02,
                y + 0.19,
                dur(D),
                va="center",
                fontsize=10,
                color=c["ink2"],
            )
            ax.text(
                C + top * 0.02,
                y - 0.19,
                dur(C),
                va="center",
                fontsize=10,
                color=c["ink"],
            )
            ax.text(
                top * 1.62,
                y,
                fold(S),
                va="center",
                ha="right",
                fontsize=14,
                fontweight="bold",
                color=c["ink"],
            )
        ax.set_xlim(0, top * 1.62)
        ax.set_ylim(-0.6, len(ANNOTATORS) - 0.4)
        ax.set_title(f"{name}\n", fontsize=13, fontweight="bold", loc="left")
        ax.text(0, 1.035, n, transform=ax.transAxes, fontsize=9.5, color=c["ink2"])
        ax.text(
            1,
            1.035,
            "speed-up",
            transform=ax.transAxes,
            ha="right",
            fontsize=9.5,
            color=c["ink2"],
        )
        ax.set_yticks(range(len(ANNOTATORS)))
        ax.set_yticklabels(
            [lab for _, lab in ANNOTATORS][::-1] if j == 0 else [], fontsize=12
        )
        ax.tick_params(length=0, colors=c["ink"])
        ax.set_xticks([])
        for s in ax.spines.values():
            s.set_visible(False)
        ax.axvline(0, color=c["ink2"], lw=0.8)
        ax.patch.set_alpha(0)
    fig.legend(
        handles=[
            Patch(color=c["direct"], label="direct annotation"),
            Patch(color=c["cached"], label="with vcfcache"),
        ],
        loc="upper right",
        bbox_to_anchor=(0.995, 0.985),
        ncol=2,
        frameon=False,
        fontsize=11,
        handlelength=1.4,
        columnspacing=1.6,
    )
    return fig


def main():
    """Write the light and dark figure to docs/."""
    d = load()
    for mode in MODES:
        fig = bars(d, mode)
        f = (
            HERE.parent
            / "docs"
            / f"vcfcache_speedup{'_dark' if mode == 'dark' else ''}.png"
        )
        f.parent.mkdir(exist_ok=True)
        fig.savefig(f, dpi=200, transparent=True, metadata={"Software": None})
        plt.close(fig)
        print(f)


if __name__ == "__main__":
    main()
