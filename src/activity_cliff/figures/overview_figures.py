"""Overview figures: the experimental pipeline, and the theory against the measured ratio.

    fig_pipeline.{pdf,png}    the experimental design, from benchmark to the three analyses
    fig_theory_fit.{pdf,png}  predicted against observed cliff/non-cliff ratio, per target

Both are sized for a two-column layout at 8 pt, so labels stay legible at column width.

    python -m activity_cliff.figures.overview_figures --results results --out figures
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from scipy.stats import pearsonr

SINGLE, DOUBLE = 3.5, 7.16
INK, BLUE, GREY, LIGHT = "#1a1a1a", "#2b6ca3", "#8a8a8a", "#eef3f8"

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "Nimbus Roman", "DejaVu Serif"],
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.6, "lines.linewidth": 0.9,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.01,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})


def _box(ax, x, y, w, h, text, fill=LIGHT, edge=BLUE, size=7.0):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.008,rounding_size=0.02",
                                linewidth=0.7, edgecolor=edge, facecolor=fill, zorder=2))
    head, *rest = text.split("\n")
    ax.text(x + w / 2, y + h - 0.052, head, ha="center", va="top", zorder=3,
            fontsize=size, fontweight="bold", color=INK)
    if rest:
        ax.text(x + w / 2, y + h - 0.124, "\n".join(rest), ha="center", va="top", zorder=3,
                fontsize=size - 0.3, color=INK, linespacing=1.35)


def _arrow(ax, start, end):
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=7,
                                 linewidth=0.7, color=GREY, zorder=1))


def pipeline(out: Path) -> None:
    fig, ax = plt.subplots(figsize=(DOUBLE, 2.42))
    ax.set_xlim(0, 1), ax.set_ylim(0, 1), ax.axis("off")

    _box(ax, 0.005, 0.60, 0.153, 0.345,
         "Benchmark\n30 targets\n48 714 molecules\n23 $K_i$, 7 $EC_{50}$")
    _box(ax, 0.185, 0.60, 0.182, 0.345,
         "Internal partitions\nfit 70%  validation 15%\ncalibration 15%\nof the training split")
    _box(ax, 0.394, 0.60, 0.182, 0.345,
         "Held-out evaluation\n3 families × 30 targets\n× 2 protocols × 3 seeds\n= 540 cells")
    _box(ax, 0.603, 0.60, 0.173, 0.345,
         "Stored per molecule\nprediction, error\ncliff label\n21 difficulty signals")
    _box(ax, 0.803, 0.60, 0.192, 0.345,
         "Inference\nseeds averaged per target\ncluster bootstrap, 12 clusters\nHolm correction")

    for x0, x1 in ((0.158, 0.185), (0.367, 0.394), (0.576, 0.603), (0.776, 0.803)):
        _arrow(ax, (x0, 0.772), (x1, 0.772))

    ax.annotate("", xy=(0.6895, 0.44), xytext=(0.6895, 0.60),
                arrowprops=dict(arrowstyle="-", linewidth=0.7, color=GREY))
    ax.plot([0.17, 0.845], [0.44, 0.44], color=GREY, linewidth=0.7, zorder=1)
    for x in (0.17, 0.5075, 0.845):
        _arrow(ax, (x, 0.44), (x, 0.355))

    _box(ax, 0.013, 0.015, 0.315, 0.335,
         "A.  Sensitivity of the ratio\nScore 22 predictor configurations\non the same molecules; read the\n"
         "cliff/non-cliff RMSE ratio of each.", fill="#ffffff")
    _box(ax, 0.350, 0.015, 0.315, 0.335,
         "B.  Effect of conditioning\nClosed form for a landscape with no\ndiscontinuity, calibrated on the cliff\n"
         "fraction and the observed error.", fill="#ffffff")
    _box(ax, 0.687, 0.015, 0.308, 0.335,
         "C.  Stratification at matched size\nGive 16 label-free signals the same\nsubset size and the same predictions;\n"
         "compare against the cliff subset.", fill="#ffffff")

    fig.savefig(out / "fig_pipeline.pdf")
    fig.savefig(out / "fig_pipeline.png", dpi=600)
    plt.close(fig)
    print("wrote fig_pipeline")


def theory_fit(results: Path, out: Path) -> None:
    frame = pd.read_csv(results / "descriptive" / "dev_degree_null.csv")
    per_target = frame.groupby("target")[["ratio_predicted", "ratio_observed"]].mean()
    x = per_target.ratio_observed.to_numpy()
    y = per_target.ratio_predicted.to_numpy()
    r, _ = pearsonr(y, x)

    fig, ax = plt.subplots(figsize=(SINGLE, 2.62))
    # One target sits far from the rest; fixing the axes on the bulk keeps the other 29
    # readable, and the outlier is reported in the annotation rather than dropped.
    lim = [0.86, 1.60]
    inside = (x >= lim[0]) & (x <= lim[1]) & (y >= lim[0]) & (y <= lim[1])
    ax.plot(lim, lim, ls="--", lw=0.7, color=GREY, zorder=1, label="equality")
    ax.scatter(x[inside], y[inside], s=16, facecolor=BLUE, edgecolor="white", linewidth=0.4,
               zorder=3, label=f"target ($n$ = {len(x)})")
    ax.axhline(1.0, lw=0.6, color="#c0c0c0", zorder=0)
    ax.axvline(1.0, lw=0.6, color="#c0c0c0", zorder=0)
    ax.set_xlim(lim), ax.set_ylim(lim)
    ax.set_xlabel("observed cliff / non-cliff ratio")
    ax.set_ylabel("ratio predicted with no discontinuity")
    ax.set_title("A landscape with no discontinuity\nreproduces the observed ratio", pad=5)
    note = f"$r$ = {r:+.3f},  mean {y.mean():.3f} vs {x.mean():.3f}"
    if (~inside).any():
        ox, oy = x[~inside][0], y[~inside][0]
        note += f"\n{(~inside).sum()} target off scale ({ox:.2f}, {oy:.2f})"
    ax.text(0.035, 0.965, note, transform=ax.transAxes, va="top", ha="left",
            fontsize=6.6, color=INK, linespacing=1.3)
    ax.legend(frameon=False, loc="lower right", handletextpad=0.4, borderpad=0.2)

    fig.savefig(out / "fig_theory_fit.pdf")
    fig.savefig(out / "fig_theory_fit.png", dpi=600)
    plt.close(fig)
    print(f"wrote fig_theory_fit (r = {r:+.4f}, predicted {y.mean():.4f}, observed {x.mean():.4f})")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path("results"))
    parser.add_argument("--out", type=Path, default=Path("figures"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    pipeline(args.out)
    theory_fit(args.results, args.out)


if __name__ == "__main__":
    main()
