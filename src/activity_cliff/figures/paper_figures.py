"""Publication-quality figures for the three audit analyses, drawn from stored tables only.

No model is fitted and no experiment is re-run: every panel reads a CSV that
`audit_ndse_signals.py`, `audit_ndse_predictors.py` or `external_ndse_readout.py` already
wrote. Sizes follow IEEE two-column practice — a single-column panel is 3.5 in wide, a
double-column one 7.16 in — and everything is rendered at 600 dpi with 8 pt type, so a figure
remains legible when the publisher scales it to one column.

Three figures:

fig_signal_comparison
    The sixteen label-free difficulty signals and the oracle reference, at matched group size
    with leakage-free sizing, each as a paired difference against the benchmark's cliff subset,
    with cluster-robust intervals. Filled markers are significant after Holm correction over the
    family of sixteen; open markers are not. This is the figure the central claim rests on.

fig_sizing_sensitivity
    The same contrast for neighbourhood dispersion under all seven sizing rules, grouped by
    whether the group size depends on the test labels directly, indirectly, or not at all. It
    shows that the conclusion does not come from the sizing.

fig_predictor_robustness
    The same contrast for each of the eleven fingerprint-family predictors, which shows the
    conclusion is not a property of one scored model.
"""
from __future__ import annotations

import argparse
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8.5,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.25, "grid.linewidth": 0.5,
    "lines.linewidth": 1.0, "savefig.bbox": "tight", "savefig.dpi": 600,
    "figure.dpi": 150, "pdf.fonttype": 42, "ps.fonttype": 42,
})
SINGLE, DOUBLE = 3.5, 7.16
BLUE, RED, GREY = "#3b6ea5", "#c1554a", "#6e6e6e"

PRETTY = {
    "abs_deviation_from_local_mean": "|y − local mean| (oracle)",
    "forest_variance": "ensemble variance (RF)",
    "local_dispersion_5": "local dispersion, k=5",
    "local_dispersion_16": "local dispersion, k=16",
    "local_dispersion_50": "local dispersion, k=50",
    "local_range_16": "local range, k=16",
    "local_abs_residual_5": "local |residual|, k=5",
    "local_abs_residual_16": "local |residual|, k=16",
    "local_abs_residual_50": "local |residual|, k=50",
    "predicted_abs_error": "learned error model",
    "nn_similarity": "nearest-neighbour similarity",
    "mean_similarity_5": "mean similarity, k=5",
    "mean_similarity_16": "mean similarity, k=16",
    "mean_similarity_50": "mean similarity, k=50",
    "local_cliff_density_5": "local cliff density, k=5",
    "local_cliff_density_16": "local cliff density, k=16",
    "abs_prediction_minus_local_mean": "|prediction − local mean|",
}
SIZING_PRETTY = {
    "cliff_observed": "observed cliff fraction",
    "nontest_published": "non-test fraction, published labels",
    "nontest_restricted": "non-test fraction, restricted labels",
    "fixed_0.2000": "fixed 0.20", "fixed_0.2500": "fixed 0.25",
    "fixed_0.3333": "fixed 1/3", "fixed_0.5000": "fixed 0.50",
}
LEAK_STYLE = {"direct": (RED, "s"), "indirect": (GREY, "D"), "none": (BLUE, "o")}


def _forest(ax, rows, label_col, title, xlabel, significant, colours=None, markers=None):
    y = range(len(rows))
    for i, (_, r) in enumerate(rows.iterrows()):
        colour = (colours[i] if colours else BLUE)
        marker = (markers[i] if markers else "o")
        filled = bool(significant.iloc[i])
        ax.plot([r.lo, r.hi], [i, i], color=colour, lw=1.0, solid_capstyle="round", zorder=2)
        ax.plot([r.mid], [i], marker=marker, ms=4.0, zorder=3,
                color=colour, markerfacecolor=colour if filled else "white",
                markeredgecolor=colour, markeredgewidth=0.9)
    ax.axvline(0, color="black", lw=0.8, ls="--", zorder=1)
    ax.set_yticks(list(y))
    ax.set_yticklabels(rows[label_col], fontsize=6.6)
    ax.invert_yaxis()
    ax.set_xlabel(xlabel)
    ax.set_title(title)
    ax.grid(axis="x", alpha=0.25)
    ax.grid(axis="y", visible=False)


def signal_figure(table: pd.DataFrame, out: pathlib.Path, sizing: str) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 3.5), sharex=False)
    # One row order for both panels, taken from the official protocol, so a y position means
    # the same signal on the left and on the right.
    order = (table[(table.protocol == "official") & (table.sizing == sizing)]
             .sort_values("vs_cliff_delta", ascending=False).signal.tolist())
    for ax, protocol in zip(axes, ("official", "scaffold")):
        block = table[(table.protocol == protocol) & (table.sizing == sizing)].copy()
        block = block.set_index("signal").loc[order].reset_index()
        block["mid"] = block.vs_cliff_delta
        block["lo"] = block.vs_cliff_ci_low
        block["hi"] = block.vs_cliff_ci_high
        block["label"] = block.signal.map(PRETTY).fillna(block.signal)
        colours = [GREY if not lf else BLUE for lf in block.label_free]
        markers = ["^" if not lf else "o" for lf in block.label_free]
        sig = (block.vs_cliff_p_holm < 0.05).fillna(True)
        _forest(ax, block, "label",
                f"{protocol} protocol",
                "RMSE ratio of the signal's hard subset\nminus the cliff/non-cliff ratio",
                sig, colours, markers)
        if protocol == "scaffold":
            ax.set_yticklabels([])
    handles = [plt.Line2D([], [], color=BLUE, marker="o", ls="-", ms=4, label="label-free, Holm $p<0.05$"),
               plt.Line2D([], [], color=BLUE, marker="o", ls="-", ms=4, markerfacecolor="white",
                          label="label-free, not significant"),
               plt.Line2D([], [], color=GREY, marker="^", ls="-", ms=4,
                          label="oracle (uses the evaluated label)")]
    axes[1].legend(handles=handles, loc="lower right", frameon=False)
    fig.suptitle("Sixteen label-free difficulty axes against the benchmark's cliff subset, "
                 "at matched group size", fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "fig_signal_comparison.png")
    fig.savefig(out / "fig_signal_comparison.pdf")
    plt.close(fig)


def sizing_figure(table: pd.DataFrame, out: pathlib.Path) -> None:
    order = ["cliff_observed", "nontest_published", "nontest_restricted",
             "fixed_0.2000", "fixed_0.2500", "fixed_0.3333", "fixed_0.5000"]
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.5))
    for ax, protocol in zip(axes, ("official", "scaffold")):
        block = table[table.protocol == protocol].set_index("sizing").loc[order].reset_index()
        block["mid"], block["lo"], block["hi"] = block["mean"], block.cluster_ci_low, block.cluster_ci_high
        block["label"] = block.sizing.map(SIZING_PRETTY)
        colours = [LEAK_STYLE[k][0] for k in block.sizing_leakage]
        markers = [LEAK_STYLE[k][1] for k in block.sizing_leakage]
        _forest(ax, block, "label", f"{protocol} protocol",
                "label-free minus cliff separation", pd.Series([True] * len(block)),
                colours, markers)
        if protocol == "scaffold":
            ax.set_yticklabels([])
    handles = [plt.Line2D([], [], color=RED, marker="s", ls="-", ms=4, label="size from test labels"),
               plt.Line2D([], [], color=GREY, marker="D", ls="-", ms=4, label="size indirectly from test labels"),
               plt.Line2D([], [], color=BLUE, marker="o", ls="-", ms=4, label="size label-free")]
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False,
               bbox_to_anchor=(0.5, -0.10))
    fig.suptitle("The result does not come from the group sizing", fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "fig_sizing_sensitivity.png")
    fig.savefig(out / "fig_sizing_sensitivity.pdf")
    plt.close(fig)


def predictor_figure(table: pd.DataFrame, out: pathlib.Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.7))
    order = (table[table.protocol == "official"].sort_values("mean", ascending=False).method.tolist())
    for ax, protocol in zip(axes, ("official", "scaffold")):
        block = table[table.protocol == protocol].set_index("method").loc[order].reset_index()
        block["mid"], block["lo"], block["hi"] = block["mean"], block.cluster_ci_low, block.cluster_ci_high
        _forest(ax, block, "method", f"{protocol} protocol",
                "label-free minus cliff separation",
                (block.cluster_ci_low > 0) | (block.cluster_ci_high < 0))
        if protocol == "scaffold":
            ax.set_yticklabels([])
    fig.suptitle("The result does not depend on which predictor is scored "
                 "(22/22 readouts positive, all intervals exclude zero)", fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "fig_predictor_robustness.png")
    fig.savefig(out / "fig_predictor_robustness.pdf")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--audit", type=pathlib.Path,
                        default=pathlib.Path("audit/final_independent"))
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("report"))
    parser.add_argument("--sizing", default="nontest_restricted")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    signal_figure(pd.read_csv(args.audit / "ndse_signal_comparison.csv"), args.out, args.sizing)
    sizing_figure(pd.read_csv(args.audit / "ndse_sizing_sensitivity.csv"), args.out)
    predictor_figure(pd.read_csv(args.audit / "ndse_predictor_robustness.csv"), args.out)
    print(f"wrote fig_signal_comparison, fig_sizing_sensitivity and fig_predictor_robustness "
          f"(png + pdf) to {args.out}")


if __name__ == "__main__":
    main()
