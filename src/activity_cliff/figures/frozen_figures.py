"""Figures that depend on the frozen test partition.

Two panels, both drawn only from tables this repository can regenerate:

fig_ndse_matched.png
    Per-target cliff/non-cliff ratio against the label-free ratio at matched subset size,
    with the prospective arm overlaid, so the reader can see that the two arms sit on top
    of one another and that the advantage is not an artefact of the matched sizing.

fig_representations_frozen.png
    Paired cliff-RMSE differences against the reference representation on the test
    partition, with cluster-robust intervals.
"""
import argparse
import pathlib

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd


def ndse_figure(per_cell: pd.DataFrame, out: pathlib.Path) -> None:
    protocols = sorted(per_cell.protocol.unique())
    fig, axes = plt.subplots(1, len(protocols), figsize=(5.4 * len(protocols), 5.0))
    axes = [axes] if len(protocols) == 1 else list(axes)
    for ax, protocol in zip(axes, protocols):
        block = per_cell[per_cell.protocol == protocol].groupby("target", as_index=False).mean(
            numeric_only=True)
        ax.scatter(block.ratio_cliff, block.ratio_h_matched, s=42, alpha=0.85,
                   label="matched size (size from test labels)", zorder=3)
        ax.scatter(block.ratio_cliff, block.ratio_h_prospective_restricted, s=42, alpha=0.6,
                   marker="^", label="prospective size (label-free, restricted labels)", zorder=3)
        lo = float(min(block.ratio_cliff.min(), block.ratio_h_matched.min(),
                       block.ratio_h_prospective_restricted.min())) - 0.05
        hi = float(max(block.ratio_cliff.max(), block.ratio_h_matched.max(),
                       block.ratio_h_prospective_restricted.max())) + 0.05
        ax.plot([lo, hi], [lo, hi], "k--", lw=1, zorder=1,
                label="equal separation")
        ax.set_xlim(lo, hi)
        ax.set_ylim(lo, hi)
        ax.set_xlabel("cliff / non-cliff RMSE ratio")
        ax.set_ylabel("neighbourhood-dispersion ratio")
        ax.set_title(f"{protocol} protocol, {len(block)} targets")
        ax.grid(alpha=0.25, zorder=0)
        ax.legend(fontsize=8, loc="lower right")
    fig.suptitle("A label-free axis separates error further from parity than the cliff label")
    fig.tight_layout()
    fig.savefig(out / "fig_ndse_matched.png", dpi=200)
    plt.close(fig)


def representation_figure(paired: pd.DataFrame, out: pathlib.Path) -> None:
    block = paired[paired.family == "baselines"]
    protocols = sorted(block.protocol.unique())
    fig, axes = plt.subplots(1, len(protocols), figsize=(6.2 * len(protocols), 5.2),
                             sharey=True)
    axes = [axes] if len(protocols) == 1 else list(axes)
    for ax, protocol in zip(axes, protocols):
        rows = block[block.protocol == protocol].sort_values("mean_delta")
        y = range(len(rows))
        ax.errorbar(rows.mean_delta, y,
                    xerr=[rows.mean_delta - rows.cluster_ci_low,
                          rows.cluster_ci_high - rows.mean_delta],
                    fmt="o", capsize=3, lw=1.2)
        ax.axvline(0, color="k", lw=1, ls="--")
        ax.set_yticks(list(y))
        ax.set_yticklabels(rows.method, fontsize=8)
        ax.set_xlabel("paired cliff-RMSE difference vs RF[ecfp2_bin_2048]")
        ax.set_title(f"{protocol} protocol, test partition")
        ax.grid(axis="x", alpha=0.25)
    fig.suptitle("No representation beats the reference on the frozen test partition; "
                 "only a model change does")
    fig.tight_layout()
    fig.savefig(out / "fig_representations_frozen.png", dpi=200)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=pathlib.Path, required=True)
    parser.add_argument("--out", type=pathlib.Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    ndse_figure(pd.read_csv(args.tables / "table_ndse_per_cell.csv"), args.out)
    representation_figure(pd.read_csv(args.tables / "table_frozen_paired.csv"), args.out)
    print(f"wrote {args.out}/fig_ndse_matched.png and {args.out}/fig_representations_frozen.png")


if __name__ == "__main__":
    main()
