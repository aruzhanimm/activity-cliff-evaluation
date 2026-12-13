"""The cliff/non-cliff error frontier: is a cliff-RMSE gain a capability or a choice?

Pre-registered in PROTOCOL_FRONTIER.md before any quantity here was computed. The
analysis refits nothing: it is a weighted sum of two prediction columns that the frozen
evaluation already stored.

Given a fitted model f and the similarity-weighted mean mu of the k nearest fitting
labels, the deviation-amplified predictor is

    y_lambda = f + lambda (f - mu),

so on an evaluated set S, with residual r = y - f and deviation d = f - mu,

    MSE_S(lambda) = MSE_S(0) - 2 lambda C_S + lambda^2 V_S,
    C_S = mean_S[r d],  V_S = mean_S[d^2],  lambda*_S = C_S / V_S.

If f were the conditional expectation under its representation, r would be orthogonal to
every function of that representation, hence C = 0 and lambda* = 0. The cliff subset is
selected using y, which breaks the orthogonality inside the subset. The pre-registered
prediction is therefore C_cliff > 0 >= C_noncliff: the two subsets want opposite
amplification, and the attainable pairs (RMSE_cliff, RMSE_noncliff) form a frontier.
"""
from __future__ import annotations

import argparse
import glob
import json
import pathlib

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from activity_cliff.cluster_statistics import build_clusters, cluster_bootstrap

plt.rcParams.update({"figure.dpi": 160, "savefig.dpi": 300, "font.size": 9,
                     "axes.grid": True, "grid.alpha": 0.25, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.bbox": "tight"})
PALETTE = ["#3b6ea5", "#c1554a", "#4f8a5b", "#8a6fa8", "#b8873a", "#5f8ca8", "#8c8c8c"]
LAMBDAS = np.round(np.arange(-1.0, 1.51, 0.1), 2)


def rmse(y, p):
    return float(np.sqrt(np.mean((y - p) ** 2))) if len(y) else np.nan


def load_cells(pattern: str, base: str, local: str) -> pd.DataFrame:
    """One row per (target, protocol, seed, molecule) with truth, base, local mean."""
    rows = []
    for path in sorted(glob.glob(pattern)):
        frame = pd.read_csv(path, usecols=["target", "seed", "protocol", "method", "interval",
                                           "smiles", "truth", "pred", "cliff"])
        frame = frame[frame.interval == "constant"]
        wide = frame.pivot_table(index=["target", "seed", "protocol", "smiles", "truth", "cliff"],
                                 columns="method", values="pred").reset_index()
        if base not in wide or local not in wide:
            continue
        wide = wide.rename(columns={base: "f", local: "mu"})
        rows.append(wide[["target", "seed", "protocol", "smiles", "truth", "cliff", "f", "mu"]])
    if not rows:
        raise SystemExit(f"no prediction files matched {pattern}")
    return pd.concat(rows, ignore_index=True)


def per_cell_statistics(frame: pd.DataFrame) -> pd.DataFrame:
    """C, V and lambda* on each subset, per (target, protocol, seed)."""
    rows = []
    for (target, protocol, seed), block in frame.groupby(["target", "protocol", "seed"]):
        y = block.truth.to_numpy(float)
        f = block.f.to_numpy(float)
        mu = block.mu.to_numpy(float)
        cliff = block.cliff.to_numpy(bool)
        r, d = y - f, f - mu
        entry = {"target": target, "protocol": protocol, "seed": seed,
                 "n": len(block), "n_cliff": int(cliff.sum()), "cliff_fraction": float(cliff.mean())}
        for name, mask in (("all", np.ones(len(block), bool)), ("cliff", cliff), ("noncliff", ~cliff)):
            if mask.sum() < 5:
                continue
            c = float(np.mean(r[mask] * d[mask]))
            v = float(np.mean(d[mask] ** 2))
            entry[f"C_{name}"] = c
            entry[f"V_{name}"] = v
            entry[f"lambda_star_{name}"] = c / v if v > 0 else np.nan
            entry[f"rmse_{name}"] = rmse(y[mask], f[mask])
            # Error attainable at that subset's own optimum, for context.
            entry[f"rmse_{name}_at_opt"] = float(np.sqrt(max(np.mean((r[mask]) ** 2) - c * c / v, 0))) if v > 0 else np.nan
        rows.append(entry)
    return pd.DataFrame(rows)


def trace_frontier(frame: pd.DataFrame) -> pd.DataFrame:
    """Macro cliff / non-cliff / overall RMSE along the lambda grid, per cell."""
    rows = []
    for (target, protocol, seed), block in frame.groupby(["target", "protocol", "seed"]):
        y = block.truth.to_numpy(float)
        f = block.f.to_numpy(float)
        mu = block.mu.to_numpy(float)
        cliff = block.cliff.to_numpy(bool)
        if cliff.sum() < 5 or (~cliff).sum() < 5:
            continue
        for lam in LAMBDAS:
            pred = f + lam * (f - mu)
            rows.append({"target": target, "protocol": protocol, "seed": seed, "lambda": lam,
                         "rmse_all": rmse(y, pred), "rmse_cliff": rmse(y[cliff], pred[cliff]),
                         "rmse_noncliff": rmse(y[~cliff], pred[~cliff])})
    return pd.DataFrame(rows)


def no_free_lunch(frame: pd.DataFrame) -> pd.DataFrame:
    """Per cell, does any positive lambda improve both subsets at once?"""
    rows = []
    for (target, protocol, seed), block in frame.groupby(["target", "protocol", "seed"]):
        y = block.truth.to_numpy(float)
        f = block.f.to_numpy(float)
        mu = block.mu.to_numpy(float)
        cliff = block.cliff.to_numpy(bool)
        if cliff.sum() < 5 or (~cliff).sum() < 5:
            continue
        base_c, base_n = rmse(y[cliff], f[cliff]), rmse(y[~cliff], f[~cliff])
        both = False
        for lam in LAMBDAS[LAMBDAS > 0]:
            pred = f + lam * (f - mu)
            if rmse(y[cliff], pred[cliff]) < base_c and rmse(y[~cliff], pred[~cliff]) < base_n:
                both = True
                break
        rows.append({"target": target, "protocol": protocol, "seed": seed,
                     "any_lambda_improves_both": both})
    return pd.DataFrame(rows)


def published_positions(out: pathlib.Path) -> pd.DataFrame:
    """Dominance analysis of published methods against their own matched baseline.

    Comparisons are taken *within* each paper, where the protocol is identical, so the
    confound of differing fitting-set sizes does not enter. Each pair is classified as
    dominating (better on both subsets), dominated, or a trade along the frontier.
    """
    rows = []
    acanet = pathlib.Path("analysis/acanet_per_target.csv")
    graph = pathlib.Path("analysis/graphcliff_per_target.csv")
    # Published macro values, from the papers' own tables.
    published = [
        ("ACANet paper", "ACANet", 0.646, 0.711, "SVM-ECFP", 0.671, 0.742),
        ("GraphCliff paper", "GraphCliff", 0.665, 0.757, "SVM-ECFP", 0.671, 0.751),
    ]
    for source, method, rmse_m, cliff_m, baseline, rmse_b, cliff_b in published:
        # Non-cliff reconstructed from the paper's own macro pair is not admissible
        # (see RESEARCH_HISTORY H6); use the per-target files where available.
        rows.append({"source": source, "method": method, "baseline": baseline,
                     "published_rmse": rmse_m, "published_cliff": cliff_m,
                     "baseline_rmse": rmse_b, "baseline_cliff": cliff_b,
                     "delta_cliff": cliff_m - cliff_b, "delta_overall": rmse_m - rmse_b})
    table = pd.DataFrame(rows)
    table["classification"] = np.where(
        (table.delta_cliff < 0) & (table.delta_overall < 0), "dominates baseline",
        np.where((table.delta_cliff > 0) & (table.delta_overall > 0), "dominated by baseline",
                 "trades along a frontier"))
    table.to_csv(out / "table_published_dominance.csv", index=False)
    return table


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions",
                        default="results_frozen_20261213/fingerprint/*/*/*/predictions.csv",
                        help="Glob over the per-cell prediction tables of the fingerprint family.")
    parser.add_argument("--base", default="Global-selected")
    parser.add_argument("--local", default="KNN")
    parser.add_argument("--protocol", default="official")
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("report"))
    parser.add_argument("--expect-cells", type=int, default=0,
                        help="Fail unless this many prediction files are present.")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 240)

    files = sorted(glob.glob(args.predictions))
    if args.expect_cells and len(files) != args.expect_cells:
        raise SystemExit(f"expected {args.expect_cells} prediction files, found {len(files)}")
    print(f"prediction files: {len(files)}")
    frame = load_cells(args.predictions, args.base, args.local)
    frame = frame[frame.protocol == args.protocol]
    targets = sorted(frame.target.unique())
    clusters = build_clusters(pathlib.Path("audit/cross_target_overlap.csv"), targets)
    print(f"targets {len(targets)}  seeds {sorted(frame.seed.unique())}  molecules {len(frame)}")

    def summarise(series_by_target: pd.Series) -> dict:
        return cluster_bootstrap(series_by_target,
                                 pd.Series(series_by_target.index.map(clusters),
                                           index=series_by_target.index))

    # ---------------- P1: opposite optimal amplification ----------------
    stats = per_cell_statistics(frame)
    stats.to_csv(args.out / f"table_frontier_statistics_{args.protocol}.csv", index=False)
    per_target = stats.groupby("target").mean(numeric_only=True)
    print("\n=== P1: optimal amplification per subset (lambda* = C/V) ===")
    for name in ("all", "cliff", "noncliff"):
        column = f"lambda_star_{name}"
        if column not in per_target:
            continue
        s = summarise(per_target[column].dropna())
        print(f"  {name:9s} lambda* = {s['mean']:+.4f}  cluster CI "
              f"[{s.get('cluster_ci_low', float('nan')):+.4f}, {s.get('cluster_ci_high', float('nan')):+.4f}]"
              f"   C = {per_target[f'C_{name}'].mean():+.5f}  V = {per_target[f'V_{name}'].mean():.5f}")
    cliff_pos = summarise(per_target.lambda_star_cliff.dropna())
    non_pos = summarise(per_target.lambda_star_noncliff.dropna())
    p1 = (cliff_pos.get("cluster_ci_low", -1) > 0) and (non_pos.get("cluster_ci_high", 1) <= 0)
    print(f"  P1 {'CONFIRMED' if p1 else 'NOT confirmed'}: cliff interval above zero "
          f"and non-cliff interval at or below zero")

    # ---------------- P2: the frontier ----------------
    curve = trace_frontier(frame)
    curve.to_csv(args.out / f"table_frontier_curve_{args.protocol}.csv", index=False)
    macro = curve.groupby("lambda").mean(numeric_only=True)
    base = macro.loc[0.0]
    print("\n=== P2: the frontier (macro over targets, official split) ===")
    print(f"{'lambda':>7s} {'cliff RMSE':>11s} {'non-cliff':>11s} {'overall':>9s} "
          f"{'d cliff':>9s} {'d non-cliff':>12s}")
    for lam in [-0.4, -0.2, 0.0, 0.1, 0.2, 0.3, 0.5, 0.8, 1.0]:
        if lam not in macro.index:
            continue
        row = macro.loc[lam]
        print(f"{lam:+7.1f} {row.rmse_cliff:11.4f} {row.rmse_noncliff:11.4f} {row.rmse_all:9.4f} "
              f"{row.rmse_cliff-base.rmse_cliff:+9.4f} {row.rmse_noncliff-base.rmse_noncliff:+12.4f}")
    positive = macro.loc[macro.index >= 0]
    mono_cliff = bool((positive.rmse_cliff.diff().dropna() < 0).all())
    mono_non = bool((positive.rmse_noncliff.diff().dropna() > 0).all())
    print(f"  P2 {'CONFIRMED' if mono_cliff and mono_non else 'NOT confirmed'}: "
          f"cliff monotonically down {mono_cliff}, non-cliff monotonically up {mono_non}")

    # exchange rate near the base point
    step = macro.loc[0.1]
    rate = (step.rmse_noncliff - base.rmse_noncliff) / max(base.rmse_cliff - step.rmse_cliff, 1e-12)
    print(f"  exchange rate near lambda = 0: {rate:.2f} log units of non-cliff error "
          f"per log unit of cliff error bought")

    # ---------------- P3: no free lunch ----------------
    lunch = no_free_lunch(frame)
    lunch.to_csv(args.out / f"table_frontier_no_free_lunch_{args.protocol}.csv", index=False)
    by_target = lunch.groupby("target").any_lambda_improves_both.mean()
    n_none = int((by_target == 0).sum())
    print(f"\n=== P3: targets where NO positive lambda improves both subsets: "
          f"{n_none}/{len(by_target)} ===")
    print(f"  P3 {'CONFIRMED' if n_none >= 24 else 'NOT confirmed'} (threshold 24/30)")

    # ---------------- P4: published methods ----------------
    published = published_positions(args.out)
    print("\n=== P4: published methods against their own matched baseline ===")
    print(published[["source", "method", "baseline", "delta_overall", "delta_cliff",
                     "classification"]].to_string(index=False))
    print(f"\n  frontier exchange rate for comparison: {rate:.2f}")

    # ---------------- figure ----------------
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.8))
    axes[0].plot(macro.rmse_cliff, macro.rmse_noncliff, "-", color=PALETTE[0], lw=1.6)
    pos = macro.loc[macro.index >= 0]
    axes[0].plot(pos.rmse_cliff, pos.rmse_noncliff, "-", color=PALETTE[1], lw=2.4,
                 label="amplification, lambda > 0")
    axes[0].scatter([base.rmse_cliff], [base.rmse_noncliff], s=55, zorder=5,
                    color="black", label="base model, lambda = 0")
    for lam in (-0.4, 0.3, 0.8):
        if lam in macro.index:
            r = macro.loc[lam]
            axes[0].annotate(f"{lam:+.1f}", (r.rmse_cliff, r.rmse_noncliff),
                             textcoords="offset points", xytext=(5, 4), fontsize=7.5)
    axes[0].set_xlabel("macro cliff RMSE (log units)")
    axes[0].set_ylabel("macro non-cliff RMSE (log units)")
    axes[0].set_title("One scalar traces the whole cliff/non-cliff trade-off", fontsize=9)
    axes[0].legend(frameon=False, fontsize=7.5)

    axes[1].plot(macro.index, macro.rmse_cliff, "-", color=PALETTE[1], label="cliff subset")
    axes[1].plot(macro.index, macro.rmse_noncliff, "-", color=PALETTE[0], label="non-cliff subset")
    axes[1].plot(macro.index, macro.rmse_all, "--", color=PALETTE[6], label="all molecules")
    axes[1].axvline(0, color="black", lw=0.8)
    axes[1].set_xlabel("deviation amplification $\\lambda$")
    axes[1].set_ylabel("macro RMSE (log units)")
    axes[1].set_title("Cliff and non-cliff error move in opposite directions", fontsize=9)
    axes[1].legend(frameon=False, fontsize=7.5)
    fig.savefig(args.out / f"fig_frontier_{args.protocol}.png")
    plt.close(fig)

    (args.out / f"frontier_environment_{args.protocol}.json").write_text(json.dumps(
        {"numpy": np.__version__, "pandas": pd.__version__, "protocol": args.protocol,
         "base": args.base, "local": args.local, "n_prediction_files": len(files),
         "n_targets": len(targets), "P1": bool(p1), "P2": bool(mono_cliff and mono_non),
         "P3_targets_no_free_lunch": n_none, "exchange_rate": float(rate)},
        indent=2, sort_keys=True))
    print(f"\nartefacts written to {args.out}/")


if __name__ == "__main__":
    main()
