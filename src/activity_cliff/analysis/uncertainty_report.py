"""Can unreliable potency predictions be flagged before the assay is run?

This is the constructive half of the study. The diagnostic half concluded that the
activity-cliff error gap is a property of the metric and the data rather than of
the model, and that no representation or architecture available to us removes it.
What remains useful is not a better point prediction but an honest statement of
which predictions can be trusted — decided from the structure and the training
labels alone, before any new measurement exists.

Three questions, each answered with intervals that respect target dependence.

1. **Interval quality.** Split-conformal intervals under several scale functions,
   scored by marginal coverage, by coverage *conditional* on the cliff subsets, by
   mean width, and by the Winkler interval score. Coverage alone is not enough: a
   constant width reaches nominal marginal coverage while under-covering exactly
   the compounds a chemist cares about, and any scale can buy coverage with width.

2. **Ranking.** How well each label-free difficulty signal orders molecules by
   their eventual error, measured by Spearman correlation and by the area under the
   risk-coverage curve. Each signal's orientation is fixed on validation data.

3. **Practical value.** If only a fraction of predicted candidates can be carried
   forward, how much lower is the error of the retained set, and how many
   cliff compounds does the discarded set absorb? This is the quantity that decides
   whether the uncertainty estimate is worth computing.

All numbers come from the calibration partition in development mode, so the test
partition is untouched. Per-target values are averaged over seeds first, then
aggregated with the cluster bootstrap of `cluster_statistics.py`.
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
NOMINAL = 0.90


def load(pattern: str) -> pd.DataFrame:
    files = sorted(glob.glob(pattern))
    return pd.concat([pd.read_csv(f) for f in files], ignore_index=True) if files else pd.DataFrame()


def errorbars(mean, lo, hi):
    """Non-negative error bars. The cluster interval brackets the mean of cluster
    means, which can sit slightly off the mean over targets, so the distances are
    clipped at zero rather than silently producing negative bars."""
    return [np.clip(np.asarray(mean) - np.asarray(lo), 0, None),
            np.clip(np.asarray(hi) - np.asarray(mean), 0, None)]


def signal_enrichment(molecules: pd.DataFrame, ranking_pattern: str, clusters: dict,
                      out: pathlib.Path, keep: float = 0.5) -> pd.DataFrame:
    """Does discarding by each label-free signal concentrate cliff compounds?

    An earlier version of this report answered the question for one signal only --
    the learned error model -- and generalised the answer to all of them. That was
    wrong: the learned model happens to be the one signal with no enrichment. This
    function therefore evaluates every signal.

    Each signal is oriented by the sign fixed on validation data, recorded in the
    ranking file, so the sign is never chosen on the evaluated partition. A value
    sitting exactly at the retention threshold is retained fractionally, which is
    the expectation under random tie-breaking; integer cuts would otherwise make
    discrete signals such as local cliff density look spuriously informative.
    """
    ranking = load(ranking_pattern)
    if ranking.empty:
        return pd.DataFrame()
    orientations = (ranking.groupby(["target", "protocol", "seed", "signal"]).orientation.first()
                    if "orientation" in ranking else None)
    if orientations is None:
        return pd.DataFrame()
    rows = []
    for (target, protocol, seed), block in molecules.groupby(["target", "protocol", "seed"]):
        cliff = block.cliff_official.to_numpy(bool)
        base = cliff.mean()
        n_keep = max(1, round(len(block) * keep))
        for signal in orientations.loc[(target, protocol, seed)].index:
            column = "predicted_abs_error" if signal == "learned_error_model" else signal
            if column not in block:
                continue
            orientation = float(orientations.loc[(target, protocol, seed, signal)])
            values = block[column].to_numpy(float) * orientation
            threshold = np.sort(values)[n_keep - 1]
            retained = (values < threshold).astype(float)
            tied = values == threshold
            if tied.any():
                retained[tied] = (n_keep - retained.sum()) / tied.sum()
            discarded = 1.0 - retained
            n_discard = len(block) - n_keep
            rows.append({"target": target, "protocol": protocol, "seed": seed, "signal": signal,
                         "cliff_share_full": float(base),
                         "cliff_share_discarded": float(discarded @ cliff / n_discard) if n_discard else np.nan,
                         "enrichment": float(discarded @ cliff / n_discard - base) if n_discard else np.nan,
                         "kept_mae": float(retained @ block.abs_error.to_numpy() / n_keep)})
    frame = pd.DataFrame(rows)
    if frame.empty:
        return frame
    per_target = frame.groupby(["signal", "target"], as_index=False).mean(numeric_only=True)
    table = summarise(per_target, "signal", ["enrichment", "cliff_share_discarded", "kept_mae"], clusters)
    table = table.sort_values("enrichment", ascending=False)
    table.to_csv(out / "table_signal_enrichment.csv", index=False)
    print("\n=== Do cliff compounds concentrate in the discarded half? (per signal) ===")
    print(table[["signal", "n_targets", "enrichment", "enrichment_lo", "enrichment_hi"]].to_string(index=False))
    positive = table[table.enrichment_lo > 0]
    negative = table[table.enrichment_hi < 0]
    print(f"\nsignals that significantly concentrate cliff compounds when discarding: {len(positive)}")
    if len(positive):
        best = positive.iloc[0]
        print(f"  strongest: {best.signal} at {100*best.enrichment:+.1f} percentage points "
              f"[{100*best.enrichment_lo:+.1f}, {100*best.enrichment_hi:+.1f}]")
    print(f"signals that significantly *retain* cliff compounds: {len(negative)}")
    if len(negative):
        worst = negative.iloc[-1]
        print(f"  strongest: {worst.signal} at {100*worst.enrichment:+.1f} percentage points "
              f"[{100*worst.enrichment_lo:+.1f}, {100*worst.enrichment_hi:+.1f}]")
    return table


def summarise(per_target: pd.DataFrame, key: str, columns: list[str], clusters: dict) -> pd.DataFrame:
    rows = []
    for name, block in per_target.groupby(key):
        entry = {key: name, "n_targets": block.target.nunique()}
        indexed = block.set_index("target")
        cluster_series = pd.Series(indexed.index.map(clusters), index=indexed.index)
        for column in columns:
            if column not in indexed:
                continue
            stats = cluster_bootstrap(indexed[column], cluster_series)
            entry[column] = stats.get("mean")
            entry[f"{column}_lo"] = stats.get("cluster_ci_low")
            entry[f"{column}_hi"] = stats.get("cluster_ci_high")
        rows.append(entry)
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", default="results_difficulty_dev_v2")
    parser.add_argument("--protocol", default="official")
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("report"))
    parser.add_argument("--suffix", default="_dev")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 250)

    targets = sorted(pathlib.Path(p).stem for p in glob.glob("data/CHEMBL*.csv"))
    clusters = build_clusters(pathlib.Path("audit/cross_target_overlap.csv"), targets)

    # ---------------- 1. interval quality ----------------
    cover = load(f"{args.results}/*/*/*/conformal_coverage{args.suffix}.csv")
    if cover.empty:
        raise SystemExit(f"no coverage results under {args.results}")
    cover = cover[cover.protocol == args.protocol]
    per_target = cover.groupby(["scale", "target"], as_index=False).mean(numeric_only=True)
    per_target["cliff_undercoverage"] = per_target.coverage - per_target.coverage_official
    per_target["tight_undercoverage"] = per_target.coverage - per_target.coverage_tight80
    columns = ["coverage", "coverage_official", "coverage_tight80", "mean_width",
               "interval_score", "interval_score_official", "cliff_undercoverage",
               "tight_undercoverage"]
    intervals = summarise(per_target, "scale", columns, clusters)
    intervals = intervals.sort_values("interval_score")
    intervals.to_csv(args.out / "table_interval_quality.csv", index=False)
    print(f"=== Interval quality, {args.protocol} split, nominal {NOMINAL:.2f} "
          f"(cluster-bootstrap intervals over {len(set(clusters.values()))} clusters) ===")
    show = intervals[["scale", "coverage", "coverage_official", "coverage_tight80", "mean_width",
                      "interval_score", "cliff_undercoverage"]].copy()
    print(show.to_string(index=False))

    best_score = intervals.iloc[0]
    print(f"\nlowest interval score: {best_score.scale} at {best_score.interval_score:.4f} "
          f"[{best_score.interval_score_lo:.4f}, {best_score.interval_score_hi:.4f}]")
    narrowest_gap = intervals.sort_values("cliff_undercoverage").iloc[0]
    print(f"smallest under-coverage on cliff compounds: {narrowest_gap.scale} at "
          f"{narrowest_gap.cliff_undercoverage:+.4f} "
          f"[{narrowest_gap.cliff_undercoverage_lo:+.4f}, {narrowest_gap.cliff_undercoverage_hi:+.4f}]")
    constant = intervals[intervals.scale == "constant"]
    if len(constant):
        c = constant.iloc[0]
        print(f"constant width for comparison: marginal {c.coverage:.4f}, cliff {c.coverage_official:.4f}, "
              f"under-coverage {c.cliff_undercoverage:+.4f}, score {c.interval_score:.4f}")

    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.6))
    order = intervals.sort_values("coverage_official")
    y = np.arange(len(order))
    axes[0].barh(y - 0.2, order.coverage, height=0.38, color=PALETTE[0], label="all molecules")
    axes[0].barh(y + 0.2, order.coverage_official, height=0.38, color=PALETTE[1], label="cliff compounds")
    axes[0].errorbar(order.coverage_official, y + 0.2,
                     xerr=errorbars(order.coverage_official, order.coverage_official_lo,
                                    order.coverage_official_hi),
                     fmt="none", ecolor="black", elinewidth=0.7, capsize=2)
    axes[0].axvline(NOMINAL, color="black", lw=1.0, ls="--", label=f"nominal {NOMINAL:.2f}")
    axes[0].set_yticks(y); axes[0].set_yticklabels(order.scale, fontsize=8)
    axes[0].set_xlim(0.6, 1.0); axes[0].set_xlabel("empirical coverage")
    axes[0].set_title("Conditional coverage on cliff compounds", fontsize=9)
    axes[0].legend(frameon=False, fontsize=7.5, loc="lower left")
    order2 = intervals.sort_values("interval_score")
    y2 = np.arange(len(order2))
    axes[1].barh(y2, order2.interval_score, color=PALETTE[2], height=0.6)
    axes[1].errorbar(order2.interval_score, y2,
                     xerr=errorbars(order2.interval_score, order2.interval_score_lo,
                                    order2.interval_score_hi),
                     fmt="none", ecolor="black", elinewidth=0.7, capsize=2)
    axes[1].set_yticks(y2); axes[1].set_yticklabels(order2.scale, fontsize=8)
    axes[1].set_xlabel("Winkler interval score (lower is better)")
    axes[1].set_title("Interval score rewards narrow intervals that still cover", fontsize=9)
    fig.savefig(args.out / "fig_interval_quality.png")
    plt.close(fig)

    # ---------------- 2. ranking ----------------
    rank = load(f"{args.results}/*/*/*/difficulty_ranking{args.suffix}.csv")
    if not rank.empty:
        rank = rank[rank.protocol == args.protocol].copy()
        rank["abs_spearman"] = rank.spearman_vs_abs_error.abs()
        rank["risk_reduction_50"] = 1 - rank.mae_at_coverage_50 / rank.mae_full_coverage
        rank["risk_reduction_80"] = 1 - rank.mae_at_coverage_80 / rank.mae_full_coverage
        per_signal = rank.groupby(["signal", "target"], as_index=False).mean(numeric_only=True)
        table = summarise(per_signal, "signal",
                          ["abs_spearman", "aurc_mae", "risk_reduction_50", "risk_reduction_80"],
                          clusters)
        table = table.sort_values("abs_spearman", ascending=False)
        table.to_csv(args.out / "table_difficulty_signals_v2.csv", index=False)
        print("\n=== Label-free difficulty signals: ranking quality (cluster intervals) ===")
        print(table[["signal", "n_targets", "abs_spearman", "abs_spearman_lo", "abs_spearman_hi",
                     "risk_reduction_50", "risk_reduction_80"]].head(12).to_string(index=False))

        top = table.head(10).sort_values("risk_reduction_50")
        fig, ax = plt.subplots(figsize=(6.2, 0.33 * len(top) + 1.3))
        y = np.arange(len(top))
        ax.barh(y, top.risk_reduction_50, color=PALETTE[0], height=0.6)
        ax.errorbar(top.risk_reduction_50, y,
                    xerr=errorbars(top.risk_reduction_50, top.risk_reduction_50_lo,
                                   top.risk_reduction_50_hi),
                    fmt="none", ecolor="black", elinewidth=0.7, capsize=2)
        ax.set_yticks(y); ax.set_yticklabels(top.signal, fontsize=8)
        ax.set_xlabel("reduction in mean absolute error when the hardest half is set aside")
        ax.set_title("Selective prediction from label-free signals", fontsize=9)
        fig.savefig(args.out / "fig_selective_prediction.png")
        plt.close(fig)

    # ---------------- 3. practical value ----------------
    molecules = load(f"{args.results}/*/*/*/per_molecule{args.suffix}.csv")
    if not molecules.empty:
        molecules = molecules[molecules.protocol == args.protocol]
        rows = []
        for (target, seed), block in molecules.groupby(["target", "seed"]):
            signal = block.predicted_abs_error.to_numpy()
            error = block.abs_error.to_numpy()
            cliff = block.cliff_official.to_numpy().astype(bool)
            order = np.argsort(signal, kind="stable")        # most reliable first
            entry = {"target": target, "seed": seed, "n": len(block),
                     "method": "learned_error_model",
                     "mae_full": float(error.mean()),
                     "cliff_share_full": float(cliff.mean())}
            for keep in (0.5, 0.7, 0.8, 0.9):
                cut = max(int(round(keep * len(block))), 1)
                retained = order[:cut]
                discarded = order[cut:]
                entry[f"mae_keep{int(keep*100)}"] = float(error[retained].mean())
                entry[f"cliff_share_keep{int(keep*100)}"] = float(cliff[retained].mean())
                entry[f"cliff_share_discard{int(keep*100)}"] = (
                    float(cliff[discarded].mean()) if len(discarded) else np.nan)
                # Oracle: the best achievable at this coverage, for context.
                oracle = np.sort(error)[:cut]
                entry[f"mae_oracle{int(keep*100)}"] = float(oracle.mean())
            rows.append(entry)
        practical = pd.DataFrame(rows)
        enrichment = signal_enrichment(molecules, f"{args.results}/*/*/*/difficulty_ranking{args.suffix}.csv",
                                       clusters, args.out)
        per_target = practical.groupby(["method", "target"], as_index=False).mean(numeric_only=True)
        keep_columns = [c for c in per_target.columns if c.startswith(("mae_", "cliff_share_"))]
        table = summarise(per_target, "method", keep_columns, clusters)
        table.to_csv(args.out / "table_practical_selection.csv", index=False)
        row = table.iloc[0]
        print("\n=== Practical value: setting aside the predictions flagged as unreliable ===")
        print(f"  all predictions kept      : MAE {row.mae_full:.4f}, cliff share {row.cliff_share_full:.3f}")
        for keep in (90, 80, 70, 50):
            mae = row.get(f"mae_keep{keep}")
            oracle = row.get(f"mae_oracle{keep}")
            share_kept = row.get(f"cliff_share_keep{keep}")
            share_dropped = row.get(f"cliff_share_discard{keep}")
            if mae is None or not np.isfinite(mae):
                continue
            gain = 100 * (1 - mae / row.mae_full)
            best = 100 * (1 - oracle / row.mae_full) if oracle and np.isfinite(oracle) else float("nan")
            print(f"  keep {keep}% most reliable  : MAE {mae:.4f} ({gain:+.1f}% vs all; oracle {best:+.1f}%), "
                  f"cliff share kept {share_kept:.3f} / discarded {share_dropped:.3f}")
        per_target.to_csv(args.out / "table_practical_selection_per_target.csv", index=False)

        fig, ax = plt.subplots(figsize=(5.2, 3.4))
        keeps = [50, 70, 80, 90, 100]
        achieved = [row.get(f"mae_keep{k}", row.mae_full) if k < 100 else row.mae_full for k in keeps]
        oracles = [row.get(f"mae_oracle{k}", row.mae_full) if k < 100 else row.mae_full for k in keeps]
        ax.plot(keeps, achieved, "o-", color=PALETTE[0], label="label-free difficulty model")
        ax.plot(keeps, oracles, "s--", color=PALETTE[6], label="oracle (knows the error)")
        ax.axhline(row.mae_full, color=PALETTE[1], lw=0.9, ls=":", label="no selection")
        ax.set_xlabel("percentage of predictions retained")
        ax.set_ylabel("mean absolute error of retained set (log units)")
        ax.set_title("Risk–coverage: value of flagging before measuring", fontsize=9)
        ax.legend(frameon=False, fontsize=8)
        fig.savefig(args.out / "fig_risk_coverage.png")
        plt.close(fig)

    (args.out / "uncertainty_report_environment.json").write_text(json.dumps(
        {"numpy": np.__version__, "pandas": pd.__version__, "results": args.results,
         "protocol": args.protocol, "nominal": NOMINAL,
         "n_clusters": len(set(clusters.values()))}, indent=2, sort_keys=True))
    print(f"\nartefacts written to {args.out}/")


if __name__ == "__main__":
    main()
