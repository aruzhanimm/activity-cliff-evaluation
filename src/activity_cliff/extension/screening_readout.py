"""Read out Stage 4: aggregate the screening cells into the pre-registered endpoints.

Reads nothing but `screening_metrics.csv` files written by `screening_simulation.py`,
restricts to the test partition and to the knob values that were chosen on validation, and
produces the endpoints `docs/protocols/EXTENSION_PROTOCOL.md` §5.6 declares:

  S1  Precision@K at the primary budget, each strategy minus ranking by predicted activity
  S2  the same for the lower bound, the reliability filter and the optimistic rule
  S3  the harm endpoint: cliff share and scaffold coverage of the selected set
  S4  recall, enrichment, Top-K regret and the discovery curve against budget
  S5  actives the baseline would have found and the strategy did not

Paired per-target differences, size-weighted cluster bootstrap, Holm correction over the
four strategies compared against the baseline, separately per protocol and per definition
of an active.

Run:
  python -m activity_cliff.extension.screening_readout \
      --results $RESULTS/screening --overlap audit/cross_target_overlap.csv \
      --out results/extension --tag moleculeace
"""
from __future__ import annotations

import argparse
import glob
import json
import pathlib
import sys
import time

import numpy as np
import pandas as pd

CODE_ROOT = pathlib.Path(__file__).resolve().parents[4]

from activity_cliff.audit.audit_ndse_signals import benjamini_hochberg, bootstrap, holm
from activity_cliff.cluster_statistics import build_clusters

BASELINE = "predicted_activity"
COMPARED = ("uncertainty_penalised", "lower_bound", "reliability_filtered", "optimistic")
PRIMARY_METRIC = "precision_at_k"
HARM_METRICS = ("cliff_share_selected", "scaffold_coverage", "novel_scaffold_share")
SECONDARY = ("recall_at_k", "enrichment_factor", "topk_regret", "n_actives_found",
             "mean_potency_selected", "max_potency_selected")


def load(results: pathlib.Path) -> pd.DataFrame:
    files = sorted(glob.glob(str(results / "*/*/*/screening_metrics.csv")))
    if not files:
        raise SystemExit(f"no screening cells under {results}")
    frame = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    print(f"{len(files)} cells, {len(frame)} rows", flush=True)
    return broadcast_baselines(frame)


def broadcast_baselines(frame: pd.DataFrame) -> pd.DataFrame:
    """Give every signal its own copy of the signal-independent rows.

    The simulation stores the baseline and the random strategy once per cell, tagged with
    the first signal's name, because neither reads a signal. Comparing another signal's
    strategies against the baseline needs that row present under that signal's name, so it
    is replicated here rather than recorded five times on disk.
    """
    signals = sorted(frame.signal.unique())
    independent = frame[frame.strategy.isin(["random", BASELINE])]
    if independent.empty:
        return frame
    rest = frame[~frame.strategy.isin(["random", BASELINE])]
    copies = [independent.assign(signal=name) for name in signals]
    return pd.concat([rest, *copies], ignore_index=True)


def paired(frame: pd.DataFrame, metric: str, clusters: dict) -> pd.DataFrame:
    """Per-target difference of each strategy against the baseline, cluster-bootstrapped."""
    rows = []
    keys = ["protocol", "active_definition", "signal"]
    for key, block in frame.groupby(keys):
        per_target = block.pivot_table(index="target", columns="strategy", values=metric,
                                       aggfunc="mean")
        if BASELINE not in per_target.columns:
            continue
        stats = []
        for strategy in COMPARED + ("random",):
            if strategy not in per_target.columns:
                continue
            delta = (per_target[strategy] - per_target[BASELINE]).dropna()
            if len(delta) < 2:
                continue
            series = pd.Series(delta.index.map(clusters), index=delta.index)
            result = bootstrap(delta, series)
            stats.append({**dict(zip(keys, key)), "metric": metric, "strategy": strategy,
                          "baseline_mean": float(per_target[BASELINE].mean()),
                          "strategy_mean": float(per_target[strategy].mean()),
                          "delta": result["mean"], "ci_low": result["cluster_ci_low"],
                          "ci_high": result["cluster_ci_high"], "p": result["p_two_sided"],
                          "wins": result["wins"], "n_targets": result["n_targets"],
                          "n_clusters": result["n_clusters"]})
        if not stats:
            continue
        table = pd.DataFrame(stats)
        # The declared family is the four strategies compared against the baseline; the
        # random row is reported alongside but is not part of it.
        family = table.strategy.isin(COMPARED).to_numpy()
        p = table.p.to_numpy().copy()
        adj_holm = np.full(len(p), np.nan)
        adj_bh = np.full(len(p), np.nan)
        if family.any():
            adj_holm[family] = holm(p[family])
            adj_bh[family] = benjamini_hochberg(p[family])
        table["p_holm"] = adj_holm
        table["p_bh"] = adj_bh
        rows.append(table)
    return pd.concat(rows, ignore_index=True) if rows else pd.DataFrame()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", required=True, type=pathlib.Path)
    ap.add_argument("--overlap", type=pathlib.Path)
    ap.add_argument("--out", required=True, type=pathlib.Path)
    ap.add_argument("--tag", default="moleculeace")
    ap.add_argument("--targets", nargs="*", help="restrict to these targets")
    ap.add_argument("--expected-cells", type=int)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    frame = load(args.results)
    if args.targets:
        frame = frame[frame.target.isin(args.targets)]
    if args.expected_cells is not None:
        found = frame.groupby(["target", "protocol", "seed"]).ngroups
        if found != args.expected_cells:
            raise SystemExit(f"expected {args.expected_cells} cells, found {found}; "
                             f"refusing to aggregate a partial run")

    targets = sorted(frame.target.unique())
    clusters = build_clusters(args.overlap, targets) if args.overlap else {t: t for t in targets}

    curves = frame[(frame.partition == "test") & frame.selected_on_validation
                   & (frame.strategy != "_risk_coverage")]
    primary = curves[curves.is_primary_budget & ~curves.degenerate_pool]

    tables = []
    for metric in (PRIMARY_METRIC,) + HARM_METRICS + SECONDARY:
        table = paired(primary, metric, clusters)
        if len(table):
            tables.append(table)
    endpoints = pd.concat(tables, ignore_index=True)
    endpoints.to_csv(args.out / f"screening_endpoints_{args.tag}.csv", index=False)

    # discovery against budget, averaged over seeds then targets
    budget = curves.copy()
    budget["budget_fraction"] = budget.k / budget.n_pool
    by_budget = (budget.groupby(["protocol", "active_definition", "signal", "strategy", "k"])
                 .agg(precision=("precision_at_k", "mean"), recall=("recall_at_k", "mean"),
                      enrichment=("enrichment_factor", "mean"),
                      regret=("topk_regret", "mean"),
                      actives=("n_actives_found", "mean"),
                      cliff_share=("cliff_share_selected", "mean"),
                      scaffolds=("scaffold_coverage", "mean"),
                      mean_fraction=("budget_fraction", "mean"),
                      n_cells=("target", "size")).reset_index())
    by_budget.to_csv(args.out / f"screening_by_budget_{args.tag}.csv", index=False)

    # Per target and budget, so a curve can be interpolated onto a common fraction grid
    # before it is averaged. Pools differ in size, so the absolute budget k is not a common
    # axis: the same k is 1% of one pool and 10% of another.
    per_target_budget = (budget.groupby(["protocol", "active_definition", "signal", "strategy",
                                         "target", "k"])
                         .agg(fraction=("budget_fraction", "mean"),
                              precision=("precision_at_k", "mean"),
                              recall=("recall_at_k", "mean"),
                              enrichment=("enrichment_factor", "mean"),
                              regret=("topk_regret", "mean"),
                              actives=("n_actives_found", "mean"),
                              cliff_share=("cliff_share_selected", "mean"),
                              novel=("novel_scaffold_share", "mean")).reset_index())
    per_target_budget.to_csv(args.out / f"screening_curve_targets_{args.tag}.csv", index=False)

    # per-target primary-budget detail, so a reader can see the spread behind the mean
    detail = (primary.groupby(["protocol", "active_definition", "signal", "strategy", "target"])
              .agg(n_pool=("n_pool", "mean"), n_active=("n_active", "mean"), k=("k", "mean"),
                   precision=("precision_at_k", "mean"), recall=("recall_at_k", "mean"),
                   enrichment=("enrichment_factor", "mean"), regret=("topk_regret", "mean"),
                   cliff_share=("cliff_share_selected", "mean"),
                   scaffolds=("scaffold_coverage", "mean"),
                   novel=("novel_scaffold_share", "mean")).reset_index())
    detail.to_csv(args.out / f"screening_per_target_{args.tag}.csv", index=False)

    # risk-coverage of each uncertainty signal, reported on its own
    risk = frame[(frame.partition == "test") & (frame.strategy == "_risk_coverage")]
    if len(risk):
        (risk.groupby(["protocol", "signal"])
         .agg(aurc=("aurc_abs_error", "mean"),
              spearman=("spearman_sigma_vs_abs_error", "mean"),
              n_cells=("target", "size")).reset_index()
         ).to_csv(args.out / f"screening_risk_coverage_{args.tag}.csv", index=False)

    degenerate = (curves[curves.is_primary_budget]
                  .groupby(["active_definition", "target"]).degenerate_pool.first().reset_index())
    degenerate.to_csv(args.out / f"screening_degenerate_pools_{args.tag}.csv", index=False)

    summary = {
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "tag": args.tag, "n_targets": len(targets),
        "n_cells": int(frame.groupby(["target", "protocol", "seed"]).ngroups),
        "n_clusters": len(set(clusters.values())),
        "degenerate_targets": {
            definition: sorted(block[block.degenerate_pool].target)
            for definition, block in degenerate.groupby("active_definition")},
    }
    (args.out / f"screening_summary_{args.tag}.json").write_text(json.dumps(summary, indent=2))

    print()
    for (protocol, definition), block in endpoints[
            (endpoints.metric == PRIMARY_METRIC)].groupby(["protocol", "active_definition"]):
        print(f"\n=== Precision@K, primary budget, {protocol}, actives = {definition} ===")
        print(f"{'signal':<20}{'strategy':<24}{'baseline':>9}{'strategy':>9}"
              f"{'delta':>9}{'ci_low':>9}{'ci_high':>9}{'p_holm':>9}{'wins':>6}")
        for _, r in block.sort_values(["signal", "strategy"]).iterrows():
            print(f"{r.signal:<20}{r.strategy:<24}{r.baseline_mean:9.4f}{r.strategy_mean:9.4f}"
                  f"{r.delta:+9.4f}{r.ci_low:+9.4f}{r.ci_high:+9.4f}"
                  f"{r.p_holm if r.p_holm == r.p_holm else float('nan'):9.4f}{int(r.wins):6d}")
    print(f"\nwritten to {args.out}")


if __name__ == "__main__":
    main()
