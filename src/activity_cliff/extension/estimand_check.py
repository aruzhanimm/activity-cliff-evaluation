"""Do the point estimate and the cluster bootstrap target the same quantity?

Reviewer-motivated check (`docs/protocols/REVIEWER_EXTENSION_PROTOCOL.md` §4). Nothing is refitted; this reads
per-target values out of the frozen tables and re-runs the bootstrap arithmetic.

`audit_ndse_signals.bootstrap` reports

  * `mean`  = the unweighted mean over targets, and
  * the interval from resampling whole clusters and taking, **within each draw**, the ratio of
    summed values to summed counts.

The ratio-of-means estimator has the unweighted target mean as its population target, because
summing values over all clusters gives the total over targets and summing counts gives the number
of targets. So the two should agree. What can still go wrong in a small, unbalanced cluster
structure is skewness: the *mean* of the draws can sit away from the point estimate even when the
estimator is consistent, which makes an interval look off-centre and invites the objection that
two different estimands are being mixed.

This script separates the two possibilities. For every endpoint it reports the point estimate, the
mean and the median of the draws, and - for contrast - the draws of a genuinely different
estimand, the unweighted mean of cluster means. If the draw *median* tracks the point estimate
while the draw *mean* does not, the interval is skewed and the estimand is sound. If the median
also departs, the estimand is wrong and the intervals must be recomputed.

Run:
  python -m activity_cliff.extension.estimand_check --out results/extension
"""
from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np
import pandas as pd


from activity_cliff.cluster_statistics import build_clusters

DRAWS = 20000
SEED = 42
# a median this far from the point estimate, relative to the interval width, would mean the
# bootstrap is centred on something else
TOLERANCE_FRACTION = 0.10


def compare(values: pd.Series, clusters: dict) -> dict:
    frame = pd.DataFrame({"value": values,
                          "cluster": pd.Series(values.index.map(clusters), index=values.index)})
    frame = frame.dropna()
    rng = np.random.default_rng(SEED)
    groups = frame.groupby("cluster").value.agg(["sum", "count"])
    k = len(groups)
    sampled = rng.integers(k, size=(DRAWS, k))
    ratio = groups["sum"].to_numpy()[sampled].sum(1) / groups["count"].to_numpy()[sampled].sum(1)
    cluster_means = (groups["sum"] / groups["count"]).to_numpy()
    equal = cluster_means[sampled].mean(1)
    point = float(frame.value.mean())
    low, high = float(np.quantile(ratio, 0.025)), float(np.quantile(ratio, 0.975))
    width = high - low
    median = float(np.median(ratio))
    return {
        "n_targets": int(len(frame)), "n_clusters": k,
        "point_unweighted_target_mean": point,
        "draw_mean": float(ratio.mean()), "draw_median": median,
        "ci_low": low, "ci_high": high,
        "median_minus_point": median - point,
        "mean_minus_point": float(ratio.mean()) - point,
        "median_offset_as_fraction_of_width": abs(median - point) / width if width else np.nan,
        "estimand_matches": bool(width and abs(median - point) / width < TOLERANCE_FRACTION),
        "alternative_equal_cluster_mean": float(cluster_means.mean()),
        "alternative_draw_mean": float(equal.mean()),
    }


def stage1_rows(TABLES: pathlib.Path, overlap: pathlib.Path) -> list:
    cells = pd.read_csv(TABLES / "mtac_ndse_per_cell.csv")
    eligibility = pd.read_csv(TABLES / "mtac_eligibility.csv")
    strata = {
        "primary_new_target": {f"{t}_Ki" for t in
                               eligibility[eligibility.stratum == "primary_new_target"].target},
        "secondary_shared_target": {f"{t}_Ki" for t in
                                    eligibility[eligibility.stratum
                                                == "secondary_shared_target"].target},
        "robustness_disjoint": {f"{t}_Ki" for t in
                                eligibility[eligibility.in_robustness_subset].target},
    }
    rows = []
    for stratum, members in strata.items():
        block = cells[cells.target.isin(members)]
        if block.empty:
            continue
        clusters = build_clusters(overlap, sorted(block.target.unique()))
        for protocol, part in block.groupby("protocol"):
            per_target = part.groupby("target").mean(numeric_only=True)
            for sizing in ("nontest_restricted", "cliff_observed"):
                column = f"ratio::local_dispersion_16::{sizing}"
                if column not in per_target.columns:
                    continue
                delta = per_target[column] - per_target.ratio_cliff
                rows.append({"stage": "1", "endpoint": f"E1 ({sizing})", "stratum": stratum,
                             "protocol": protocol, **compare(delta, clusters)})
    return rows


def stage4_rows(TABLES: pathlib.Path, overlaps: dict) -> list:
    rows = []
    for tag, overlap in overlaps.items():
        path = TABLES / f"screening_per_target_{tag}.csv"
        if not path.exists():
            continue
        frame = pd.read_csv(path)
        clusters = build_clusters(overlap, sorted(frame.target.unique())) \
            if overlap.exists() else {t: t for t in frame.target.unique()}
        for (protocol, definition, signal), block in frame.groupby(
                ["protocol", "active_definition", "signal"]):
            if signal != "forest_variance":
                continue                      # the declared primary signal only
            pivot = block.pivot_table(index="target", columns="strategy", values="precision")
            if "predicted_activity" not in pivot.columns:
                continue
            for strategy in ("uncertainty_penalised", "lower_bound", "optimistic"):
                if strategy not in pivot.columns:
                    continue
                delta = (pivot[strategy] - pivot["predicted_activity"]).dropna()
                if len(delta) < 3:
                    continue
                rows.append({"stage": "4", "endpoint": f"P@K {strategy}", "stratum": tag,
                             "protocol": f"{protocol}/{definition}", **compare(delta, clusters)})
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tables", required=True, type=pathlib.Path,
                    help="directory holding the read-out tables")
    ap.add_argument("--overlap-moleculeace", required=True, type=pathlib.Path)
    ap.add_argument("--out", required=True, type=pathlib.Path)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    rows = stage1_rows(args.tables, args.tables / "mtac_cross_target_overlap.csv")
    rows += stage4_rows(args.tables,
                        {"moleculeace": args.overlap_moleculeace,
                         "mtac": args.tables / "mtac_cross_target_overlap.csv"})
    table = pd.DataFrame(rows)
    path = args.out / "estimand_check.csv"
    table.to_csv(path, index=False)

    pd.set_option("display.width", 200)
    show = table[["stage", "endpoint", "stratum", "protocol", "n_targets", "n_clusters",
                  "point_unweighted_target_mean", "draw_median", "draw_mean",
                  "median_offset_as_fraction_of_width", "estimand_matches"]]
    print(show.to_string(index=False))
    bad = table[~table.estimand_matches]
    print(f"\n{len(table)} endpoints checked, {len(bad)} with the bootstrap median more than "
          f"{TOLERANCE_FRACTION:.0%} of the interval width from the point estimate")
    if len(bad):
        print(bad[["endpoint", "stratum", "protocol", "median_minus_point"]].to_string(index=False))
    print(f"\nlargest |median - point| as a fraction of width: "
          f"{table.median_offset_as_fraction_of_width.max():.4f}")
    print(f"largest |mean  - point| : {table.mean_minus_point.abs().max():.5f}")
    print(f"\nwrote {path}")


if __name__ == "__main__":
    main()
