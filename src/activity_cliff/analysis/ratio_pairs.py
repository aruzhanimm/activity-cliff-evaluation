"""Paired per-target comparison of the cliff/non-cliff ratio between two predictors.

The marginal interval of each predictor's ratio is wide because targets differ from one
another. The question here is narrower: scored on the same molecules, do two predictors give
different ratios? That calls for a paired comparison, so the per-target difference is formed
first and the cluster bootstrap is applied to those differences.

Run from the repository root with the package importable.
"""
from __future__ import annotations

import argparse
import glob
import json
from pathlib import Path

import numpy as np
import pandas as pd

from activity_cliff.cluster_statistics import build_clusters, cluster_bootstrap

PAIRS = [
    ("SVR", "KNN"),                      # tuned Tanimoto-kernel SVR vs weighted 16-NN average
    ("SVR", "Nearest"),                  # tuned model vs a single nearest reference
    ("Global-selected", "KNN"),          # validation-selected global model vs the same average
]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metrics", required=True, help="glob over per-cell metrics.csv")
    parser.add_argument("--overlap", default="../../audit/cross_target_overlap.csv")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    rows = []
    for path in sorted(glob.glob(args.metrics)):
        frame = pd.read_csv(path)
        frame = frame[frame.interval == "constant"]
        frame = frame.assign(ratio=frame.cliff_rmse / frame.noncliff_rmse)
        rows.append(frame[["target", "protocol", "seed", "method", "ratio"]])
    table = pd.concat(rows, ignore_index=True)
    print(f"cells read: {table.groupby(['target','protocol','seed']).ngroups}; "
          f"methods: {table.method.nunique()}")

    # Seeds are averaged within a target before any across-target statistic.
    per_target = (table.groupby(["protocol", "target", "method"]).ratio.mean()
                  .unstack("method"))

    out = []
    for protocol in sorted(per_target.index.get_level_values("protocol").unique()):
        block = per_target.xs(protocol, level="protocol")
        targets = sorted(block.index)
        clusters = build_clusters(Path(args.overlap), targets)
        series_clusters = pd.Series([clusters[t] for t in targets], index=targets)
        for a, b in PAIRS:
            if a not in block or b not in block:
                print(f"  skipping {a} vs {b} on {protocol}: method absent")
                continue
            delta = (block[a] - block[b]).dropna()
            stats = cluster_bootstrap(delta, series_clusters.loc[delta.index])
            out.append({"protocol": protocol, "method_a": a, "method_b": b,
                        "ratio_a": float(block[a].mean()), "ratio_b": float(block[b].mean()),
                        "paired_delta": stats["mean"],
                        "cluster_ci_low": stats["cluster_ci_low"],
                        "cluster_ci_high": stats["cluster_ci_high"],
                        "naive_ci_low": stats["naive_ci_low"],
                        "naive_ci_high": stats["naive_ci_high"],
                        "n_targets": stats["n_targets"], "n_clusters": stats["n_clusters"]})

    result = pd.DataFrame(out)
    args.out.mkdir(parents=True, exist_ok=True)
    result.to_csv(args.out / "table_ratio_paired_predictors.csv", index=False)
    print(result.to_string(index=False))


if __name__ == "__main__":
    main()
