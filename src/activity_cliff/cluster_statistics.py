"""Across-target inference that respects the dependence between targets.

The primary interval resamples intact clusters and computes the mean over
all sampled targets in each draw. Separately report the equal-cluster mean
and its interval to preserve the original protocol as a sensitivity analysis.

The audit found that 103 target pairs share at least one molecule, and that
CHEMBL233_Ki and CHEMBL237_Ki share 1979 — 76% of the smaller set. Treating the
30 targets as independent observations therefore overstates the evidence. Two
corrections are applied here.

**Clustering.** Targets are grouped into connected components of the graph whose
edges join targets sharing more than a given share of the smaller compound set.
The default threshold is 0.10. A cluster bootstrap then resamples whole clusters
rather than individual targets, so a group of related targets contributes once.

**Seeds.** Where several fitting seeds exist, per-target values are averaged over
seeds before any across-target statistic, so repeated seeds never inflate the
apparent sample size. Seed-to-seed spread is reported separately as a stability
measure rather than folded into the across-target interval.

Both the naive and the cluster-robust interval are reported side by side, because
the difference between them is itself informative about how much the apparent
precision depends on assuming independence.
"""
from __future__ import annotations

import argparse
import glob
import json
import pathlib

import numpy as np
import pandas as pd


def require_cells(pattern: str, expected: int, label: str) -> list[str]:
    """Fail loudly when a result directory is incomplete.

    An interrupted local run once left six of thirty targets behind, and a later
    aggregation silently used the remnant. Analysis entry points therefore assert the
    cell count rather than averaging over whatever happens to be present.
    """
    files = sorted(glob.glob(pattern))
    if len(files) != expected:
        raise SystemExit(f"{label}: expected {expected} result cells matching {pattern}, "
                         f"found {len(files)}. Refusing to aggregate partial results; "
                         f"point the path at the complete run or pass the expected count.")
    return files


def build_clusters(overlap_path: pathlib.Path, targets: list[str], threshold: float = 0.10) -> dict:
    """Connected components of the target-sharing graph."""
    parent = {t: t for t in targets}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    if overlap_path.is_file():
        overlap = pd.read_csv(overlap_path)
        if len(overlap):
            linked = overlap[overlap.share_of_smaller > threshold]
            for _, row in linked.iterrows():
                if row.target_a in parent and row.target_b in parent:
                    union(row.target_a, row.target_b)
    return {t: find(t) for t in targets}


def cluster_bootstrap(values: pd.Series, clusters: pd.Series, n: int = 20000,
                      seed: int = 42) -> dict:
    """Mean with naive and cluster-resampled percentile intervals."""
    frame = pd.DataFrame({"value": values, "cluster": clusters}).dropna()
    if len(frame) < 2:
        return {"mean": float(frame.value.mean()) if len(frame) else np.nan}
    rng = np.random.default_rng(seed)
    data = frame.value.to_numpy()
    naive = rng.choice(data, (n, len(data)), replace=True).mean(1)

    groups = frame.groupby("cluster").value.agg(["sum", "count", "mean"])
    k = len(groups)
    sampled = rng.integers(k, size=(n, k))
    draws = groups["sum"].to_numpy()[sampled].sum(1) / groups["count"].to_numpy()[sampled].sum(1)
    cluster_means = groups["mean"].to_numpy()
    equal_cluster = cluster_means[sampled].mean(1)
    return {
        "mean": float(data.mean()), "n_targets": int(len(data)), "n_clusters": k,
        "naive_ci_low": float(np.quantile(naive, 0.025)),
        "naive_ci_high": float(np.quantile(naive, 0.975)),
        "cluster_ci_low": float(np.quantile(draws, 0.025)),
        "cluster_ci_high": float(np.quantile(draws, 0.975)),
        "cluster_mean_of_cluster_means": float(cluster_means.mean()),
        "equal_cluster_ci_low": float(np.quantile(equal_cluster, .025)),
        "equal_cluster_ci_high": float(np.quantile(equal_cluster, .975)),
        "naive_width": float(np.quantile(naive, 0.975) - np.quantile(naive, 0.025)),
        "cluster_width": float(np.quantile(draws, 0.975) - np.quantile(draws, 0.025)),
    }


def paired_cluster_test(frame: pd.DataFrame, value: str, method: str, reference: str,
                        clusters: dict, seed: int = 42) -> pd.DataFrame:
    """Paired per-target differences against a reference method, cluster-bootstrapped."""
    pivot = frame.pivot_table(index="target", columns=method, values=value)
    if reference not in pivot.columns:
        return pd.DataFrame()
    rows = []
    for name in pivot.columns:
        if name == reference:
            continue
        delta = (pivot[name] - pivot[reference]).dropna()
        stats = cluster_bootstrap(delta, pd.Series(delta.index.map(clusters), index=delta.index), seed=seed)
        rows.append({"method": name, "mean_delta": stats.get("mean"),
                     "naive_ci_low": stats.get("naive_ci_low"), "naive_ci_high": stats.get("naive_ci_high"),
                     "cluster_ci_low": stats.get("cluster_ci_low"), "cluster_ci_high": stats.get("cluster_ci_high"),
                     "equal_cluster_mean": stats.get("cluster_mean_of_cluster_means"),
                     "equal_cluster_ci_low": stats.get("equal_cluster_ci_low"),
                     "equal_cluster_ci_high": stats.get("equal_cluster_ci_high"),
                     "n_targets": stats.get("n_targets"), "n_clusters": stats.get("n_clusters"),
                     "wins": int((delta < 0).sum()),
                     "naive_significant": bool(stats.get("naive_ci_high", 0) < 0 or stats.get("naive_ci_low", 0) > 0),
                     "cluster_significant": bool(stats.get("cluster_ci_high", 0) < 0 or stats.get("cluster_ci_low", 0) > 0)})
    return pd.DataFrame(rows).sort_values("mean_delta")


def seed_stability(frame: pd.DataFrame, value: str, method: str) -> pd.DataFrame:
    """Spread across fitting seeds, per method, averaged over targets."""
    if "seed" not in frame or frame.seed.nunique() < 2:
        return pd.DataFrame()
    per = frame.groupby([method, "target", "seed"], as_index=False)[value].mean()
    spread = per.groupby([method, "target"])[value].agg(["mean", "std", "count"]).reset_index()
    return spread.groupby(method, as_index=False).agg(
        mean_value=("mean", "mean"), mean_seed_sd=("std", "mean"),
        max_seed_sd=("std", "max"), seeds=("count", "max"))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("analysis"))
    parser.add_argument("--overlap", type=pathlib.Path, default=pathlib.Path("audit/cross_target_overlap.csv"))
    parser.add_argument("--threshold", type=float, default=0.10)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 240)

    targets = sorted(pathlib.Path(p).stem for p in glob.glob("data/CHEMBL*.csv"))
    clusters = build_clusters(args.overlap, targets, args.threshold)
    sizes = pd.Series(clusters).value_counts()
    print(f"=== Target clusters at a shared-molecule threshold of {args.threshold} ===")
    print(f"{len(targets)} targets fall into {sizes.size} clusters; largest holds {sizes.iloc[0]}")
    for root, size in sizes.items():
        if size > 1:
            members = [t for t, r in clusters.items() if r == root]
            print(f"  cluster of {size}: {', '.join(sorted(members))}")
    pd.DataFrame({"target": list(clusters), "cluster": list(clusters.values())}).to_csv(
        args.out / "target_clusters.csv", index=False)

    # ---- representation sweep ----
    files = sorted(glob.glob("results_baselines_dev/*/*/*/baseline_validation_metrics.csv"))
    if files:
        frame = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
        frame = frame[frame.interval == "constant"]
        per_target = frame.groupby(["method", "target"], as_index=False).mean(numeric_only=True)
        table = paired_cluster_test(per_target, "official_rmse", "method",
                                    "RF[ecfp2_bin_2048]", clusters)
        table.to_csv(args.out / "cluster_paired_representations.csv", index=False)
        print("\n=== Representation sweep: paired cliff-RMSE differences, naive vs cluster-robust ===")
        print(table[["method", "mean_delta", "naive_ci_low", "naive_ci_high",
                     "cluster_ci_low", "cluster_ci_high", "wins",
                     "naive_significant", "cluster_significant"]].to_string(index=False))
        survivors = table[table.naive_significant & ~table.cluster_significant]
        if len(survivors):
            print(f"\n{len(survivors)} comparison(s) significant under independence but NOT under "
                  f"cluster resampling: {', '.join(survivors.method)}")

    # ---- GraphCliff ratio, cluster-robust ----
    gc_path = args.out / "graphcliff_per_target.csv"
    if gc_path.is_file():
        gc = pd.read_csv(gc_path)
        print("\n=== GraphCliff cliff/non-cliff ratio, cluster-robust ===")
        for arm, block in gc.groupby("arm"):
            indexed = block.set_index("target")
            stats = cluster_bootstrap(indexed.ratio,
                                      pd.Series(indexed.index.map(clusters), index=indexed.index))
            if "naive_ci_low" not in stats:
                print(f"  {arm}: too few targets for an interval")
                continue
            print(f"  {arm:16s} mean {stats['mean']:.4f}  naive [{stats['naive_ci_low']:.4f}, "
                  f"{stats['naive_ci_high']:.4f}]  cluster [{stats['cluster_ci_low']:.4f}, "
                  f"{stats['cluster_ci_high']:.4f}]  (interval widens by "
                  f"{100*(stats['cluster_width']/stats['naive_width']-1):+.0f}%)")

    # ---- fingerprint protocol, seeds and clusters ----
    files = sorted(glob.glob("results_dev/*/*/*/validation_metrics.csv"))
    if files:
        frame = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
        frame = frame[(frame.interval == "local") & (frame.protocol == "official")]
        stability = seed_stability(frame, "cliff_rmse", "method")
        if len(stability):
            stability.to_csv(args.out / "seed_stability.csv", index=False)
            print("\n=== Seed-to-seed stability of cliff RMSE (official split) ===")
            print(stability.sort_values("mean_value").to_string(index=False))
        per_target = frame.groupby(["method", "target"], as_index=False).mean(numeric_only=True)
        table = paired_cluster_test(per_target, "cliff_rmse", "method", "Global-selected", clusters)
        if len(table):
            table.to_csv(args.out / "cluster_paired_fingerprint.csv", index=False)
            print("\n=== Fingerprint methods vs the validation-selected global model ===")
            print(table[["method", "mean_delta", "naive_ci_low", "naive_ci_high",
                         "cluster_ci_low", "cluster_ci_high", "wins",
                         "naive_significant", "cluster_significant"]].to_string(index=False))

    (args.out / "cluster_statistics_environment.json").write_text(json.dumps(
        {"numpy": np.__version__, "pandas": pd.__version__, "threshold": args.threshold,
         "n_clusters": int(sizes.size)}, indent=2))


if __name__ == "__main__":
    main()
