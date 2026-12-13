"""Frozen test-partition readouts for the fingerprint and representation families.

Everything here reads the test partition of the frozen evaluation and nothing else, so its
output is kept apart from the development tables produced by `cluster_statistics.py`. Three
quantities:

1. the cliff/non-cliff ratio per method, which is the invariance claim measured on test;
2. paired per-target differences in cliff RMSE against the reference representation, which
   is the representation sweep's first test-partition readout;
3. paired per-target differences for the fingerprint methods against the validation-selected
   global model, which is the residual correction measured on test.

Seeds are averaged within a target before any interval, and intervals come from the cluster
bootstrap over shared-molecule clusters, size-weighted to match the mean-over-targets
estimand.
"""
import argparse
import glob
import pathlib

import pandas as pd

from activity_cliff.cluster_statistics import build_clusters, cluster_bootstrap, paired_cluster_test, require_cells

REFERENCE = {"baselines": "RF[ecfp2_bin_2048]", "fingerprint": "Global-selected"}
MARKER = {"baselines": "baseline_metrics.csv", "fingerprint": "metrics.csv"}


def load(root: pathlib.Path, family: str) -> pd.DataFrame:
    files = require_cells(str(root / family / "*/*/*" / MARKER[family]), 180,
                          f"{family} frozen test cells")
    frame = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    assert set(frame.partition) == {"test"}, f"{family}: not a test-partition table"
    return frame[frame.interval == "constant"].copy()


def ratios(frame: pd.DataFrame, clusters: dict, family: str) -> pd.DataFrame:
    """Cliff/non-cliff ratio per method and protocol, averaged over seeds then targets."""
    frame = frame.copy()
    frame["ratio"] = frame.cliff_rmse / frame.noncliff_rmse
    rows = []
    for (protocol, method), block in frame.groupby(["protocol", "method"]):
        per_target = block.groupby("target").ratio.mean()
        series = pd.Series(per_target.index.map(clusters), index=per_target.index)
        rows.append({"family": family, "protocol": protocol, "method": method,
                     **cluster_bootstrap(per_target, series)})
    return pd.DataFrame(rows)


def paired(frame: pd.DataFrame, clusters: dict, family: str) -> pd.DataFrame:
    """Paired cliff-RMSE differences against the family's reference method."""
    rows = []
    for protocol, block in frame.groupby("protocol"):
        per_target = block.groupby(["method", "target"], as_index=False).mean(numeric_only=True)
        table = paired_cluster_test(per_target, "cliff_rmse", "method", REFERENCE[family], clusters)
        table.insert(0, "protocol", protocol)
        table.insert(0, "family", family)
        rows.append(table)
    return pd.concat(rows, ignore_index=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", type=pathlib.Path, required=True)
    parser.add_argument("--overlap", type=pathlib.Path,
                        default=pathlib.Path("audit/cross_target_overlap.csv"))
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("report_frozen"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    targets = sorted(pathlib.Path(p).stem for p in glob.glob("data/CHEMBL*.csv"))
    clusters = build_clusters(args.overlap, targets)

    all_ratios, all_paired = [], []
    for family in ("fingerprint", "baselines"):
        frame = load(args.frozen, family)
        n_cells = frame.groupby(["target", "protocol", "seed"]).ngroups
        print(f"\n=== {family}: {n_cells} frozen test cells, "
              f"{frame.target.nunique()} targets, {frame.method.nunique()} methods ===")

        r = ratios(frame, clusters, family)
        all_ratios.append(r)
        for protocol, block in r.groupby("protocol"):
            print(f"  -- cliff/non-cliff ratio, {protocol}")
            for _, row in block.sort_values("mean").iterrows():
                print(f"     {row.method:30s} {row['mean']:.4f} "
                      f"[{row.cluster_ci_low:.4f}, {row.cluster_ci_high:.4f}]")

        p = paired(frame, clusters, family)
        all_paired.append(p)
        for protocol, block in p.groupby("protocol"):
            print(f"  -- paired cliff-RMSE vs {REFERENCE[family]}, {protocol}")
            for _, row in block.iterrows():
                mark = "*" if row.cluster_significant else " "
                print(f"   {mark} {row.method:30s} {row.mean_delta:+.4f} "
                      f"[{row.cluster_ci_low:+.4f}, {row.cluster_ci_high:+.4f}] "
                      f"wins {int(row.wins)}/{int(row.n_targets)}")

    pd.concat(all_ratios, ignore_index=True).to_csv(args.out / "table_frozen_ratios.csv", index=False)
    pd.concat(all_paired, ignore_index=True).to_csv(args.out / "table_frozen_paired.csv", index=False)
    print(f"\nwritten to {args.out}/table_frozen_ratios.csv and {args.out}/table_frozen_paired.csv")


if __name__ == "__main__":
    main()
