"""Individual models on the 12 common targets, one row each.

Reviewer-motivated (`docs/protocols/REVIEWER_EXTENSION_PROTOCOL.md` §5): the manuscript's graph table mixes
individual models with family bands in the same column. This builds a table where every row is
one predictor, with the same metrics, on the same targets, seeds and partitions.

A naming point the table makes explicit. The closed phase's reference row is `Global-selected`,
which is **not** a model: it is whichever of SVR, random forest and extremely randomised trees had
the lowest validation RMSE on that target. The pure Tanimoto SVR is a separate row. They differ,
so the selection rule picks a non-SVR model on at least one target, and a table that labels
`Global-selected` as "Tanimoto SVR" is mislabelled. Both rows appear here, distinctly named.

Nothing is refitted: this reads the frozen per-cell metrics.

Run:
  python -m activity_cliff.extension.model_comparison \
      --frozen $FROZEN \
      --graph $RESULTS/graph_frozen $RESULTS/graphcliff \
      --subset results/extension/graph_subset.csv --out results/extension
"""
from __future__ import annotations

import argparse
import glob
import pathlib

import numpy as np
import pandas as pd

# what each frozen method name actually is
CLASSICAL = {
    "SVR": ("Tanimoto SVR", "kernel regression, C on validation", "individual model"),
    "RF": ("Random forest", "400 trees, leaf and features on validation", "individual model"),
    "ET": ("Extremely randomised trees", "400 trees, settings on validation", "individual model"),
    "KNN": ("16-neighbour local mean", "similarity-weighted mean of the 16 nearest fitting "
            "molecules", "individual model"),
    "Nearest": ("1-nearest neighbour", "the single most similar fitting molecule",
                "individual model"),
    "Global-selected": ("Validation-selected classical model",
                        "whichever of SVR / RF / ET had the lowest validation RMSE on that "
                        "target - a selection rule, not a model", "selection rule"),
    "Ensemble": ("Classical ensemble", "mean of SVR, RF and ET", "ensemble"),
}
GRAPH = {
    "GINE-ens3": ("GINE", "graph isomorphism network with edge features, 3-seed ensemble",
                  "individual model"),
    "MPNN-ens3": ("MPNN", "message passing neural network, 3-seed ensemble", "individual model"),
    "GraphCliff-ens3": ("GraphCliff", "short-long range gating, authors' architecture, 3-seed "
                        "ensemble", "individual model"),
}
METRICS = ("rmse", "cliff_rmse", "noncliff_rmse")


def load_classical(frozen: pathlib.Path, targets: set) -> pd.DataFrame:
    files = sorted(glob.glob(str(frozen / "fingerprint" / "*/*/*/metrics.csv")))
    if not files:
        raise SystemExit(f"no fingerprint metrics under {frozen}")
    frame = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    frame = frame[(frame.interval == "constant") & frame.target.isin(targets)]
    return frame


def load_graph(folders: list, targets: set) -> pd.DataFrame:
    frames = []
    for folder in folders:
        files = sorted(glob.glob(str(folder / "*/*/*/graph_metrics.csv")))
        if files:
            frames.append(pd.concat([pd.read_csv(f) for f in files], ignore_index=True))
    if not frames:
        raise SystemExit("no graph metrics found")
    frame = pd.concat(frames, ignore_index=True)
    return frame[(frame.interval == "constant") & frame.target.isin(targets)]


def summarise(frame: pd.DataFrame, naming: dict) -> list:
    rows = []
    for (method, protocol), block in frame.groupby(["method", "protocol"]):
        if method not in naming:
            continue
        label, description, kind = naming[method]
        per_target = block.groupby("target")[list(METRICS)].mean()
        if per_target.empty:
            continue
        ratio = block.groupby("target").apply(
            lambda b: float(b.cliff_rmse.mean() / b.noncliff_rmse.mean()), include_groups=False)
        rows.append({
            "model": label, "kind": kind, "frozen_name": method, "protocol": protocol,
            "what_it_is": description,
            "rmse": float(per_target.rmse.mean()),
            "cliff_rmse": float(per_target.cliff_rmse.mean()),
            "noncliff_rmse": float(per_target.noncliff_rmse.mean()),
            "cliff_over_noncliff": float(ratio.mean()),
            "n_targets": int(len(per_target)),
        })
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--frozen", required=True, type=pathlib.Path)
    ap.add_argument("--graph", required=True, nargs="+", type=pathlib.Path)
    ap.add_argument("--subset", required=True, type=pathlib.Path)
    ap.add_argument("--out", required=True, type=pathlib.Path)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    subset = pd.read_csv(args.subset)
    column = "target" if "target" in subset.columns else subset.columns[0]
    targets = set(subset[column])
    print(f"{len(targets)} common targets")

    rows = summarise(load_classical(args.frozen, targets), CLASSICAL)
    rows += summarise(load_graph(args.graph, targets), GRAPH)
    table = pd.DataFrame(rows).sort_values(["protocol", "kind", "cliff_rmse"])
    path = args.out / "model_comparison_12_targets.csv"
    table.to_csv(path, index=False)

    pd.set_option("display.width", 220)
    for protocol, block in table.groupby("protocol"):
        print(f"\n=== {protocol} ===")
        print(block[["model", "kind", "frozen_name", "rmse", "cliff_rmse", "noncliff_rmse",
                     "cliff_over_noncliff", "n_targets"]].to_string(index=False))

    svr = table[(table.frozen_name == "SVR") & (table.protocol == "official")]
    selected = table[(table.frozen_name == "Global-selected") & (table.protocol == "official")]
    if len(svr) and len(selected):
        gap = float(selected.cliff_rmse.iloc[0] - svr.cliff_rmse.iloc[0])
        print(f"\nTanimoto SVR cliff RMSE {svr.cliff_rmse.iloc[0]:.4f} against the "
              f"validation-selected rule's {selected.cliff_rmse.iloc[0]:.4f}: they differ by "
              f"{gap:+.4f}, so the two labels are not interchangeable.")
    print(f"\nwrote {path}")


if __name__ == "__main__":
    main()
