"""Read out Stage 3: do the project's results hold for graph neural networks?

Consumes the cells `run_extension_graph.py` wrote and the frozen MoleculeACE cells the
fingerprint families already produced. Nothing is refitted and no configuration is chosen.

  G1  Is the cliff/non-cliff ratio of GINE and MPNN inside the band the fingerprint-family
      predictors occupy?  Band and per-method ratios, frozen test partition.
  G2  Does the matched-size comparison hold when the scored predictions come from a graph
      model?  The label-free signals are taken from the frozen difficulty cells, the errors
      from the graph predictions, joined on canonical SMILES within a cell.
  G3  Do graph models beat the kernel baseline at equal fitting data?  Paired per-target
      cliff RMSE against the validation-selected fingerprint model, same cells.

All comparisons are restricted to the cells that exist for **both** families, so a target
present for one and absent for the other cannot shift a mean.

Run:
  .venv/bin/python -I activity_cliff/extension/stage3_readout.py \
      --graph $RESULTS/graph_frozen \
      --frozen $FROZEN \
      --subset results/extension/graph_subset.csv \
      --overlap audit/cross_target_overlap.csv --out results/extension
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

from activity_cliff.audit.audit_ndse_signals import PRIMARY, SIGNALS, bootstrap, ratio, top_fraction
from activity_cliff.cluster_statistics import build_clusters

REFERENCE = "Global-selected"   # the validation-selected fingerprint model
LOCAL = "KNN"


def load_graph(folders: list[pathlib.Path]) -> tuple[pd.DataFrame, dict]:
    """Every graph cell, from one or more result roots, tagged with the root it came from."""
    frames, origin = [], {}
    for folder in folders:
        files = sorted(glob.glob(str(folder / "*/*/*/graph_metrics.csv")))
        if not files:
            print(f"  (no cells under {folder})", flush=True)
            continue
        block = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
        block["source"] = folder.name
        frames.append(block)
        for method in block.method.unique():
            origin[method] = folder.name
    if not frames:
        raise SystemExit(f"no graph cells under {folders}")
    frame = pd.concat(frames, ignore_index=True)
    return frame[frame.interval == "constant"].copy(), origin


def load_fingerprint(folder: pathlib.Path) -> pd.DataFrame:
    files = sorted(glob.glob(str(folder / "fingerprint" / "*/*/*/metrics.csv")))
    frame = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    return frame[frame.interval == "constant"].copy()


def g2_cells(graph_folders: list[pathlib.Path], frozen: pathlib.Path, cells: set[tuple],
             sizing_fractions: dict) -> pd.DataFrame:
    """The matched-size comparison, with the error coming from a graph model."""
    rows = []
    for target, protocol, seed in sorted(cells):
        signal_path = frozen / "difficulty" / target / protocol / str(seed) / "per_molecule.csv"
        prediction_paths = [folder / target / protocol / str(seed) / "predictions.csv.gz"
                            for folder in graph_folders]
        prediction_paths = [q for q in prediction_paths if q.exists()]
        if not (signal_path.exists() and prediction_paths):
            continue
        signals = pd.read_csv(signal_path)
        signals["abs_prediction_minus_local_mean"] = signals.prediction_minus_local_mean.abs()
        signals["abs_deviation_from_local_mean"] = signals.deviation_from_local_mean.abs()
        predictions = pd.concat([pd.read_csv(q) for q in prediction_paths], ignore_index=True)
        predictions = predictions[predictions.interval == "constant"]
        fraction = sizing_fractions.get((target, protocol, seed))
        if fraction is None:
            continue
        for method, block in predictions.groupby("method"):
            merged = signals.merge(block[["smiles", "truth", "pred"]], on="smiles", how="inner")
            if len(merged) != len(signals):
                raise SystemExit(f"{target}/{protocol}/{seed}/{method}: joined "
                                 f"{len(merged)} of {len(signals)} molecules")
            if not np.allclose(merged.y, merged.truth, atol=1e-9):
                raise SystemExit(f"{target}/{protocol}/{seed}/{method}: labels disagree")
            error = np.abs(merged.truth - merged.pred).to_numpy()
            cliff = merged.cliff_official.to_numpy().astype(bool)
            entry = {"target": target, "protocol": protocol, "seed": seed, "method": method,
                     "n_test": len(merged), "ratio_cliff": ratio(error, cliff),
                     "cliff_rmse": float(np.sqrt((error[cliff] ** 2).mean())),
                     "rmse": float(np.sqrt((error ** 2).mean())), "fraction": fraction}
            for column, orientation, label_free in SIGNALS:
                if not label_free:
                    continue
                hard = top_fraction(orientation * merged[column].to_numpy(float), fraction)
                entry[f"ratio::{column}"] = ratio(error, hard)
            rows.append(entry)
    return pd.DataFrame(rows)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--graph", required=True, nargs="+", type=pathlib.Path,
                    help="one or more result roots; the GraphCliff arm is a second root")
    ap.add_argument("--frozen", required=True, type=pathlib.Path)
    ap.add_argument("--subset", type=pathlib.Path)
    ap.add_argument("--overlap", type=pathlib.Path)
    ap.add_argument("--out", required=True, type=pathlib.Path)
    ap.add_argument("--fractions", type=pathlib.Path,
                    default=pathlib.Path("audit/final_independent/nontest_cliff_fraction.csv"))
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    graph, origin = load_graph(args.graph)
    fingerprint = load_fingerprint(args.frozen)
    subset = (set(pd.read_csv(args.subset).target) if args.subset and args.subset.exists()
              else set(graph.target))

    graph_cells = set(map(tuple, graph[["target", "protocol", "seed"]].drop_duplicates().values))
    fp_cells = set(map(tuple, fingerprint[["target", "protocol", "seed"]].drop_duplicates().values))
    shared = graph_cells & fp_cells
    in_subset = {c for c in shared if c[0] in subset}
    print(f"graph cells {len(graph_cells)}, fingerprint cells {len(fp_cells)}, "
          f"shared {len(shared)}, inside the declared subset {len(in_subset)}", flush=True)

    graph = graph[graph.apply(lambda r: (r.target, r.protocol, r.seed) in in_subset, axis=1)]
    fingerprint = fingerprint[fingerprint.apply(
        lambda r: (r.target, r.protocol, r.seed) in in_subset, axis=1)]
    for frame in (graph, fingerprint):
        frame["ratio"] = frame.cliff_rmse / frame.noncliff_rmse

    targets = sorted({c[0] for c in in_subset})
    clusters = (build_clusters(args.overlap, targets) if args.overlap
                else {t: t for t in targets})

    # ---- G1: the band ----------------------------------------------------
    def family_of(method: str) -> str:
        return "graphcliff" if method.startswith("GraphCliff") else "graph"

    band = []
    for family, frame in (("graph", graph), ("fingerprint", fingerprint)):
        for protocol, block in frame.groupby("protocol"):
            per_target = block.pivot_table(index="target", columns="method", values="ratio",
                                           aggfunc="mean")
            cliff_rmse = block.pivot_table(index="target", columns="method",
                                           values="cliff_rmse", aggfunc="mean")
            for method in per_target.columns:
                tag = family_of(method) if family == "graph" else family
                band.append({"family": tag, "protocol": protocol, "method": method,
                             "ratio_mean": float(per_target[method].mean()),
                             "cliff_rmse_mean": float(cliff_rmse[method].mean()),
                             "n_targets": int(per_target[method].notna().sum())})
    band = pd.DataFrame(band)
    band.to_csv(args.out / "graph_ratio_band.csv", index=False)

    # ---- G3: paired cliff RMSE against the kernel baseline ---------------
    paired = []
    for protocol in sorted(set(graph.protocol)):
        reference = (fingerprint[(fingerprint.protocol == protocol)
                                 & (fingerprint.method == REFERENCE)]
                     .groupby("target").cliff_rmse.mean())
        local = (fingerprint[(fingerprint.protocol == protocol)
                             & (fingerprint.method == LOCAL)]
                 .groupby("target").cliff_rmse.mean())
        for method, block in graph[graph.protocol == protocol].groupby("method"):
            values = block.groupby("target").cliff_rmse.mean()
            for name, baseline in (("vs_kernel_SVR", reference), ("vs_local_mean", local)):
                delta = (values - baseline).dropna()
                if len(delta) < 2:
                    continue
                stats = bootstrap(delta, pd.Series(delta.index.map(clusters), index=delta.index))
                paired.append({"protocol": protocol, "method": method, "comparison": name,
                               "graph_cliff_rmse": float(values.mean()),
                               "baseline_cliff_rmse": float(baseline.reindex(delta.index).mean()),
                               **stats})
    paired = pd.DataFrame(paired)
    paired.to_csv(args.out / "graph_paired_cliff_rmse.csv", index=False)

    # ---- G2: the matched-size comparison on graph predictions ------------
    fractions = {}
    if args.fractions.exists():
        table = pd.read_csv(args.fractions)
        fractions = {(r.target, r.protocol, int(r.seed)): float(r.frac_restricted)
                     for r in table.itertuples()}
    g2 = g2_cells(args.graph, args.frozen, in_subset, fractions)
    g2.to_csv(args.out / "graph_ndse_per_cell.csv", index=False)

    g2_rows = []
    if len(g2):
        for (protocol, method), block in g2.groupby(["protocol", "method"]):
            per_target = block.groupby("target").mean(numeric_only=True)
            series = pd.Series(per_target.index.map(clusters), index=per_target.index)
            delta = per_target[f"ratio::{PRIMARY}"] - per_target.ratio_cliff
            g2_rows.append({"protocol": protocol, "method": method, "signal": PRIMARY,
                            "ratio_cliff": float(per_target.ratio_cliff.mean()),
                            "ratio_signal": float(per_target[f"ratio::{PRIMARY}"].mean()),
                            **bootstrap(delta, series)})
    g2_summary = pd.DataFrame(g2_rows)
    g2_summary.to_csv(args.out / "graph_ndse_summary.csv", index=False)

    (args.out / "graph_readout_summary.json").write_text(json.dumps({
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "graph_cells": len(graph_cells), "shared_cells": len(shared),
        "cells_used": len(in_subset), "targets": targets,
        "n_clusters": len(set(clusters.values())),
        "method_origin": origin,
    }, indent=2))

    print("\n=== G1: cliff / non-cliff ratio band ===")
    for (family, protocol), block in band.groupby(["family", "protocol"]):
        order = block.sort_values("ratio_mean")
        print(f"  {family:<12}{protocol:<10} {order.ratio_mean.min():.4f} "
              f"({order.method.iloc[0]}) to {order.ratio_mean.max():.4f} "
              f"({order.method.iloc[-1]}), width {order.ratio_mean.max()-order.ratio_mean.min():.4f}")
    print("\n  graph methods in detail")
    print(band[band.family == "graph"].sort_values(["protocol", "ratio_mean"])[
        ["protocol", "method", "ratio_mean", "cliff_rmse_mean", "n_targets"]].to_string(index=False))

    print("\n=== G3: graph cliff RMSE minus the baseline's ===")
    if len(paired):
        print(paired[["protocol", "method", "comparison", "graph_cliff_rmse",
                      "baseline_cliff_rmse", "mean", "cluster_ci_low", "cluster_ci_high",
                      "n_targets"]].to_string(index=False))

    print("\n=== G2: matched-size comparison with graph predictions ===")
    if len(g2_summary):
        print(g2_summary[["protocol", "method", "ratio_cliff", "ratio_signal", "mean",
                          "cluster_ci_low", "cluster_ci_high", "n_targets",
                          "n_clusters"]].to_string(index=False))


if __name__ == "__main__":
    main()
