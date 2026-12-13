"""NDSE rebuilt without label-dependent sizing, and benchmarked against every other
prospective difficulty signal the project already computes.

Three objections from the final independent audit are answered here in one pass, because
they all read the same 180 frozen difficulty cells and must use identical predictions.

**Sizing.** `ndse_analysis.non_test_cliff_fraction` takes the hard-subset size from the mean
of the published `cliff_mol` column over non-test molecules. The published label of a
non-test molecule is switched on by *any* cliff partner in the whole dataset, test molecules
included, so that fraction is a function of test activities
(`audit_cliff_label_leakage.py` measures the dependency). Three sizing rules are therefore
compared side by side:

* ``cliff_observed``      -- the test set's own cliff fraction. Uses test labels directly.
* ``nontest_published``   -- what the previous prospective arm used. Indirectly uses them.
* ``nontest_restricted``  -- cliff labels recomputed inside the non-test subset alone, so no
  test activity can reach the number. This is the leakage-free prospective sizing.
* ``fixed_*``             -- fractions fixed a priori, independent of every label.

**Signal comparison.** At one fixed sizing rule, with one fixed set of predictions, each
candidate difficulty signal is given exactly the same group size, and the resulting
hard/easy RMSE ratio is compared against the cliff ratio and head to head against the
k = 16 neighbourhood dispersion that defines NDSE.

**Multiplicity and dependence.** Targets are averaged over seeds, then resampled as whole
shared-molecule clusters, so the 103 target pairs that share compounds cannot inflate
precision. Two-sided p-values are read off the same cluster-bootstrap distribution and
corrected across the signal family by Holm and by Benjamini-Hochberg.

Status: this is a **post-hoc audit analysis**, not a pre-registered endpoint. It re-tests an
already-published direction under a stricter definition of prospectivity; it introduces no
new model and refits nothing.
"""
from __future__ import annotations

import argparse
import json
import pathlib

import numpy as np
import pandas as pd

from activity_cliff.cluster_statistics import build_clusters, require_cells

# (column, orientation, label-free with respect to the evaluated molecule's own activity)
# Orientation is fixed by the signal's meaning, not by any fit: a similarity signal says a
# molecule is hard when similarity is *low*, everything else when the quantity is high.
SIGNALS: tuple[tuple[str, float, bool], ...] = (
    ("local_dispersion_16", +1.0, True),
    ("local_dispersion_5", +1.0, True),
    ("local_dispersion_50", +1.0, True),
    ("local_range_16", +1.0, True),
    ("local_abs_residual_5", +1.0, True),
    ("local_abs_residual_16", +1.0, True),
    ("local_abs_residual_50", +1.0, True),
    ("forest_variance", +1.0, True),
    ("predicted_abs_error", +1.0, True),
    ("nn_similarity", -1.0, True),
    ("mean_similarity_5", -1.0, True),
    ("mean_similarity_16", -1.0, True),
    ("mean_similarity_50", -1.0, True),
    ("local_cliff_density_5", +1.0, True),
    ("local_cliff_density_16", +1.0, True),
    ("abs_prediction_minus_local_mean", +1.0, True),
    # Oracle reference: it reads the evaluated label, so it bounds what any prospective
    # signal could reach on this axis. Never quoted as a usable signal.
    ("abs_deviation_from_local_mean", +1.0, False),
)
PRIMARY = "local_dispersion_16"
FIXED_FRACTIONS = (0.20, 0.25, 1.0 / 3.0, 0.50)


def ratio(error: np.ndarray, hard: np.ndarray) -> float:
    if hard.all() or not hard.any():
        return np.nan
    return float(np.sqrt((error[hard] ** 2).mean()) / np.sqrt((error[~hard] ** 2).mean()))


def top_fraction(score: np.ndarray, fraction: float) -> np.ndarray:
    """Highest-scoring ceil(fraction*n) molecules; identical rule for every signal."""
    n = len(score)
    k = int(np.ceil(fraction * n))
    k = min(max(k, 1), n - 1) if n > 1 else n
    mask = np.zeros(n, dtype=bool)
    mask[np.argsort(-score, kind="stable")[:k]] = True
    return mask


def sizing_rules(cliff: np.ndarray, published: float, restricted: float) -> dict:
    rules = {"cliff_observed": float(cliff.mean()),
             "nontest_published": published,
             "nontest_restricted": restricted}
    rules.update({f"fixed_{f:.4f}": f for f in FIXED_FRACTIONS})
    return rules


def per_cell(frozen: pathlib.Path, fractions: pd.DataFrame) -> pd.DataFrame:
    files = require_cells(str(frozen / "difficulty" / "*/*/*/per_molecule.csv"), 180,
                          "difficulty per-molecule frozen cells")
    key = fractions.set_index(["target", "protocol", "seed"])
    rows = []
    for path in files:
        frame = pd.read_csv(path)
        target = frame.target.iloc[0]
        protocol = frame.protocol.iloc[0]
        seed = int(frame.seed.iloc[0])
        assert set(frame.partition) == {"test"}, f"{path}: not the test partition"
        frame["abs_prediction_minus_local_mean"] = frame.prediction_minus_local_mean.abs()
        frame["abs_deviation_from_local_mean"] = frame.deviation_from_local_mean.abs()
        error = frame.abs_error.to_numpy()
        cliff = frame.cliff_official.to_numpy().astype(bool)
        row = key.loc[(target, protocol, seed)]
        rules = sizing_rules(cliff, float(row.frac_published_nontest), float(row.frac_restricted))
        entry = {"target": target, "protocol": protocol, "seed": seed, "n_test": len(frame),
                 "ratio_cliff": ratio(error, cliff)}
        entry.update({f"frac_{name}": value for name, value in rules.items()})
        for column, orientation, _ in SIGNALS:
            score = orientation * frame[column].to_numpy(float)
            for name, fraction in rules.items():
                hard = top_fraction(score, fraction)
                entry[f"ratio::{column}::{name}"] = ratio(error, hard)
                if column == PRIMARY:
                    entry[f"overlap::{name}"] = float(cliff[hard].mean())
        rows.append(entry)
    return pd.DataFrame(rows)


def bootstrap(values: pd.Series, clusters: pd.Series, n: int = 20000, seed: int = 42) -> dict:
    """Size-weighted cluster bootstrap with a two-sided p-value from the same draws."""
    frame = pd.DataFrame({"value": values, "cluster": clusters}).dropna()
    rng = np.random.default_rng(seed)
    groups = frame.groupby("cluster").value.agg(["sum", "count"])
    k = len(groups)
    sampled = rng.integers(k, size=(n, k))
    draws = groups["sum"].to_numpy()[sampled].sum(1) / groups["count"].to_numpy()[sampled].sum(1)
    tail = min((draws <= 0).mean(), (draws >= 0).mean())
    return {"mean": float(frame.value.mean()), "n_targets": int(len(frame)), "n_clusters": k,
            "cluster_ci_low": float(np.quantile(draws, 0.025)),
            "cluster_ci_high": float(np.quantile(draws, 0.975)),
            "p_two_sided": float(min(1.0, 2 * tail)),
            "wins": int((frame.value > 0).sum())}


def holm(p: np.ndarray) -> np.ndarray:
    order = np.argsort(p)
    m = len(p)
    adjusted = np.empty(m)
    running = 0.0
    for rank, idx in enumerate(order):
        running = max(running, (m - rank) * p[idx])
        adjusted[idx] = min(1.0, running)
    return adjusted


def benjamini_hochberg(p: np.ndarray) -> np.ndarray:
    order = np.argsort(p)
    m = len(p)
    adjusted = np.empty(m)
    running = 1.0
    for rank in range(m - 1, -1, -1):
        idx = order[rank]
        running = min(running, m * p[idx] / (rank + 1))
        adjusted[idx] = min(1.0, running)
    return adjusted


def summarise(cells: pd.DataFrame, clusters: dict, sizing_for_signals: tuple[str, ...]
              ) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Sizing sensitivity for the primary signal, and the full signal comparison."""
    sizing_rows, signal_rows = [], []
    for protocol, block in cells.groupby("protocol"):
        per_target = block.groupby("target", as_index=False).mean(numeric_only=True).set_index("target")
        series = pd.Series(per_target.index.map(clusters), index=per_target.index)
        rules = [c[len("frac_"):] for c in per_target.columns if c.startswith("frac_")]

        for name in rules:
            delta = per_target[f"ratio::{PRIMARY}::{name}"] - per_target.ratio_cliff
            sizing_rows.append({
                "protocol": protocol, "signal": PRIMARY, "sizing": name,
                "mean_fraction": float(per_target[f"frac_{name}"].mean()),
                "ratio_signal": float(per_target[f"ratio::{PRIMARY}::{name}"].mean()),
                "ratio_cliff": float(per_target.ratio_cliff.mean()),
                "uses_test_labels_for_sizing": name in ("cliff_observed", "nontest_published"),
                "sizing_leakage": {"cliff_observed": "direct",
                                   "nontest_published": "indirect"}.get(name, "none"),
                "overlap_with_cliff_subset": float(per_target[f"overlap::{name}"].mean()),
                **bootstrap(delta, series)})

        for sizing in sizing_for_signals:
            stats = []
            for column, orientation, label_free in SIGNALS:
                value = per_target[f"ratio::{column}::{sizing}"]
                vs_cliff = bootstrap(value - per_target.ratio_cliff, series)
                vs_primary = bootstrap(per_target[f"ratio::{PRIMARY}::{sizing}"] - value, series)
                stats.append({
                    "protocol": protocol, "sizing": sizing, "signal": column,
                    "orientation": orientation, "label_free": label_free,
                    "ratio_mean": float(value.mean()),
                    "vs_cliff_delta": vs_cliff["mean"],
                    "vs_cliff_ci_low": vs_cliff["cluster_ci_low"],
                    "vs_cliff_ci_high": vs_cliff["cluster_ci_high"],
                    "vs_cliff_p": vs_cliff["p_two_sided"],
                    "vs_cliff_wins": vs_cliff["wins"],
                    "ndse_minus_signal": vs_primary["mean"],
                    "ndse_minus_signal_ci_low": vs_primary["cluster_ci_low"],
                    "ndse_minus_signal_ci_high": vs_primary["cluster_ci_high"],
                    "ndse_minus_signal_p": vs_primary["p_two_sided"],
                    "n_targets": vs_cliff["n_targets"], "n_clusters": vs_cliff["n_clusters"]})
            table = pd.DataFrame(stats)
            # Multiplicity is corrected inside the family of label-free signals, which is the
            # family the question is asked over. The oracle row is excluded from the family.
            family = table.label_free.to_numpy()
            for prefix in ("vs_cliff", "ndse_minus_signal"):
                p = table[f"{prefix}_p"].to_numpy().copy()
                adj_holm = np.full(len(p), np.nan)
                adj_bh = np.full(len(p), np.nan)
                adj_holm[family] = holm(p[family])
                adj_bh[family] = benjamini_hochberg(p[family])
                table[f"{prefix}_p_holm"] = adj_holm
                table[f"{prefix}_p_bh"] = adj_bh
            signal_rows.append(table)
    return pd.DataFrame(sizing_rows), pd.concat(signal_rows, ignore_index=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", type=pathlib.Path, required=True)
    parser.add_argument("--fractions", type=pathlib.Path,
                        default=pathlib.Path("audit/final_independent/nontest_cliff_fraction.csv"))
    parser.add_argument("--overlap", type=pathlib.Path,
                        default=pathlib.Path("audit/cross_target_overlap.csv"))
    parser.add_argument("--out", type=pathlib.Path,
                        default=pathlib.Path("audit/final_independent"))
    parser.add_argument("--sizing", nargs="+",
                        default=["nontest_restricted", "fixed_0.2500", "cliff_observed"])
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    fractions = pd.read_csv(args.fractions)
    cells = per_cell(args.frozen, fractions)
    cells.to_csv(args.out / "ndse_signals_per_cell.csv", index=False)

    clusters = build_clusters(args.overlap, sorted(cells.target.unique()))
    sizing_table, signal_table = summarise(cells, clusters, tuple(args.sizing))
    sizing_table.to_csv(args.out / "ndse_sizing_sensitivity.csv", index=False)
    signal_table.to_csv(args.out / "ndse_signal_comparison.csv", index=False)

    print("\n================ SIZING SENSITIVITY (signal = %s) ================" % PRIMARY)
    for protocol, block in sizing_table.groupby("protocol"):
        print(f"\n-- {protocol}: cliff ratio {block.ratio_cliff.iloc[0]:.4f}")
        for _, r in block.iterrows():
            print(f"   {r.sizing:20s} frac={r.mean_fraction:.4f}  ratio={r.ratio_signal:.4f}  "
                  f"delta={r['mean']:+.4f} [{r.cluster_ci_low:+.4f}, {r.cluster_ci_high:+.4f}]  "
                  f"p={r.p_two_sided:.4f}  leakage={r.sizing_leakage}")

    print("\n================ SIGNAL COMPARISON ================")
    for (protocol, sizing), block in signal_table.groupby(["protocol", "sizing"]):
        print(f"\n-- {protocol}, sizing {sizing}")
        print(f"   {'signal':34s} {'ratio':>7s} {'vs cliff':>9s} {'p_holm':>8s} "
              f"{'NDSE-signal':>12s} {'p_holm':>8s}")
        for _, r in block.sort_values("ratio_mean", ascending=False).iterrows():
            tag = "" if r.label_free else "  [ORACLE]"
            print(f"   {r.signal:34s} {r.ratio_mean:7.4f} {r.vs_cliff_delta:+9.4f} "
                  f"{r.vs_cliff_p_holm:8.4f} {r.ndse_minus_signal:+12.4f} "
                  f"{r.ndse_minus_signal_p_holm:8.4f}{tag}")

    (args.out / "ndse_signals_environment.json").write_text(json.dumps(
        {"numpy": np.__version__, "pandas": pd.__version__,
         "n_cells": int(len(cells)), "signals": [s[0] for s in SIGNALS],
         "primary": PRIMARY, "fixed_fractions": list(FIXED_FRACTIONS)}, indent=2))
    print(f"\nwritten to {args.out}")


if __name__ == "__main__":
    main()
