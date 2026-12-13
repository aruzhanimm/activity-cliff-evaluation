"""Oracle affine bound: the most a post-hoc recombination of two predictors could gain.

For a global model f and a similarity-weighted local mean mu, fit the best affine combination
a*f + b*mu + c by ordinary least squares *directly on the evaluated subset* -- which no
legitimate method may do, since it reads the labels being scored. The resulting gain upper-bounds
every post-hoc recombination of these two predictors, including every global/local blend and
every residual correction of that form.

Reported per protocol: the percentage of root-mean-square error the oracle removes on the cliff
subset and on its complement. If the two are similar, the attainable gain is not cliff-specific.

Run from the repository root with the package importable.
"""
from __future__ import annotations

import argparse
import glob
import json
from pathlib import Path

import numpy as np
import pandas as pd


def load_cells(pattern: str, base: str, local: str) -> pd.DataFrame:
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


def oracle_gain(block: pd.DataFrame) -> tuple[float, float, float]:
    """RMSE before, RMSE after the oracle affine fit, and the percentage removed."""
    y = block.truth.to_numpy(float)
    design = np.column_stack([block.f.to_numpy(float), block.mu.to_numpy(float),
                              np.ones(len(block))])
    before = float(np.sqrt(np.mean((y - block.f.to_numpy(float)) ** 2)))
    if len(block) <= 3:
        return before, before, 0.0
    coef, *_ = np.linalg.lstsq(design, y, rcond=None)
    after = float(np.sqrt(np.mean((y - design @ coef) ** 2)))
    return before, after, 100.0 * (before - after) / before


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", required=True)
    parser.add_argument("--base", default="Global-selected")
    parser.add_argument("--local", default="KNN")
    parser.add_argument("--out", type=Path, default=Path("."))
    args = parser.parse_args()

    frame = load_cells(args.predictions, args.base, args.local)
    rows = []
    for (target, protocol, seed), cell in frame.groupby(["target", "protocol", "seed"]):
        entry = {"target": target, "protocol": protocol, "seed": int(seed), "n": len(cell)}
        for name, mask in (("cliff", cell.cliff.astype(bool)),
                           ("noncliff", ~cell.cliff.astype(bool)),
                           ("all", np.ones(len(cell), bool))):
            before, after, gain = oracle_gain(cell[mask])
            entry[f"rmse_{name}"] = before
            entry[f"rmse_{name}_oracle"] = after
            entry[f"gain_pct_{name}"] = gain
        rows.append(entry)

    table = pd.DataFrame(rows)
    args.out.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out / "table_affine_oracle_bound.csv", index=False)

    summary = {}
    for protocol, block in table.groupby("protocol"):
        per_target = block.groupby("target").mean(numeric_only=True)
        summary[protocol] = {
            "n_cells": int(len(block)), "n_targets": int(len(per_target)),
            "gain_pct_cliff": round(float(per_target.gain_pct_cliff.mean()), 4),
            "gain_pct_noncliff": round(float(per_target.gain_pct_noncliff.mean()), 4),
            "gain_pct_all": round(float(per_target.gain_pct_all.mean()), 4),
        }
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
