"""Pre-registered claim N1 of PROTOCOL_NDSE: does error increase monotonically across h quartiles?

Reads the per-molecule tables of the 180 difficulty cells of the frozen evaluation, splits each
cell's test molecules into quartiles of the neighbourhood-dispersion signal, and reports the
macro root-mean-square error of every quartile per protocol, whether the sequence is monotone,
the fourth-to-first ratio, and how many individual targets are monotone on their own.

The signal is ranked before binning (``rank(method="first")``) so that ties are split
deterministically and the four groups are of equal size.
"""
from __future__ import annotations

import argparse
import glob
import json
from pathlib import Path

import numpy as np
import pandas as pd

SIGNAL = "local_dispersion_16"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", required=True, type=Path,
                        help="root of the frozen result cells")
    parser.add_argument("--out", required=True, type=Path,
                        help="directory the per-cell table is written to")
    args = parser.parse_args()

    pattern = str(args.frozen / "difficulty" / "*" / "*" / "*" / "per_molecule.csv")
    rows = []
    for path in sorted(glob.glob(pattern)):
        frame = pd.read_csv(path, usecols=["target", "protocol", "seed", "abs_error", SIGNAL])
        error = frame.abs_error.to_numpy()
        signal = frame[SIGNAL].to_numpy(float)
        quartile = pd.qcut(pd.Series(signal).rank(method="first"), 4, labels=False).to_numpy()
        entry = {"target": frame.target.iloc[0], "protocol": frame.protocol.iloc[0],
                 "seed": int(frame.seed.iloc[0])}
        for k in range(4):
            entry[f"rmse_q{k + 1}"] = float(np.sqrt((error[quartile == k] ** 2).mean()))
            entry[f"n_q{k + 1}"] = int((quartile == k).sum())
        rows.append(entry)

    table = pd.DataFrame(rows)
    assert len(table) == 180, f"expected 180 difficulty cells, found {len(table)}"

    summary = {}
    for protocol, block in table.groupby("protocol"):
        per_target = block.groupby("target").mean(numeric_only=True)
        macro = [float(per_target[f"rmse_q{k}"].mean()) for k in range(1, 5)]
        columns = [f"rmse_q{k}" for k in range(1, 5)]
        monotone_targets = int(sum(all(a <= b for a, b in zip(row, row[1:]))
                                   for row in per_target[columns].to_numpy()))
        summary[protocol] = {
            "macro_quartile_rmse": [round(v, 4) for v in macro],
            "macro_monotone": bool(all(a <= b for a, b in zip(macro, macro[1:]))),
            "q4_over_q1": round(macro[3] / macro[0], 4),
            "targets_monotone": monotone_targets,
            "n_targets": int(len(per_target)),
        }

    args.out.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out / "ndse_quartile_monotonicity.csv", index=False)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
