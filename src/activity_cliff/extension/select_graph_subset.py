"""The pre-declared fallback subset of targets for Stage 3, chosen from data properties
alone and written before any graph test result exists.

`docs/protocols/EXTENSION_PROTOCOL.md` §4.3 fixes the rule: order the targets by compound count, split
into three terciles, and inside each tercile take the two targets nearest that tercile's
median cliff fraction and the two furthest from it. Compound count and cliff fraction are
properties of the benchmark files; no error, no prediction and no model enters.

Taking both the nearest and the furthest keeps the subset from being a set of typical
targets only: the extremes are where a claim about the whole panel is most likely to
break.

Run before any graph cell:
  python -m activity_cliff.extension.select_graph_subset \
      --data data --out results/extension/graph_subset.csv
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import time

import numpy as np
import pandas as pd


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True, type=pathlib.Path)
    ap.add_argument("--out", required=True, type=pathlib.Path)
    ap.add_argument("--per-tercile-near", type=int, default=2)
    ap.add_argument("--per-tercile-far", type=int, default=2)
    args = ap.parse_args()

    rows = []
    for path in sorted(p for p in args.data.glob("CHEMBL*.csv") if not p.name.startswith(".")):
        d = pd.read_csv(path)
        rows.append({
            "target": path.stem, "n": len(d),
            "cliff_fraction": float(pd.to_numeric(d.cliff_mol).mean()),
            "n_test": int((d.split.astype(str).str.lower() == "test").sum()),
            "data_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        })
    frame = pd.DataFrame(rows).sort_values("n").reset_index(drop=True)
    if frame.empty:
        raise SystemExit(f"no targets under {args.data}")

    frame["tercile"] = pd.qcut(frame.n.rank(method="first"), 3, labels=["small", "medium", "large"])
    picks = []
    for tercile, group in frame.groupby("tercile", observed=True):
        median = float(group.cliff_fraction.median())
        order = group.assign(distance=(group.cliff_fraction - median).abs()).sort_values(
            ["distance", "target"])
        near = order.head(args.per_tercile_near).assign(role="near_median")
        far = order.tail(args.per_tercile_far).iloc[::-1].assign(role="far_from_median")
        picks.append(pd.concat([near, far]).assign(tercile_median_cliff_fraction=median))
    subset = pd.concat(picks, ignore_index=True).drop_duplicates("target")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    subset.to_csv(args.out, index=False)
    meta = args.out.with_suffix(".json")
    meta.write_text(json.dumps({
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "rule": "terciles of compound count; per tercile the 2 targets nearest and the 2 "
                "furthest from that tercile's median cliff fraction",
        "n_candidates": len(frame), "n_selected": len(subset),
        "selected": sorted(subset.target),
        "inputs_sha256": {r.target: r.data_sha256 for r in frame.itertuples()},
    }, indent=2))
    print(subset[["target", "tercile", "n", "n_test", "cliff_fraction", "role"]].to_string(index=False))
    print(f"\n{len(subset)} targets selected, written to {args.out}")


if __name__ == "__main__":
    main()
