"""Independent re-check of correction H21: how far did the scikit-learn version move the ratio?

Eight fingerprint cells had been reused from a pilot run computed under scikit-learn 1.10.0
inside an evaluation otherwise pinned to 1.9.0. They were recomputed and the originals
quarantined. This script compares the quarantined cells against their replacements and reports,
per cell, the largest and the mean signed change in the cliff/non-cliff ratio across all 22
method-interval rows, together with whether the partition assignment is byte-identical.

The comparison is meaningful only because the splits do not depend on the library version; the
assertion on the merge length and the ``split_identical`` column are what establish that.
"""
from __future__ import annotations

import argparse
import glob
import json
from pathlib import Path

import pandas as pd


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quarantine", required=True, type=Path,
                        help="root of the quarantined pilot cells")
    parser.add_argument("--frozen", required=True, type=Path,
                        help="root of the frozen result cells")
    args = parser.parse_args()

    rows = []
    for old_path in sorted(glob.glob(str(args.quarantine / "*" / "*" / "*" / "metrics.csv"))):
        old = Path(old_path)
        target, protocol, seed = old.parts[-4], old.parts[-3], old.parts[-2]
        new = args.frozen / "fingerprint" / target / protocol / seed / "metrics.csv"
        if not new.exists():
            print("MISSING", new)
            continue

        before, after = pd.read_csv(old), pd.read_csv(new)
        before["ratio"] = before.cliff_rmse / before.noncliff_rmse
        after["ratio"] = after.cliff_rmse / after.noncliff_rmse
        merged = before.merge(after, on=["method", "interval"], suffixes=("_old", "_new"))
        assert len(merged) == 22, f"{target}/{protocol}/{seed}: {len(merged)} rows, expected 22"

        audit_old = json.loads((old.parent / "audit.json").read_text())
        audit_new = json.loads((new.parent / "audit.json").read_text())
        delta = merged.ratio_new - merged.ratio_old
        rows.append({
            "cell": f"{target}/{protocol}/{seed}",
            "sklearn_old": audit_old["sklearn"],
            "sklearn_new": audit_new["sklearn"],
            "max_abs_delta": float(delta.abs().max()),
            "mean_signed_delta": float(delta.mean()),
            "split_identical": bool(pd.read_csv(old.parent / "split.csv")
                                    .equals(pd.read_csv(new.parent / "split.csv"))),
        })

    table = pd.DataFrame(rows)
    print(table.to_string(index=False))
    print(json.dumps({
        "cells": len(table),
        "max_abs_delta_any_cell": float(table.max_abs_delta.max()),
        "mean_signed_delta": float(table.mean_signed_delta.mean()),
        "all_splits_identical": bool(table.split_identical.all()),
        "old_versions": sorted(set(table.sklearn_old)),
        "new_versions": sorted(set(table.sklearn_new)),
    }, indent=2))


if __name__ == "__main__":
    main()
