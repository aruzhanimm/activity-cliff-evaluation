"""Does the label-free-versus-cliff separation result depend on which predictor is scored?

`audit_ndse_signals.py` scores every signal on one set of predictions, the difficulty
family's Tanimoto SVR, which is the right design for comparing signals. It leaves open the
reviewer question of whether the *conclusion* -- that a label-free axis separates error
better than the cliff label at matched subset size -- is a property of that one predictor.

Here the same contrast is recomputed for every fingerprint-family predictor on the frozen
test partition. The difficulty cell supplies the signal, the fingerprint cell supplies the
predictions, and the two are joined **on the canonical structure**, never on row position;
`audit_join_integrity.py` has already shown the two tables cover the identical molecule set
for all 180 cells, and the join here asserts it again per cell.

Sizing uses the leakage-free non-test cliff fraction, so no test label fixes a group size.
"""
from __future__ import annotations

import argparse
import json
import pathlib

import numpy as np
import pandas as pd

from activity_cliff.audit.audit_ndse_signals import PRIMARY, bootstrap, ratio, top_fraction
from activity_cliff.cluster_statistics import build_clusters, require_cells


def per_cell(frozen: pathlib.Path, fractions: pd.DataFrame) -> pd.DataFrame:
    files = require_cells(str(frozen / "difficulty" / "*/*/*/per_molecule.csv"), 180,
                          "difficulty per-molecule frozen cells")
    key = fractions.set_index(["target", "protocol", "seed"])
    rows = []
    for path in files:
        signal_frame = pd.read_csv(path, usecols=["target", "protocol", "seed", "smiles",
                                                  "cliff_official", PRIMARY])
        target = signal_frame.target.iloc[0]
        protocol = signal_frame.protocol.iloc[0]
        seed = int(signal_frame.seed.iloc[0])
        fraction = float(key.loc[(target, protocol, seed)].frac_restricted)
        signal = signal_frame.set_index("smiles")
        assert signal.index.is_unique

        pred = pd.read_csv(frozen / "fingerprint" / target / protocol / str(seed) /
                           "predictions.csv", usecols=["method", "interval", "smiles",
                                                       "truth", "pred", "cliff"])
        pred = pred[pred.interval == "constant"]
        for method, block in pred.groupby("method"):
            block = block.set_index("smiles")
            assert block.index.is_unique, f"{path}: {method} has repeated structures"
            assert set(block.index) == set(signal.index), \
                f"{target}/{protocol}/{seed}/{method}: molecule sets differ"
            joined = block.join(signal[[PRIMARY, "cliff_official"]], how="left")
            assert joined[PRIMARY].notna().all()
            # The cliff flag must agree between the two families for the same structure.
            assert (joined.cliff.astype(bool) == joined.cliff_official.astype(bool)).all(), \
                f"{target}/{protocol}/{seed}/{method}: cliff labels disagree after the join"
            error = (joined.truth - joined.pred).abs().to_numpy()
            cliff = joined.cliff.to_numpy().astype(bool)
            score = joined[PRIMARY].to_numpy(float)
            rows.append({"target": target, "protocol": protocol, "seed": seed,
                         "method": method, "fraction": fraction,
                         "ratio_cliff": ratio(error, cliff),
                         "ratio_h": ratio(error, top_fraction(score, fraction))})
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", type=pathlib.Path, required=True)
    parser.add_argument("--fractions", type=pathlib.Path,
                        default=pathlib.Path("audit/final_independent/nontest_cliff_fraction.csv"))
    parser.add_argument("--overlap", type=pathlib.Path,
                        default=pathlib.Path("audit/cross_target_overlap.csv"))
    parser.add_argument("--out", type=pathlib.Path,
                        default=pathlib.Path("audit/final_independent"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    cells = per_cell(args.frozen, pd.read_csv(args.fractions))
    cells.to_csv(args.out / "ndse_predictors_per_cell.csv", index=False)
    clusters = build_clusters(args.overlap, sorted(cells.target.unique()))

    rows = []
    for (protocol, method), block in cells.groupby(["protocol", "method"]):
        per_target = block.groupby("target", as_index=False).mean(numeric_only=True).set_index("target")
        series = pd.Series(per_target.index.map(clusters), index=per_target.index)
        stats = bootstrap(per_target.ratio_h - per_target.ratio_cliff, series)
        rows.append({"protocol": protocol, "method": method,
                     "ratio_cliff": float(per_target.ratio_cliff.mean()),
                     "ratio_h": float(per_target.ratio_h.mean()), **stats})
    table = pd.DataFrame(rows)
    table.to_csv(args.out / "ndse_predictor_robustness.csv", index=False)

    print("\n==== label-free minus cliff separation, per predictor "
          "(leakage-free sizing, frozen test) ====")
    for protocol, block in table.groupby("protocol"):
        print(f"\n-- {protocol}")
        for _, r in block.sort_values("mean").iterrows():
            flag = "*" if (r.cluster_ci_low > 0 or r.cluster_ci_high < 0) else " "
            print(f" {flag} {r.method:24s} cliff {r.ratio_cliff:.4f}  h {r.ratio_h:.4f}  "
                  f"delta {r['mean']:+.4f} [{r.cluster_ci_low:+.4f}, {r.cluster_ci_high:+.4f}]  "
                  f"p={r.p_two_sided:.4f}  {int(r.wins)}/{int(r.n_targets)}")
    summary = {"predictors": int(table.method.nunique()),
               "rows": len(table),
               "all_positive": bool((table["mean"] > 0).all()),
               "all_significant": bool(((table.cluster_ci_low > 0) | (table.cluster_ci_high < 0)).all()),
               "n_significant_positive": int((table.cluster_ci_low > 0).sum()),
               "min_delta": float(table["mean"].min()), "max_delta": float(table["mean"].max())}
    (args.out / "ndse_predictor_robustness_summary.json").write_text(json.dumps(summary, indent=2))
    print("\n" + json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
