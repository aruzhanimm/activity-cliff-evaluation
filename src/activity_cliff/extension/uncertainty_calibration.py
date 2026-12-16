"""Is the calibrated sigma a standard deviation, or only an error scale?

Stage 4 maps every raw uncertainty score to pKi units by isotonic regression of the absolute
residual on the score, fitted on the **validation** partition, then multiplies by sqrt(pi/2)
because a half-normal absolute residual satisfies E|e| = sigma sqrt(2/pi).  That rescaling
assumes a Gaussian residual.  Nothing in the simulation tested the assumption, and the
protocol's word "calibrated" was doing more work than the evidence supported.

This script tests it on the saved test-partition predictions only.  Nothing is refitted, no
model is run and no hyperparameter is touched: it reads `screening_signals.csv` out of the
frozen cells and reports, per signal and protocol,

  * the empirical one-sided coverage of the split-conformal lower bound (nominal 1 - alpha),
    which is the quantity split conformal actually guarantees;
  * the share of test molecules inside +/- 1 sigma-hat (0.6827 under a Gaussian), inside
    +/- 2 sigma-hat (0.9545), and the ratio of the realised mean |e| to sigma-hat sqrt(2/pi),
    which is 1.0 exactly when the half-normal rescaling holds;
  * the Spearman correlation between sigma-hat and |e|, which is what a ranking strategy
    consumes and which does not require any distributional assumption at all.

Run:
  python -m activity_cliff.extension.uncertainty_calibration \
      --results $RESULTS/screening --tag moleculeace \
      --out results/extension
"""
from __future__ import annotations

import argparse
import glob
import pathlib

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ALPHA = 0.10            # the simulation's declared conformal level
SIGNALS = ("forest_variance", "local_dispersion", "nn_dissimilarity",
           "local_abs_residual", "learned")
GAUSSIAN_ONE_SIGMA = 0.6826894921370859
GAUSSIAN_TWO_SIGMA = 0.9544997361036416
HALF_NORMAL = np.sqrt(2.0 / np.pi)


def signed_quantiles(path: pathlib.Path | None) -> dict:
    """q from the signed-score construction, per (target, protocol, seed, signal).

    Produced by `signed_conformal_sensitivity.py`. Passing it lets this script report the
    empirical one-sided coverage of the *correctly specified* 90 % bound beside that of the
    two-sided interval's lower edge, which is the comparison the manuscript quotes.
    """
    if path is None or not path.exists():
        return {}
    table = pd.read_csv(path)
    table = table[table.strategy == "lower_bound_one_sided"]
    return {(r.target, r.protocol, int(r.seed), r.signal): float(r.q)
            for r in table.itertuples()}


def load(results: pathlib.Path) -> pd.DataFrame:
    files = sorted(glob.glob(str(results / "*/*/*/screening_signals.csv")))
    if not files:
        raise SystemExit(f"no screening_signals.csv under {results}")
    frame = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    print(f"{len(files)} cells, {len(frame)} test molecules", flush=True)
    return frame[frame.partition == "test"]


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", required=True, type=pathlib.Path)
    ap.add_argument("--out", required=True, type=pathlib.Path)
    ap.add_argument("--tag", default="moleculeace")
    ap.add_argument("--signed", type=pathlib.Path,
                    help="signed_conformal_per_cell_<tag>.csv, to add the one-sided bound")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    frame = load(args.results)
    signed = signed_quantiles(args.signed)
    rows = []
    for (protocol, signal), _ in [((p, s), None) for p in sorted(frame.protocol.unique())
                                  for s in SIGNALS]:
        block = frame[frame.protocol == protocol]
        sigma_col, lower_col = f"sigma_{signal}", f"lower_{signal}"
        if sigma_col not in block.columns:
            continue
        # per target first, so a large target cannot dominate the mean
        per_target = []
        for target, cell in block.groupby("target"):
            e = cell.abs_error.to_numpy()
            s = cell[sigma_col].to_numpy()
            keep = np.isfinite(e) & np.isfinite(s) & (s > 0)
            if keep.sum() < 10:
                continue
            e, s = e[keep], s[keep]
            covered = (cell.potency.to_numpy()[keep] >= cell[lower_col].to_numpy()[keep])
            rho = spearmanr(s, e)
            one_sided = np.nan
            if signed:
                hits, seen = [], 0
                for seed, part in cell[keep].groupby("seed"):
                    q = signed.get((target, protocol, int(seed), signal))
                    if q is None:
                        continue
                    bound = part.prediction.to_numpy() - q * part[sigma_col].to_numpy()
                    hits.append(float(np.mean(part.potency.to_numpy() >= bound)))
                    seen += 1
                if seen:
                    one_sided = float(np.mean(hits))
            per_target.append({
                "lower_bound_coverage": float(covered.mean()),
                "signed_bound_coverage": one_sided,
                "within_1_sigma": float(np.mean(e <= s)),
                "within_2_sigma": float(np.mean(e <= 2.0 * s)),
                "scale_ratio": float(e.mean() / (s.mean() * HALF_NORMAL)),
                "spearman_sigma_vs_abs_error": float(rho.statistic),
            })
        if not per_target:
            continue
        table = pd.DataFrame(per_target)
        rows.append({
            "protocol": protocol, "signal": signal, "n_targets": len(table),
            "nominal_lower_bound_coverage": 1.0 - ALPHA,
            "lower_bound_coverage": table.lower_bound_coverage.mean(),
            "signed_bound_coverage": table.signed_bound_coverage.mean(),
            "nominal_within_1_sigma": GAUSSIAN_ONE_SIGMA,
            "within_1_sigma": table.within_1_sigma.mean(),
            "nominal_within_2_sigma": GAUSSIAN_TWO_SIGMA,
            "within_2_sigma": table.within_2_sigma.mean(),
            "scale_ratio_mean_abs_error_over_expected": table.scale_ratio.mean(),
            "spearman_sigma_vs_abs_error": table.spearman_sigma_vs_abs_error.mean(),
        })

    out = pd.DataFrame(rows)
    path = args.out / f"screening_sigma_calibration_{args.tag}.csv"
    out.to_csv(path, index=False)
    pd.set_option("display.width", 220)
    print(out.to_string(index=False))
    print(f"\nwrote {path}")


if __name__ == "__main__":
    main()
