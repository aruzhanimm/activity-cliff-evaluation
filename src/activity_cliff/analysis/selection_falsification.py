"""An over-identified, falsifiable test of the pure-selection account.

The three-parameter fit in ``selection_theory.py`` matched the observed cliff
fraction, cliff/non-cliff RMSE ratio and overall RMSE using a label-noise level
sigma, a cliff-independent model error sigma_f and a neighbourhood size m. Three
parameters fitted to three numbers is not a test: it cannot fail.

This module removes the freedom. Two of the three parameters are *measured*
rather than fitted, per target:

  m        the mean number of neighbours each molecule has under the benchmark's
           own similarity rule, counted directly from the similarity mask;
  sigma_f  determined by sigma and the measured overall RMSE, since
           RMSE^2 = sigma^2 + sigma_f^2.

That leaves one free parameter, sigma, which is fixed by matching the target's
own cliff fraction. The cliff/non-cliff RMSE ratio is then a *prediction* with no
remaining freedom, and is compared against the measured ratio for that target.
Thirty targets give thirty independent predictions.

The account is falsified if the predicted ratios are systematically wrong, and
supported if they track the measured ones. Agreement would additionally imply a
per-target estimate of assay noise, which can be compared with the published
reproducibility of ChEMBL Ki data (Kramer et al., J. Med. Chem. 55:5165, 2012:
mean error 0.44, median 0.34, standard deviation 0.54 pKi).

Caveats that remain
-------------------
Agreement shows the ratio carries no evidence of discontinuity; it does not prove
that no discontinuity exists. The assumption that model error is independent of
cliff status is the substantive one: if models are intrinsically worse near true
cliffs, the inferred sigma absorbs that and is overstated. The neighbour noise is
also treated as independent across a molecule's neighbours, whereas real
neighbourhoods overlap, which makes the effective selection slightly weaker than
modelled.
"""
from __future__ import annotations

import argparse
import glob
import json
import pathlib

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from scipy.optimize import brentq

from activity_cliff.data.audit_data import FP_CLIFF, generic_framework, levenshtein_similarity, tanimoto_matrix

RDLogger.DisableLog("rdApp.*")
CLIFF_SIMILARITY = 0.9
TAU = 1.0


def measure_neighbourhood(path: pathlib.Path) -> dict:
    """Mean number of neighbours per molecule under the official similarity rule."""
    data = pd.read_csv(path)
    mols = [Chem.MolFromSmiles(s) for s in data.smiles]
    bits = np.stack([FP_CLIFF.GetFingerprintAsNumPy(m) for m in mols]).astype(np.float32)
    mask = tanimoto_matrix(bits) >= CLIFF_SIMILARITY
    del bits
    scaf = np.stack([FP_CLIFF.GetFingerprintAsNumPy(generic_framework(m)) for m in mols]).astype(np.float32)
    mask |= tanimoto_matrix(scaf) >= CLIFF_SIMILARITY
    del scaf
    lev = levenshtein_similarity(list(data.smiles))
    if lev is not None:
        mask |= lev >= CLIFF_SIMILARITY
        del lev
    np.fill_diagonal(mask, False)
    degrees = mask.sum(1)
    return {"target": path.stem, "n_molecules": len(data),
            "mean_neighbours": float(degrees.mean()),
            "median_neighbours": float(np.median(degrees)),
            "share_with_no_neighbour": float((degrees == 0).mean())}


def cliff_fraction_given(sigma: float, m: float, tau: float = TAU,
                         n: int = 200_000, seed: int = 0) -> float:
    """P(at least one of m neighbours differs by more than tau), noise only.

    Non-integer m is handled by mixing the two neighbouring integer sizes, which
    matches the mean degree without pretending every molecule has the same degree.
    """
    low, high = int(np.floor(m)), int(np.ceil(m))
    weight = m - low
    rng = np.random.default_rng(seed)
    e = rng.normal(0.0, sigma, n)
    out = 0.0
    for size, share in ((low, 1 - weight), (high, weight)):
        if share <= 0 or size <= 0:
            continue
        neighbours = rng.normal(0.0, sigma, (n, size))
        out += share * float((np.abs(neighbours - e[:, None]) > tau).any(axis=1).mean())
    if low == 0 and weight == 0:
        return 0.0
    return out


def predict_ratio(sigma: float, sigma_f: float, m: float, tau: float = TAU,
                  n: int = 200_000, seed: int = 1) -> tuple[float, float]:
    """Predicted cliff fraction and cliff/non-cliff RMSE ratio with no free parameters."""
    low, high = int(np.floor(m)), int(np.ceil(m))
    weight = m - low
    rng = np.random.default_rng(seed)
    e = rng.normal(0.0, sigma, n)
    f = rng.normal(0.0, sigma_f, n)
    err = e + f
    # Each molecule is assigned its own degree, drawn so that the mean degree
    # equals the measured value, rather than giving every molecule the same one.
    sizes = np.where(rng.random(n) < weight, high, low)
    is_cliff = np.zeros(n, dtype=bool)
    for size in np.unique(sizes):
        pick = sizes == size
        if size <= 0:
            continue
        neighbours = rng.normal(0.0, sigma, (int(pick.sum()), int(size)))
        is_cliff[pick] = (np.abs(neighbours - e[pick, None]) > tau).any(axis=1)
    if is_cliff.all() or not is_cliff.any():
        return float(is_cliff.mean()), float("nan")
    ratio = np.sqrt((err[is_cliff] ** 2).mean() / (err[~is_cliff] ** 2).mean())
    return float(is_cliff.mean()), float(ratio)


def solve_sigma(target_fraction: float, m: float, rmse_total: float) -> float | None:
    """Noise level reproducing this target's cliff fraction, capped by its RMSE."""
    if m <= 0 or target_fraction <= 0:
        return None
    upper = min(rmse_total * 0.999, 3.0)

    def gap(sigma):
        return cliff_fraction_given(sigma, m, seed=7) - target_fraction

    try:
        if gap(0.02) > 0 or gap(upper) < 0:
            return None
        return float(brentq(gap, 0.02, upper, xtol=5e-3, maxiter=60))
    except (ValueError, RuntimeError):
        return None


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=pathlib.Path, default=pathlib.Path("data"))
    parser.add_argument("--difficulty", default="results_difficulty_dev")
    parser.add_argument("--protocol", default="official")
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("analysis"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 220)

    # ---- measured per-target observables ----
    files = sorted(args.data.glob("CHEMBL*.csv"))
    neighbourhood = pd.DataFrame([measure_neighbourhood(p) for p in files])
    neighbourhood.to_csv(args.out / "measured_neighbourhood_size.csv", index=False)
    print("=== Measured neighbourhood size under the official similarity rule ===")
    print(f"mean over targets of the mean degree  : {neighbourhood.mean_neighbours.mean():.2f}")
    print(f"range                                 : {neighbourhood.mean_neighbours.min():.2f} "
          f"to {neighbourhood.mean_neighbours.max():.2f}")
    print(f"mean share of molecules with no neighbour: {neighbourhood.share_with_no_neighbour.mean():.3f}")

    gaps = sorted(glob.glob(f"{args.difficulty}/*/*/*/dispersion_gap_dev.csv"))
    if not gaps:
        raise SystemExit(f"no difficulty results under {args.difficulty}")
    frame = pd.concat([pd.read_csv(f) for f in gaps], ignore_index=True)
    frame = frame[(frame.stratum == "all") & (frame.protocol == args.protocol)]
    observed = frame.groupby("target", as_index=False).agg(
        rmse_cliff=("rmse_cliff", "mean"), rmse_noncliff=("rmse_noncliff", "mean"),
        n_cliff=("n_cliff", "mean"), n_noncliff=("n_noncliff", "mean"))
    observed["cliff_fraction"] = observed.n_cliff / (observed.n_cliff + observed.n_noncliff)
    observed["observed_ratio"] = observed.rmse_cliff / observed.rmse_noncliff
    observed["rmse_total"] = np.sqrt(observed.cliff_fraction * observed.rmse_cliff ** 2
                                     + (1 - observed.cliff_fraction) * observed.rmse_noncliff ** 2)
    table = observed.merge(neighbourhood[["target", "mean_neighbours"]], on="target")

    rows = []
    for _, row in table.iterrows():
        sigma = solve_sigma(row.cliff_fraction, row.mean_neighbours, row.rmse_total)
        if sigma is None:
            rows.append({**row.to_dict(), "implied_sigma": np.nan, "predicted_ratio": np.nan})
            continue
        sigma_f = float(np.sqrt(max(row.rmse_total ** 2 - sigma ** 2, 1e-9)))
        fraction, ratio = predict_ratio(sigma, sigma_f, row.mean_neighbours)
        rows.append({**row.to_dict(), "implied_sigma": sigma, "implied_sigma_f": sigma_f,
                     "reproduced_fraction": fraction, "predicted_ratio": ratio})
    result = pd.DataFrame(rows)
    result["ratio_residual"] = result.predicted_ratio - result.observed_ratio
    result.to_csv(args.out / f"selection_falsification_{args.protocol}.csv", index=False)

    valid = result.dropna(subset=["predicted_ratio"])
    print(f"\n=== Out-of-sample prediction of the cliff/non-cliff ratio ({args.protocol} split) ===")
    print(f"targets with a solution: {len(valid)} of {len(result)}")
    print(valid[["target", "mean_neighbours", "cliff_fraction", "implied_sigma", "implied_sigma_f",
                 "observed_ratio", "predicted_ratio", "ratio_residual"]].to_string(index=False))
    if len(valid) > 2:
        corr = float(np.corrcoef(valid.observed_ratio, valid.predicted_ratio)[0, 1])
        print(f"\nmean observed ratio  : {valid.observed_ratio.mean():.4f}")
        print(f"mean predicted ratio : {valid.predicted_ratio.mean():.4f}")
        print(f"mean signed residual : {valid.ratio_residual.mean():+.4f}")
        print(f"mean |residual|      : {valid.ratio_residual.abs().mean():.4f}")
        print(f"correlation across targets: {corr:.3f}")
        print(f"\nimplied assay noise sigma: median {valid.implied_sigma.median():.3f}, "
              f"range {valid.implied_sigma.min():.3f} to {valid.implied_sigma.max():.3f} log units")
        print("published ChEMBL Ki reproducibility (Kramer et al. 2012): "
              "mean 0.44, median 0.34, s.d. 0.54 pKi")
    (args.out / "selection_falsification_environment.json").write_text(json.dumps(
        {"numpy": np.__version__, "pandas": pd.__version__, "protocol": args.protocol,
         "tau": TAU, "similarity_threshold": CLIFF_SIMILARITY}, indent=2))


if __name__ == "__main__":
    main()
