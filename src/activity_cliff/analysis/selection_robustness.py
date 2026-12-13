"""How much does the inferred noise level depend on the simulation's assumptions?

The falsification test infers a label-noise level sigma from the cliff fraction,
with the neighbourhood size measured and the model error fixed by the observed
RMSE, and then predicts the cliff/non-cliff ratio. That inference rests on four
assumptions, each of which is questionable:

  normality          label noise is Gaussian. Public bioactivity error is known to
                     be heavy-tailed: Kramer et al. report a mean error of 0.44 pKi
                     with a standard deviation of 0.54, and later work finds 13% of
                     cross-source pairs differing by more than one log unit, which a
                     Gaussian of that width would not produce.
  independence       a molecule's neighbours carry independent noise. Real
                     neighbourhoods overlap, so neighbour errors are correlated and
                     the selection is weaker than modelled.
  homoscedasticity   every molecule has the same noise level. Assay quality varies.
  cliff-independent  the model's own error does not depend on cliff status. This is
  model error        the substantive assumption, and it is measurably false: cliff
                     molecules sit closer to the training set (nearest-neighbour
                     similarity 0.778 against 0.697), so their model error should be
                     lower, which compresses the ratio.

Each assumption is relaxed in turn and the inference repeated. The question is not
whether the model is exactly right — it is not — but whether the inferred noise
level stays in a narrow range, and whether the direction of the prediction error
changes.
"""
from __future__ import annotations

import argparse
import json
import pathlib

import numpy as np
import pandas as pd
from scipy.optimize import brentq

TAU = 1.0


def draw_noise(rng, kind: str, sigma: float, size) -> np.ndarray:
    """Noise with standard deviation sigma, in several shapes."""
    if kind == "normal":
        return rng.normal(0.0, sigma, size)
    if kind.startswith("t"):
        df = int(kind[1:])
        raw = rng.standard_t(df, size)
        return raw * sigma / np.sqrt(df / (df - 2.0))        # rescale to sd = sigma
    if kind == "mixture":
        # 90% tight, 10% four times wider: heavy tails at matched total variance.
        heavy = rng.random(size) < 0.10
        base = np.sqrt(0.90 + 0.10 * 16.0)
        return np.where(heavy, rng.normal(0, 4 * sigma / base, size),
                        rng.normal(0, sigma / base, size))
    if kind == "lognormal_scale":
        # Heteroscedastic: per-molecule sigma is lognormal with the given mean square.
        scales = rng.lognormal(mean=0.0, sigma=0.6, size=size)
        scales *= sigma / np.sqrt((scales ** 2).mean())
        return rng.normal(0.0, 1.0, size) * scales
    raise ValueError(kind)


def simulate(rng, sigma: float, sigma_f: float, m: float, *, noise: str = "normal",
             neighbour_rho: float = 0.0, cliff_model_error_factor: float = 1.0,
             n: int = 200_000, tau: float = TAU) -> dict:
    """Cliff fraction and cliff/non-cliff RMSE ratio under the chosen assumptions."""
    low, high = int(np.floor(m)), int(np.ceil(m))
    weight = m - low
    e = draw_noise(rng, noise, sigma, n)
    sizes = np.where(rng.random(n) < weight, high, low)
    is_cliff = np.zeros(n, dtype=bool)
    for size in np.unique(sizes):
        if size <= 0:
            continue
        pick = sizes == size
        count = int(pick.sum())
        independent = draw_noise(rng, noise, sigma, (count, int(size)))
        if neighbour_rho > 0:
            # Neighbours share a common component, so their noise is correlated:
            # a crude stand-in for overlapping neighbourhoods.
            shared = draw_noise(rng, noise, sigma, (count, 1))
            independent = (np.sqrt(1 - neighbour_rho) * independent
                           + np.sqrt(neighbour_rho) * shared)
        is_cliff[pick] = (np.abs(independent - e[pick, None]) > tau).any(axis=1)
    if is_cliff.all() or not is_cliff.any():
        return {"cliff_fraction": float(is_cliff.mean()), "ratio": np.nan}
    scale = np.where(is_cliff, sigma_f * cliff_model_error_factor, sigma_f)
    f = rng.normal(0.0, 1.0, n) * scale
    err = e + f
    return {"cliff_fraction": float(is_cliff.mean()),
            "ratio": float(np.sqrt((err[is_cliff] ** 2).mean() / (err[~is_cliff] ** 2).mean())),
            "rmse_total": float(np.sqrt((err ** 2).mean()))}


def solve_sigma(target_fraction: float, m: float, rmse_total: float, seed: int, **options) -> float | None:
    """Noise level reproducing a target's cliff fraction under the given assumptions."""
    def gap(sigma):
        rng = np.random.default_rng(seed)
        sigma_f = float(np.sqrt(max(rmse_total ** 2 - sigma ** 2, 1e-9)))
        return simulate(rng, float(sigma), sigma_f, m, n=60_000, **options)["cliff_fraction"] - target_fraction
    upper = min(rmse_total * 0.995, 2.5)
    try:
        if gap(0.03) > 0 or gap(upper) < 0:
            return None
        return float(brentq(gap, 0.03, upper, xtol=5e-3, maxiter=50))
    except (ValueError, RuntimeError):
        return None


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--falsification", default="analysis/selection_falsification_official.csv")
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("analysis"))
    parser.add_argument("--seed", type=int, default=17)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    table = pd.read_csv(args.falsification)
    table = table.dropna(subset=["mean_neighbours", "cliff_fraction", "rmse_total", "observed_ratio"])
    pd.set_option("display.width", 230)

    scenarios = {
        "baseline (normal, independent, homoscedastic)": {},
        "heavy tails: Student t, 5 df": {"noise": "t5"},
        "heavy tails: Student t, 3 df": {"noise": "t3"},
        "heavy tails: 90/10 Gaussian mixture": {"noise": "mixture"},
        "heteroscedastic: lognormal per-molecule sigma": {"noise": "lognormal_scale"},
        "correlated neighbours, rho = 0.3": {"neighbour_rho": 0.3},
        "correlated neighbours, rho = 0.6": {"neighbour_rho": 0.6},
        "model error 20% lower on cliffs": {"cliff_model_error_factor": 0.8},
        "model error 35% lower on cliffs": {"cliff_model_error_factor": 0.65},
        "t5 + rho 0.3 + 20% lower on cliffs": {"noise": "t5", "neighbour_rho": 0.3,
                                               "cliff_model_error_factor": 0.8},
    }

    summary, per_target = [], []
    for label, options in scenarios.items():
        sigmas, predicted, observed = [], [], []
        for _, row in table.iterrows():
            sigma = solve_sigma(row.cliff_fraction, row.mean_neighbours, row.rmse_total,
                                args.seed, **options)
            if sigma is None:
                continue
            sigma_f = float(np.sqrt(max(row.rmse_total ** 2 - sigma ** 2, 1e-9)))
            rng = np.random.default_rng(args.seed + 1)
            result = simulate(rng, sigma, sigma_f, row.mean_neighbours, **options)
            if not np.isfinite(result["ratio"]):
                continue
            sigmas.append(sigma)
            predicted.append(result["ratio"])
            observed.append(row.observed_ratio)
            per_target.append({"scenario": label, "target": row.target, "implied_sigma": sigma,
                               "predicted_ratio": result["ratio"], "observed_ratio": row.observed_ratio})
        if len(sigmas) < 5:
            summary.append({"scenario": label, "n_targets": len(sigmas)})
            continue
        sigmas = np.asarray(sigmas)
        predicted = np.asarray(predicted)
        observed = np.asarray(observed)
        summary.append({
            "scenario": label, "n_targets": len(sigmas),
            "median_implied_sigma": float(np.median(sigmas)),
            "sigma_q25": float(np.quantile(sigmas, 0.25)),
            "sigma_q75": float(np.quantile(sigmas, 0.75)),
            "mean_predicted_ratio": float(predicted.mean()),
            "mean_observed_ratio": float(observed.mean()),
            "mean_signed_residual": float((predicted - observed).mean()),
            "mean_abs_residual": float(np.abs(predicted - observed).mean()),
            "correlation": float(np.corrcoef(observed, predicted)[0, 1]),
        })

    summary = pd.DataFrame(summary)
    summary.to_csv(args.out / "selection_robustness_summary.csv", index=False)
    pd.DataFrame(per_target).to_csv(args.out / "selection_robustness_per_target.csv", index=False)

    print("=== Sensitivity of the inferred noise level to the simulation's assumptions ===")
    print(summary[["scenario", "n_targets", "median_implied_sigma", "sigma_q25", "sigma_q75",
                   "mean_predicted_ratio", "mean_signed_residual", "correlation"]].to_string(index=False))
    valid = summary.dropna(subset=["median_implied_sigma"])
    if len(valid):
        print(f"\nacross all {len(valid)} assumption sets, the median implied sigma spans "
              f"{valid.median_implied_sigma.min():.3f} to {valid.median_implied_sigma.max():.3f} log units")
        print(f"the cross-target correlation spans {valid.correlation.min():.3f} to "
              f"{valid.correlation.max():.3f}")
        print(f"the signed residual spans {valid.mean_signed_residual.min():+.3f} to "
              f"{valid.mean_signed_residual.max():+.3f}")
        print("\nreference measured from replicate pairs (Kramer et al. 2012): "
              "mean 0.44, median 0.34, s.d. 0.54 pKi")
    (args.out / "selection_robustness_environment.json").write_text(json.dumps(
        {"numpy": np.__version__, "pandas": pd.__version__, "seed": args.seed, "tau": TAU}, indent=2))


if __name__ == "__main__":
    main()
