"""Selection-induced inflation of the cliff/non-cliff RMSE ratio.

Why this file exists
--------------------
The first version of this analysis derived the inflation of cliff error relative
to the *overall* error. The benchmark literature, and our own experiments, report
cliff RMSE against *non-cliff* RMSE. Those are different quantities, and the
second is strictly larger, because removing the cliff molecules from the
comparison set lowers the denominator. This module derives the ratio that is
actually measured, and then asks a sharper question than the earlier Gaussian
process simulation could: is there any pure-noise null that reproduces *both*
the observed cliff fraction and the observed ratio simultaneously?

Set-up
------
Take the regression function to be locally constant over a neighbourhood, so
y_i = mu + e_i with e_i ~ N(0, sigma^2) independent across molecules, and let the
predictor recover mu exactly. Its error on molecule i is then e_i. Molecule i is
labelled a cliff compound when at least one of its m similar neighbours satisfies
|y_i - y_j| > tau, which is |e_i - e_j| > tau. No discontinuity exists anywhere in
this model: every cliff label is produced by noise.

Single neighbour, closed form
-----------------------------
With u = e_i - e_j and v = e_i + e_j, both N(0, 2 sigma^2) and uncorrelated hence
independent, and e_i = (u + v)/2, the event {|u| > tau} constrains u only, so

    E[e_i^2 | cliff]     = sigma^2 (1 + Q/2),      Q = a phi(a)/(1 - Phi(a)),
    a                    = tau / (sigma sqrt(2)),
    p                    = P(cliff) = 2(1 - Phi(a)).

The non-cliff second moment follows from the law of total expectation,
E[e^2] = p E[e^2|cliff] + (1-p) E[e^2|non-cliff] = sigma^2, giving

    E[e_i^2 | non-cliff] = sigma^2 (1 - p(1 + Q/2)) / (1 - p),

and therefore the quantity the experiments report,

    RMSE_cliff / RMSE_noncliff = sqrt( (1 + Q/2)(1 - p) / (1 - p(1 + Q/2)) ).

Several neighbours
------------------
The real rule takes a maximum over all similar neighbours, which both raises the
cliff fraction and weakens the per-molecule selection. That case has no
convenient closed form and is evaluated by Monte Carlo. Note that the neighbours
of a molecule share no noise with each other here, which is a simplification:
in the benchmark, neighbourhoods overlap.

Model error dilutes the ratio
-----------------------------
The two-component version above assumes the predictor recovers mu exactly, so all
of its error is the selected noise. A real model also carries error that has
nothing to do with cliff status. Writing the total error as e_i + f_i with
f_i ~ N(0, sigma_f^2) independent of everything else,

    E[err^2 | cliff]     = E[e^2 | cliff] + sigma_f^2,
    E[err^2 | non-cliff] = E[e^2 | non-cliff] + sigma_f^2,

so the measured ratio is pulled towards one as sigma_f grows, and the total error
satisfies RMSE_total^2 = sigma^2 + sigma_f^2. Three observables -- the cliff
fraction, the cliff/non-cliff ratio and the overall RMSE -- then determine the
three unknowns sigma, sigma_f and m. Solving for them yields an *implied assay
noise level*, which is an independently checkable quantity: published estimates of
ChEMBL Ki reproducibility across laboratories are around 0.5 log units.

The assumption that f is independent of cliff status is the weak point. If a model
is intrinsically worse near genuine discontinuities, part of what this model
attributes to sigma would belong to sigma_f, and the implied noise would be
overstated. The implied sigma is therefore an upper bound on assay noise under
this model, not a measurement of it.

What this does and does not establish
-------------------------------------
A null that matches both the observed cliff fraction and the observed ratio shows
that the ratio is *consistent with* pure selection on noise. It does not show
that the real error is noise, and it does not license a statement that some
specific percentage of the real gap is caused by selection. Real cliffs certainly
include genuine structure-activity discontinuities; the point is only that the
ratio by itself cannot distinguish the two, because a model containing no
discontinuity at all already produces a ratio of this size.
"""
from __future__ import annotations

import argparse
import json
import pathlib

import numpy as np
import pandas as pd
from scipy.stats import norm

TAU = 1.0


def closed_form(sigma: float, tau: float = TAU) -> dict:
    """Exact cliff fraction and both inflation ratios, single-neighbour case."""
    a = tau / (sigma * np.sqrt(2.0))
    survival = norm.sf(a)
    p = 2.0 * survival
    if survival <= 0 or p >= 1:
        return {"sigma": sigma, "cliff_fraction": p, "second_moment_ratio_vs_overall": np.nan,
                "rmse_ratio_vs_overall": np.nan, "rmse_ratio_vs_noncliff": np.nan}
    q = a * norm.pdf(a) / survival
    cliff_moment = 1.0 + q / 2.0                       # in units of sigma^2
    noncliff_moment = (1.0 - p * cliff_moment) / (1.0 - p)
    return {"sigma": sigma, "cliff_fraction": p,
            "second_moment_ratio_vs_overall": cliff_moment,
            "rmse_ratio_vs_overall": float(np.sqrt(cliff_moment)),
            "rmse_ratio_vs_noncliff": float(np.sqrt(cliff_moment / noncliff_moment))
            if noncliff_moment > 0 else np.nan}


def monte_carlo_with_model_error(sigma: float, sigma_f: float, m: int, tau: float = TAU,
                                 n: int = 300_000, seed: int = 0) -> dict:
    """As monte_carlo, but the predictor also carries cliff-independent error.

    Cliff status is decided by the *observed* labels, hence by e alone; the
    reported error is e + f.
    """
    rng = np.random.default_rng(seed)
    e = rng.normal(0.0, sigma, n)
    f = rng.normal(0.0, sigma_f, n)
    neighbours = rng.normal(0.0, sigma, (n, m))
    is_cliff = (np.abs(neighbours - e[:, None]) > tau).any(axis=1)
    if is_cliff.all() or not is_cliff.any():
        return {}
    err = e + f
    cliff_ms = float((err[is_cliff] ** 2).mean())
    noncliff_ms = float((err[~is_cliff] ** 2).mean())
    return {"sigma": sigma, "sigma_f": sigma_f, "m": m,
            "cliff_fraction": float(is_cliff.mean()),
            "rmse_total": float(np.sqrt((err ** 2).mean())),
            "rmse_cliff": float(np.sqrt(cliff_ms)),
            "rmse_noncliff": float(np.sqrt(noncliff_ms)),
            "rmse_ratio_vs_noncliff": float(np.sqrt(cliff_ms / noncliff_ms))}


def monte_carlo(sigma: float, m: int, tau: float = TAU, n: int = 400_000, seed: int = 0) -> dict:
    """Cliff fraction and ratios when cliff status is a maximum over m neighbours."""
    rng = np.random.default_rng(seed)
    e = rng.normal(0.0, sigma, n)
    neighbours = rng.normal(0.0, sigma, (n, m))
    is_cliff = (np.abs(neighbours - e[:, None]) > tau).any(axis=1)
    if is_cliff.all() or not is_cliff.any():
        return {"sigma": sigma, "m": m, "cliff_fraction": float(is_cliff.mean()),
                "rmse_ratio_vs_overall": np.nan, "rmse_ratio_vs_noncliff": np.nan}
    cliff_ms = float((e[is_cliff] ** 2).mean())
    noncliff_ms = float((e[~is_cliff] ** 2).mean())
    overall_ms = float((e ** 2).mean())
    return {"sigma": sigma, "m": m, "cliff_fraction": float(is_cliff.mean()),
            "rmse_ratio_vs_overall": float(np.sqrt(cliff_ms / overall_ms)),
            "rmse_ratio_vs_noncliff": float(np.sqrt(cliff_ms / noncliff_ms))}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("analysis"))
    parser.add_argument("--observed-cliff-fraction", type=float, default=0.360,
                        help="Measured share of cliff molecules in the evaluated partition.")
    parser.add_argument("--observed-ratio", type=float, default=1.18,
                        help="Measured cliff/non-cliff RMSE ratio.")
    parser.add_argument("--observed-rmse", type=float, default=0.6955,
                        help="Measured overall RMSE on the evaluated partition.")
    parser.add_argument("--mc-samples", type=int, default=400_000)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 220)

    # ---- closed form, and its Monte Carlo check at m = 1 ----
    sigmas = [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.85, 1.0, 1.25, 1.5]
    rows = []
    for sigma in sigmas:
        exact = closed_form(sigma)
        mc = monte_carlo(sigma, 1, n=args.mc_samples, seed=1)
        exact["mc_cliff_fraction"] = mc["cliff_fraction"]
        exact["mc_rmse_ratio_vs_noncliff"] = mc["rmse_ratio_vs_noncliff"]
        rows.append(exact)
    single = pd.DataFrame(rows)
    single.to_csv(args.out / "selection_single_neighbour.csv", index=False)
    print("=== Single neighbour: closed form, with Monte Carlo verification ===")
    print(single[["sigma", "cliff_fraction", "mc_cliff_fraction", "rmse_ratio_vs_overall",
                  "rmse_ratio_vs_noncliff", "mc_rmse_ratio_vs_noncliff"]].to_string(index=False))

    # ---- grid over noise level and neighbourhood size ----
    grid = []
    for sigma in [0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.85, 1.0, 1.25, 1.5, 2.0]:
        for m in (1, 2, 3, 5, 8, 12, 20, 35, 60, 100):
            grid.append(monte_carlo(sigma, m, n=args.mc_samples, seed=2))
    grid = pd.DataFrame(grid)
    grid.to_csv(args.out / "selection_grid.csv", index=False)

    # ---- which nulls reproduce BOTH observations? ----
    grid["cliff_fraction_error"] = (grid.cliff_fraction - args.observed_cliff_fraction).abs()
    grid["ratio_error"] = (grid.rmse_ratio_vs_noncliff - args.observed_ratio).abs()
    matched = grid[(grid.cliff_fraction_error <= 0.03)].copy()
    matched = matched.sort_values("ratio_error")
    matched.to_csv(args.out / "selection_matched_nulls.csv", index=False)
    print(f"\n=== Pure-noise nulls whose cliff fraction is within 0.03 of the observed "
          f"{args.observed_cliff_fraction:.3f} ===")
    print(f"(observed cliff/non-cliff RMSE ratio to match: {args.observed_ratio:.3f})")
    print(matched[["sigma", "m", "cliff_fraction", "rmse_ratio_vs_noncliff", "ratio_error"]]
          .head(12).to_string(index=False))

    if len(matched):
        best = matched.iloc[0]
        print(f"\nClosest null: sigma={best.sigma:.2f}, {int(best.m)} neighbours -> "
              f"cliff fraction {best.cliff_fraction:.3f}, ratio {best.rmse_ratio_vs_noncliff:.3f}")
        lo = matched.rmse_ratio_vs_noncliff.min()
        hi = matched.rmse_ratio_vs_noncliff.max()
        print(f"Across all nulls matching the cliff fraction, the attainable ratio spans "
              f"{lo:.3f} to {hi:.3f}; the observed {args.observed_ratio:.3f} "
              f"{'lies inside' if lo <= args.observed_ratio <= hi else 'lies OUTSIDE'} that span.")

    # ---- sensitivity of the conclusion to the cliff threshold ----
    sensitivity = []
    for tau in (0.5, 0.75, 1.0, 1.5, 2.0):
        for sigma in (0.3, 0.5, 0.7, 1.0):
            for m in (5, 20):
                row = monte_carlo(sigma, m, tau=tau, n=args.mc_samples, seed=3)
                row["tau"] = tau
                sensitivity.append(row)
    sensitivity = pd.DataFrame(sensitivity)
    sensitivity.to_csv(args.out / "selection_threshold_sensitivity.csv", index=False)
    print("\n=== Sensitivity to the potency threshold tau (log units) ===")
    pivot = sensitivity.pivot_table(index=["sigma", "m"], columns="tau",
                                    values="rmse_ratio_vs_noncliff")
    print(pivot.to_string())

    # ---- three-parameter fit: does any (sigma, sigma_f, m) match all three observables? ----
    fits = []
    for sigma in np.arange(0.15, 1.05, 0.05):
        for m in (1, 2, 3, 5, 8, 12, 20, 35, 60):
            sigma_f_sq = args.observed_rmse ** 2 - sigma ** 2
            if sigma_f_sq <= 0:
                continue
            row = monte_carlo_with_model_error(float(sigma), float(np.sqrt(sigma_f_sq)), m,
                                               n=args.mc_samples // 2, seed=5)
            if row:
                fits.append(row)
    fits = pd.DataFrame(fits)
    if len(fits):
        fits["cliff_fraction_error"] = (fits.cliff_fraction - args.observed_cliff_fraction).abs()
        fits["ratio_error"] = (fits.rmse_ratio_vs_noncliff - args.observed_ratio).abs()
        fits["joint_error"] = fits.cliff_fraction_error / 0.03 + fits.ratio_error / 0.02
        fits = fits.sort_values("joint_error")
        fits.to_csv(args.out / "selection_three_parameter_fit.csv", index=False)
        print("\n=== Nulls with cliff-independent model error: matching all three observables ===")
        print(f"targets: cliff fraction {args.observed_cliff_fraction:.3f}, "
              f"ratio {args.observed_ratio:.3f}, overall RMSE {args.observed_rmse:.3f}")
        print(fits[["sigma", "sigma_f", "m", "cliff_fraction", "rmse_ratio_vs_noncliff",
                    "rmse_total", "joint_error"]].head(10).to_string(index=False))
        good = fits[(fits.cliff_fraction_error <= 0.03) & (fits.ratio_error <= 0.03)]
        if len(good):
            print(f"\n{len(good)} configurations match both within tolerance. "
                  f"Implied label noise sigma spans {good.sigma.min():.2f} to {good.sigma.max():.2f} "
                  f"log units (model error sigma_f {good.sigma_f.min():.2f} to {good.sigma_f.max():.2f}); "
                  f"neighbourhood size m from {int(good.m.min())} to {int(good.m.max())}.")
            print("Interpretation: pure selection on label noise of this magnitude, with no "
                  "structure-activity discontinuity anywhere, already reproduces the observed "
                  "cliff fraction, cliff/non-cliff ratio and overall error simultaneously.")
        else:
            print("\nNo configuration matches both observables within tolerance; the pure-selection "
                  "account with cliff-independent model error is rejected for this target set.")

    (args.out / "selection_theory_environment.json").write_text(json.dumps(
        {"numpy": np.__version__, "pandas": pd.__version__, "tau": TAU,
         "observed_cliff_fraction": args.observed_cliff_fraction,
         "observed_ratio": args.observed_ratio, "mc_samples": args.mc_samples}, indent=2))


if __name__ == "__main__":
    main()
