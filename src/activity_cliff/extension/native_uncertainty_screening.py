"""Reviewer-motivated extension: a native predictor-uncertainty pair, and probability ranking.

Pre-registered in `docs/protocols/REVIEWER_EXTENSION_PROTOCOL.md` (written before any number here was computed).
Everything this produces is labelled **reviewer-motivated** and is not part of the original
pre-registration.

Two objections are tested.

**1. The pair is not native.** Stage 4 ranks by a Tanimoto-SVR prediction while the uncertainty
comes from a random forest. If the negative screening result is an artefact of that mismatch it
should disappear when the point predictor and the uncertainty estimator are the same model. So
every strategy is run twice:

  arm A  point = SVR, uncertainty = RF tree variance   (the frozen Stage 4 pairing)
  arm B  point = RF mean over trees, uncertainty = variance over the same trees  (native)

**2. Nothing ranks by what a campaign wants.** The manuscript argues that maximising expected
hits means ranking by P(Y >= t | x), then never tests it. Two estimators are added, both using
fit/validation/calibration only:

  gaussian   p = Phi((y_hat - t) / sigma_hat)
  empirical  p = F_hat((y_hat - t) / sigma_hat), F_hat the empirical distribution of the signed
             normalised calibration residuals z = (y_hat - y) / sigma_hat, with the (n+1)
             continuity correction so p is never exactly 0 or 1

sigma_hat is an error scale, not a verified standard deviation, so the gaussian variant inherits
an assumption the data do not support and the empirical variant exists because it does not.
Probability quality is measured on test with the Brier score, its Murphy decomposition, a
ten-bin reliability curve and the expected calibration error, against two constant references.

**What is recomputed and what is reused.** The frozen cells store per-molecule predictions for the
test partition only, so fit/validation/calibration quantities are recomputed -- same data, same
partitions, **stored** `svr_C` from each cell's audit, same RF settings, no grid searched. Each
cell must reproduce its frozen test `prediction` **and** `forest_prediction` to 1e-8 before it is
used; a cell that fails is reported and excluded. Scoring uses the saved test columns.

Run:
  python -m activity_cliff.extension.native_uncertainty_screening \
      --results $RESULTS/screening --data data \
      --overlap audit/cross_target_overlap.csv --tag moleculeace \
      --out results/extension
"""
from __future__ import annotations

import argparse
import glob
import json
import pathlib
import sys
import time

import numpy as np
import pandas as pd
from scipy.stats import norm, spearmanr

CODE_ROOT = pathlib.Path(__file__).resolve().parents[4]

from activity_cliff.common import conformal_q, fit_predict, load_target, split_indices
from activity_cliff.cluster_statistics import build_clusters
from activity_cliff.audit.audit_ndse_signals import bootstrap, holm
from activity_cliff.extension import screening_simulation as sim

from sklearn.ensemble import RandomForestRegressor
from sklearn.isotonic import IsotonicRegression

TOLERANCE = 1e-8
SIGNAL = "forest_variance"          # the one signal both arms share, by construction
ARMS = ("svr", "rf")
BASELINE = "potency_only"
STRATEGIES = ("random", BASELINE, "uncertainty_penalised", "reliability_filtered", "optimistic",
              "lower_bound_two_sided", "lower_bound_one_sided",
              "probability_gaussian", "probability_empirical")
COMPARED = tuple(s for s in STRATEGIES if s not in ("random", BASELINE))
METRICS = ("precision_at_k", "recall_at_k", "enrichment_factor", "topk_regret",
           "novel_scaffold_share", "cliff_share_selected", "scaffold_coverage")
RELIABILITY_BINS = 10


# --------------------------------------------------------------------------- #
# per-cell recomputation, behind the reproduction gates
# --------------------------------------------------------------------------- #
def recompute(path: pathlib.Path, seed: int, protocol: str, best_c: float, jobs: int) -> dict:
    data, bits = load_target(path)
    y = data.y_p.to_numpy()
    scaffold = data.scaffold.to_numpy()
    fit, val, cal, test = split_indices(data, seed, protocol)
    roles = {"val": val, "cal": cal, "test": test}

    svr = dict(zip(roles, fit_predict("SVR", {"C": best_c}, bits, y, fit,
                                      [roles[r] for r in roles], seed, jobs)))
    forest = RandomForestRegressor(n_estimators=400, min_samples_leaf=1, max_features=0.3,
                                   random_state=seed, n_jobs=jobs).fit(bits[fit], y[fit])
    trees = {r: np.stack([t.predict(bits[idx]) for t in forest.estimators_])
             for r, idx in roles.items()}
    variance = {r: trees[r].var(axis=0) for r in roles}
    rf = {r: trees[r].mean(axis=0) for r in roles}

    state = {"y": y, "roles": roles, "scaffold": scaffold,
             "fit_scaffolds": set(scaffold[fit]),
             "train_pool": np.concatenate([fit, val]),
             "prediction": {"svr": svr, "rf": rf}, "variance": variance, "sigma": {}}

    # one isotonic map per arm: the signal is the same, the residual it is fitted against is the
    # arm's own, so each arm gets an error scale in the units of its own error
    for arm in ARMS:
        absolute = np.abs(y[val] - state["prediction"][arm]["val"])
        iso = IsotonicRegression(out_of_bounds="clip", increasing=True)
        iso.fit(variance["val"], absolute)
        state["sigma"][arm] = {r: np.maximum(iso.predict(variance[r]), 1e-6) * np.sqrt(np.pi / 2.0)
                               for r in roles}
    return state


def quantiles(state: dict, arm: str, alpha: float) -> dict:
    y, cal = state["y"], state["roles"]["cal"]
    signed = state["prediction"][arm]["cal"] - y[cal]
    scale = state["sigma"][arm]["cal"]
    return {"q_two_sided": conformal_q(np.abs(signed) / scale, alpha=alpha),
            "q_one_sided": conformal_q(signed / scale, alpha=alpha),
            "z_calibration": np.sort(signed / scale)}


def probabilities(prediction, sigma, threshold, z_calibration, kind):
    """P(Y >= t | x) from the arm's own error scale."""
    standardised = (prediction - threshold) / np.maximum(sigma, 1e-12)
    if kind == "gaussian":
        return norm.cdf(standardised)
    # empirical: P(z <= s) with the (n+1) correction, so 0 < p < 1
    n = len(z_calibration)
    rank = np.searchsorted(z_calibration, standardised, side="right")
    return (rank + 0.5) / (n + 1.0)


def order_for(strategy, prediction, sigma, bound_two, bound_one, probability, kappa, rho, rng):
    if strategy == "random":
        return rng.permutation(len(prediction))
    if strategy == BASELINE:
        score = prediction
    elif strategy == "uncertainty_penalised":
        score = prediction - kappa * sigma
    elif strategy == "optimistic":
        score = prediction + kappa * sigma
    elif strategy == "lower_bound_two_sided":
        score = bound_two
    elif strategy == "lower_bound_one_sided":
        score = bound_one
    elif strategy.startswith("probability_"):
        score = probability
    elif strategy == "reliability_filtered":
        keep = np.argsort(sigma, kind="stable")[:max(1, int(round((1 - rho) * len(sigma))))]
        inner = keep[np.argsort(-prediction[keep], kind="stable")]
        rest = np.setdiff1d(np.arange(len(prediction)), keep, assume_unique=False)
        return np.concatenate([inner, rest[np.argsort(-prediction[rest], kind="stable")]])
    else:
        raise ValueError(strategy)
    return np.argsort(-score, kind="stable")


def score_order(order, k, active, potency, cliff, scaffold, novel, n_pool):
    picked = order[:k]
    hits = int(active[picked].sum())
    n_active = int(active.sum())
    ideal = np.sort(potency)[::-1][:k]
    return {
        "precision_at_k": hits / k,
        "recall_at_k": hits / n_active if n_active else np.nan,
        "enrichment_factor": (hits / k) / (n_active / n_pool) if n_active else np.nan,
        "topk_regret": float(ideal.mean() - potency[picked].mean()),
        "novel_scaffold_share": float(novel[picked].mean()),
        "cliff_share_selected": float(cliff[picked].mean()),
        "scaffold_coverage": len(set(scaffold[picked])) / k,
        "n_actives_found": hits,
    }


def reliability(probability, outcome, bins=RELIABILITY_BINS):
    """Brier score, its Murphy decomposition and the expected calibration error."""
    probability = np.clip(probability, 0.0, 1.0)
    brier = float(np.mean((probability - outcome) ** 2))
    base = float(outcome.mean())
    edges = np.linspace(0.0, 1.0, bins + 1)
    index = np.clip(np.digitize(probability, edges[1:-1]), 0, bins - 1)
    reliability_term = resolution = ece = 0.0
    curve = []
    for b in range(bins):
        mask = index == b
        if not mask.any():
            continue
        weight = mask.mean()
        mean_p = float(probability[mask].mean())
        mean_o = float(outcome[mask].mean())
        reliability_term += weight * (mean_p - mean_o) ** 2
        resolution += weight * (mean_o - base) ** 2
        ece += weight * abs(mean_p - mean_o)
        curve.append({"bin": b, "weight": float(weight), "mean_probability": mean_p,
                      "observed_frequency": mean_o, "n": int(mask.sum())})
    return {"brier": brier, "reliability": reliability_term, "resolution": resolution,
            "uncertainty": base * (1 - base), "ece": float(ece), "base_rate": base}, curve


# --------------------------------------------------------------------------- #
# one cell
# --------------------------------------------------------------------------- #
def run_cell(state, saved, audit, rng):
    potency = saved.potency.to_numpy()
    cliff = saved.cliff.to_numpy(bool)
    scaffold = saved.scaffold.to_numpy()
    novel = ~saved.scaffold_in_fit.to_numpy(bool)
    n_pool = len(saved)
    k = sim.primary_budget(n_pool)
    y, roles = state["y"], state["roles"]

    secondary = float(np.quantile(y[state["train_pool"]], sim.ACTIVE_QUANTILE))
    thresholds = {"fixed_pki8": sim.ACTIVE_PKI, "train_quantile90": secondary}

    rows, probability_rows, curve_rows = [], [], []
    for arm in ARMS:
        q = quantiles(state, arm, audit["alpha"])
        for definition, threshold in thresholds.items():
            active = potency >= threshold
            n_active = int(active.sum())
            degenerate = n_active < 5 or n_active > 0.95 * n_pool

            # --- kappa and rho on validation only, by Precision@K ----------
            val_pred = state["prediction"][arm]["val"]
            val_sigma = state["sigma"][arm]["val"]
            val_y = y[roles["val"]]
            val_active = val_y >= threshold
            val_k = sim.primary_budget(len(val_y))
            def val_precision(score):
                picked = np.argsort(-score, kind="stable")[:val_k]
                return float(val_active[picked].mean())
            kappa = max(sim.KAPPA_GRID,
                        key=lambda c: val_precision(val_pred - c * val_sigma))
            rho = max(sim.RHO_GRID, key=lambda r: val_precision(
                np.where(val_sigma <= np.quantile(val_sigma, 1 - r), val_pred, -np.inf)))

            test_pred = state["prediction"][arm]["test"]
            test_sigma = state["sigma"][arm]["test"]
            bound_two = test_pred - q["q_two_sided"] * test_sigma
            bound_one = test_pred - q["q_one_sided"] * test_sigma
            probability = {kind: probabilities(test_pred, test_sigma, threshold,
                                               q["z_calibration"], kind)
                           for kind in ("gaussian", "empirical")}

            for strategy in STRATEGIES:
                kind = strategy.split("_")[-1] if strategy.startswith("probability_") else None
                order = order_for(strategy, test_pred, test_sigma, bound_two, bound_one,
                                  probability[kind] if kind else None, kappa, rho, rng)
                rows.append({"arm": arm, "active_definition": definition, "strategy": strategy,
                             "kappa": kappa, "rho": rho, "k": k, "n_pool": n_pool,
                             "n_active": n_active, "degenerate_pool": degenerate,
                             "q_two_sided": q["q_two_sided"], "q_one_sided": q["q_one_sided"],
                             **score_order(order, k, active, potency, cliff, scaffold,
                                           novel, n_pool)})

            # --- probability quality ---------------------------------------
            outcome = active.astype(float)
            train_rate = float((y[state["train_pool"]] >= threshold).mean())
            for kind, values in probability.items():
                stats, curve = reliability(values, outcome)
                probability_rows.append({
                    "arm": arm, "active_definition": definition, "estimator": kind,
                    **stats,
                    "brier_constant_train_rate": float(np.mean((train_rate - outcome) ** 2)),
                    "brier_constant_pool_rate": float(np.mean((stats["base_rate"] - outcome) ** 2)),
                    "spearman_with_prediction": float(
                        spearmanr(values, test_pred).statistic)})
                for entry in curve:
                    curve_rows.append({"arm": arm, "active_definition": definition,
                                       "estimator": kind, **entry})
            agreement = spearmanr(probability["gaussian"], probability["empirical"])
            probability_rows[-1]["spearman_gaussian_vs_empirical"] = float(agreement.statistic)
    return rows, probability_rows, curve_rows


# --------------------------------------------------------------------------- #
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", required=True, type=pathlib.Path)
    ap.add_argument("--data", required=True, type=pathlib.Path)
    ap.add_argument("--overlap", type=pathlib.Path)
    ap.add_argument("--out", required=True, type=pathlib.Path)
    ap.add_argument("--tag", default="moleculeace")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--limit", type=int)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    cells = sorted(glob.glob(str(args.results / "*/*/*/screening_audit.json")))
    if args.limit:
        cells = cells[:args.limit]
    print(f"{len(cells)} cells", flush=True)

    rows, probability_rows, curve_rows, failures = [], [], [], []
    started = time.perf_counter()
    for position, audit_path in enumerate(cells, 1):
        folder = pathlib.Path(audit_path).parent
        audit = json.loads(pathlib.Path(audit_path).read_text())
        target, protocol, seed = audit["target"], audit["protocol"], int(audit["seed"])
        saved = pd.read_csv(folder / "screening_signals.csv")
        saved = saved[saved.partition == "test"].reset_index(drop=True)
        path = args.data / f"{target}.csv"
        if not path.exists():
            failures.append({"cell": str(folder), "reason": f"missing {path}"})
            continue
        try:
            state = recompute(path, seed, protocol, audit["svr_C"], args.jobs)
        except Exception as error:                              # noqa: BLE001
            failures.append({"cell": str(folder), "reason": f"{type(error).__name__}: {error}"})
            continue

        problems = []
        if not np.allclose(state["prediction"]["svr"]["test"], saved.prediction.to_numpy(),
                           atol=TOLERANCE):
            problems.append("SVR test predictions differ from the frozen cell")
        if not np.allclose(state["prediction"]["rf"]["test"], saved.forest_prediction.to_numpy(),
                           atol=TOLERANCE):
            problems.append("RF test predictions differ from the frozen cell")
        if not np.allclose(state["sigma"]["svr"]["test"], saved[f"sigma_{SIGNAL}"].to_numpy(),
                           atol=TOLERANCE):
            problems.append("arm A sigma differs from the frozen cell")
        if problems:
            failures.append({"cell": str(folder), "reason": "; ".join(problems)})
            continue

        rng = np.random.default_rng(seed)
        cell_rows, cell_probability, cell_curve = run_cell(state, saved, audit, rng)
        stamp = {"target": target, "protocol": protocol, "seed": seed}
        rows += [{**stamp, **r} for r in cell_rows]
        probability_rows += [{**stamp, **r} for r in cell_probability]
        curve_rows += [{**stamp, **r} for r in cell_curve]
        if position % 20 == 0 or position == len(cells):
            print(f"  {position}/{len(cells)} cells, {time.perf_counter() - started:.0f}s, "
                  f"{len(failures)} failures", flush=True)

    per_cell = pd.DataFrame(rows)
    per_cell.to_csv(args.out / f"native_screening_per_cell_{args.tag}.csv", index=False)
    pd.DataFrame(probability_rows).to_csv(
        args.out / f"native_probability_quality_{args.tag}.csv", index=False)
    pd.DataFrame(curve_rows).to_csv(
        args.out / f"native_probability_curve_{args.tag}.csv", index=False)
    if failures:
        pd.DataFrame(failures).to_csv(
            args.out / f"native_screening_failures_{args.tag}.csv", index=False)
        print(f"\n{len(failures)} cells failed a gate and were excluded", flush=True)
    if per_cell.empty:
        raise SystemExit("no cell survived the gates")

    # ---- absolute values and paired differences -------------------------
    usable = per_cell[~per_cell.degenerate_pool]
    clusters = build_clusters(args.overlap, sorted(usable.target.unique())) \
        if args.overlap and args.overlap.exists() else {t: t for t in usable.target.unique()}

    absolute = (usable.groupby(["arm", "protocol", "active_definition", "strategy"])[list(METRICS)]
                .mean().reset_index())
    absolute["n_targets"] = (usable.groupby(["arm", "protocol", "active_definition", "strategy"])
                             .target.nunique().to_numpy())
    absolute.to_csv(args.out / f"native_screening_absolute_{args.tag}.csv", index=False)

    endpoints = []
    for (arm, protocol, definition), block in usable.groupby(
            ["arm", "protocol", "active_definition"]):
        pivot = {m: block.pivot_table(index="target", columns="strategy", values=m) for m in METRICS}
        stats = []
        for metric in METRICS:
            table = pivot[metric]
            if BASELINE not in table.columns:
                continue
            for strategy in COMPARED + ("random",):
                if strategy not in table.columns:
                    continue
                delta = (table[strategy] - table[BASELINE]).dropna()
                if len(delta) < 3:
                    continue
                series = pd.Series(delta.index.map(clusters), index=delta.index)
                result = bootstrap(delta, series)
                stats.append({"arm": arm, "protocol": protocol,
                              "active_definition": definition, "metric": metric,
                              "strategy": strategy,
                              "baseline_mean": float(table[BASELINE].mean()),
                              "strategy_mean": float(table[strategy].mean()),
                              "delta": result["mean"], "ci_low": result["cluster_ci_low"],
                              "ci_high": result["cluster_ci_high"], "p": result["p_two_sided"],
                              "wins": result["wins"], "n_targets": result["n_targets"],
                              "n_clusters": result["n_clusters"]})
        if not stats:
            continue
        frame = pd.DataFrame(stats)
        for metric, chunk in frame.groupby("metric"):
            family = chunk[chunk.strategy != "random"]
            adjusted = holm(family.p.to_numpy())
            frame.loc[family.index, "p_holm"] = adjusted
            frame.loc[family.index, "family_size"] = len(family)
        endpoints.append(frame)

    if not endpoints:
        raise SystemExit('no block had three comparable targets; expected only for a --limit smoke run')
    table = pd.concat(endpoints, ignore_index=True)
    table.to_csv(args.out / f"native_screening_endpoints_{args.tag}.csv", index=False)

    pd.set_option("display.width", 230)
    print("\n=== Precision@K, primary active definition, by arm and protocol ===")
    show = table[(table.metric == "precision_at_k")
                 & (table.active_definition == "fixed_pki8")]
    print(show[["arm", "protocol", "strategy", "baseline_mean", "strategy_mean", "delta",
                "ci_low", "ci_high", "p_holm", "wins", "n_targets"]].to_string(index=False))
    print(f"\nwrote {args.out}/native_screening_endpoints_{args.tag}.csv")


if __name__ == "__main__":
    main()
