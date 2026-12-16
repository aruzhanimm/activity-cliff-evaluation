"""Post-hoc sensitivity check: the correct one-sided conformal lower bound.

**This analysis is post hoc.** It was not in `docs/protocols/EXTENSION_PROTOCOL.md`, it was prompted by a
review remark after Stage 4 had been read out, and nothing it finds may be reported as a
pre-registered result. It exists to settle one question and no other.

The question. Stage 4's strategy 4 scores candidates by `y_hat - q * sigma_hat`, where `q` is
the split-conformal quantile of the **absolute** normalised residual `|y - y_hat| / sigma_hat`
at alpha = 0.1. That is the half-width of a two-sided 90 % interval. Its lower edge is not a
90 % lower bound: under a symmetric error distribution it is a ~95 % lower bound, so the
measured one-sided coverage of 0.94-0.96 is exactly what the construction implies and is **not**
a calibration defect. The earlier read-out called it over-coverage, which was wrong.

The correct one-sided bound uses **signed** nonconformity scores. We want L = y_hat - q * sigma
with P(y >= L) = 1 - alpha, and

    y >= y_hat - q sigma   <=>   (y_hat - y) / sigma <= q,

so q is the (1 - alpha) split-conformal quantile of the signed score s = (y_hat - y) / sigma on
the calibration partition. Under symmetry this is the 0.80 quantile of |s| rather than the 0.90
one, so the signed bound is **less pessimistic** than the one Stage 4 used. Whether that rescues
the strategy is the empirical question.

What this script recomputes, and what it does not. The frozen cells save per-molecule
predictions for the **test** partition only, so the calibration-partition scores the signed
quantile needs are not on disk. They are therefore recomputed here -- deterministically, from
the same data, the same partitions and the **stored** hyperparameters (`svr_C` from each cell's
`screening_audit.json`): no grid is searched, no hyperparameter is selected, no architecture is
added and no dataset is added. Every cell is then put through three gates before it is used:

  1. the reproduced test predictions must equal the saved ones,
  2. the reproduced test sigma_hat must equal the saved ones,
  3. the reproduced absolute-score quantile must equal the cell's stored `conformal_q`.

A cell failing any gate is reported as a failure and excluded, never silently repaired. The
gates are what make this a re-derivation of frozen numbers rather than a new experiment.

Scoring then uses the saved test columns alone: potency, cliff membership, scaffold and
`scaffold_in_fit` come straight out of `screening_signals.csv`, so the screening metrics and the
novel-scaffold share are computed exactly as `screening_simulation.py` computed them.

Run:
  python -m activity_cliff.extension.signed_conformal_sensitivity \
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

CODE_ROOT = pathlib.Path(__file__).resolve().parents[4]

from activity_cliff.common import conformal_q, fit_predict, load_target, split_indices
from activity_cliff.cluster_statistics import build_clusters
from activity_cliff.audit.audit_ndse_signals import bootstrap, holm
from activity_cliff.extension import screening_simulation as sim

from sklearn.ensemble import GradientBoostingRegressor, RandomForestRegressor
from sklearn.isotonic import IsotonicRegression

TOLERANCE = 1e-8
METRICS = ("precision_at_k", "recall_at_k", "enrichment_factor", "topk_regret",
           "novel_scaffold_share", "cliff_share_selected", "scaffold_coverage")


def recompute_calibration(path: pathlib.Path, seed: int, protocol: str, best_c: float,
                          jobs: int) -> dict:
    """Everything up to sigma_hat on calibration and test, with the stored C.

    This is the first half of `screening_simulation.run_cell`, with the validation search for C
    removed because the chosen value is read from the frozen audit.
    """
    data, bits = load_target(path)
    y = data.y_p.to_numpy()
    scaffold = data.scaffold.to_numpy()
    fit, val, cal, test = split_indices(data, seed, protocol)
    roles = {"val": val, "cal": cal, "test": test}

    preds = dict(zip(roles, fit_predict("SVR", {"C": best_c}, bits, y, fit,
                                        [roles[r] for r in roles], seed, jobs)))
    forest = RandomForestRegressor(n_estimators=400, min_samples_leaf=1, max_features=0.3,
                                   random_state=seed, n_jobs=jobs).fit(bits[fit], y[fit])
    tree_pred = {r: np.stack([t.predict(bits[idx]) for t in forest.estimators_])
                 for r, idx in roles.items()}
    oof = sim.out_of_fold_residuals(bits, y, fit, scaffold, protocol, seed, "SVR",
                                    {"C": best_c}, jobs)
    signal_frames = {r: sim.neighbourhood_signals(bits[idx], bits[fit], y[fit], oof)
                     for r, idx in roles.items()}
    for r in roles:
        signal_frames[r]["forest_variance"] = tree_pred[r].var(axis=0)

    fit_signals = sim.neighbourhood_signals(bits[fit], bits[fit], y[fit], oof)
    fit_signals["forest_variance"] = np.stack(
        [t.predict(bits[fit]) for t in forest.estimators_]).var(axis=0)
    columns = ["nn_dissimilarity", "local_dispersion", "local_abs_residual", "forest_variance"]
    learner = GradientBoostingRegressor(random_state=seed, n_estimators=200, max_depth=3)
    learner.fit(fit_signals[columns], np.abs(oof))
    for r in roles:
        signal_frames[r]["learned"] = learner.predict(signal_frames[r][columns])

    val_abs_error = np.abs(y[val] - preds["val"])
    sigma = {r: {} for r in roles}
    for name in sim.SIGNALS:
        iso = IsotonicRegression(out_of_bounds="clip", increasing=True)
        iso.fit(signal_frames["val"][name].to_numpy(), val_abs_error)
        for r in roles:
            raw = iso.predict(signal_frames[r][name].to_numpy())
            sigma[r][name] = np.maximum(raw, 1e-6) * np.sqrt(np.pi / 2.0)
    return {"y": y, "preds": preds, "sigma": sigma, "cal": cal, "test": test,
            "smiles": data.canonical.to_numpy()}


def quantiles_for_cell(state: dict, alpha: float) -> dict:
    """Both conformal quantiles per signal, from the calibration partition only."""
    y, cal = state["y"], state["cal"]
    residual = state["preds"]["cal"] - y[cal]          # signed: positive = over-prediction
    out = {}
    for name in sim.SIGNALS:
        scale = state["sigma"]["cal"][name]
        out[name] = {
            "q_absolute": conformal_q(np.abs(residual) / scale, alpha=alpha),
            "q_signed": conformal_q(residual / scale, alpha=alpha),
        }
    return out


def score_cell(saved: pd.DataFrame, quantiles: dict, definition: str) -> list:
    """Screening metrics for the two bounds and the baseline, from the saved test columns."""
    potency = saved.potency.to_numpy()
    cliff = saved.cliff.to_numpy(bool)
    scaffold = saved.scaffold.to_numpy()
    novel = ~saved.scaffold_in_fit.to_numpy(bool)
    prediction = saved.prediction.to_numpy()
    n_pool = len(saved)
    k = sim.primary_budget(n_pool)

    if definition == "fixed_pki8":
        active = potency >= sim.ACTIVE_PKI
    else:
        raise ValueError(definition)
    n_active = int(active.sum())
    degenerate = n_active < 5 or n_active > 0.95 * n_pool

    def metrics(order):
        picked = order[:k]
        hits = int(active[picked].sum())
        ideal = np.sort(potency)[::-1][:k]
        return {
            "k": k, "n_pool": n_pool, "n_active": n_active,
            "precision_at_k": hits / k,
            "recall_at_k": hits / n_active if n_active else np.nan,
            "enrichment_factor": (hits / k) / (n_active / n_pool) if n_active else np.nan,
            "topk_regret": float(ideal.mean() - potency[picked].mean()),
            "cliff_share_selected": float(cliff[picked].mean()),
            "scaffold_coverage": len(set(scaffold[picked])) / k,
            "novel_scaffold_share": float(novel[picked].mean()),
        }

    rows = [{"strategy": "predicted_activity", "signal": "none", "q": np.nan,
             "degenerate_pool": degenerate, **metrics(np.argsort(-prediction, kind="stable"))}]
    for name in sim.SIGNALS:
        scale = saved[f"sigma_{name}"].to_numpy()
        for label, key in (("lower_bound_two_sided", "q_absolute"),
                           ("lower_bound_one_sided", "q_signed")):
            q = quantiles[name][key]
            bound = prediction - q * scale
            rows.append({"strategy": label, "signal": name, "q": q,
                         "degenerate_pool": degenerate,
                         **metrics(np.argsort(-bound, kind="stable"))})
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", required=True, type=pathlib.Path)
    ap.add_argument("--data", required=True, type=pathlib.Path)
    ap.add_argument("--overlap", type=pathlib.Path)
    ap.add_argument("--out", required=True, type=pathlib.Path)
    ap.add_argument("--tag", default="moleculeace")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--limit", type=int, help="first N cells only, for a smoke run")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    cells = sorted(glob.glob(str(args.results / "*/*/*/screening_audit.json")))
    if args.limit:
        cells = cells[:args.limit]
    print(f"{len(cells)} cells", flush=True)

    rows, failures, started = [], [], time.perf_counter()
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
            state = recompute_calibration(path, seed, protocol, audit["svr_C"], args.jobs)
        except Exception as error:                              # noqa: BLE001
            failures.append({"cell": str(folder), "reason": f"{type(error).__name__}: {error}"})
            continue

        # ---- the three gates ---------------------------------------------
        problems = []
        if not np.allclose(state["preds"]["test"], saved.prediction.to_numpy(), atol=TOLERANCE):
            problems.append("test predictions differ from the frozen cell")
        for name in sim.SIGNALS:
            if not np.allclose(state["sigma"]["test"][name],
                               saved[f"sigma_{name}"].to_numpy(), atol=TOLERANCE):
                problems.append(f"sigma_{name} differs from the frozen cell")
        quantiles = quantiles_for_cell(state, audit["alpha"])
        for name in sim.SIGNALS:
            if not np.isclose(quantiles[name]["q_absolute"], audit["conformal_q"][name],
                              atol=TOLERANCE):
                problems.append(f"conformal_q[{name}] differs from the frozen cell")
        if problems:
            failures.append({"cell": str(folder), "reason": "; ".join(sorted(set(problems)))})
            continue

        for row in score_cell(saved, quantiles, "fixed_pki8"):
            rows.append({"target": target, "protocol": protocol, "seed": seed, **row})
        if position % 20 == 0 or position == len(cells):
            print(f"  {position}/{len(cells)} cells, "
                  f"{time.perf_counter() - started:.0f}s, {len(failures)} failures", flush=True)

    per_cell = pd.DataFrame(rows)
    per_cell.to_csv(args.out / f"signed_conformal_per_cell_{args.tag}.csv", index=False)
    if failures:
        pd.DataFrame(failures).to_csv(
            args.out / f"signed_conformal_failures_{args.tag}.csv", index=False)
        print(f"\n{len(failures)} cells failed a gate and were excluded", flush=True)
    if per_cell.empty:
        raise SystemExit("no cell survived the gates")

    # ---- aggregate exactly as screening_readout.py does ------------------
    usable = per_cell[~per_cell.degenerate_pool]
    clusters = build_clusters(args.overlap, sorted(usable.target.unique())) \
        if args.overlap and args.overlap.exists() else {t: t for t in usable.target.unique()}
    summary = []
    for (protocol, signal), block in usable[usable.signal != "none"].groupby(
            ["protocol", "signal"]):
        base = usable[(usable.protocol == protocol) & (usable.strategy == "predicted_activity")]
        baseline = base.groupby("target")[list(METRICS)].mean()
        stats = []
        for strategy in ("lower_bound_two_sided", "lower_bound_one_sided"):
            arm = block[block.strategy == strategy].groupby("target")[list(METRICS)].mean()
            common = baseline.index.intersection(arm.index)
            for metric in METRICS:
                delta = (arm.loc[common, metric] - baseline.loc[common, metric]).dropna()
                if len(delta) < 2:
                    continue
                series = pd.Series(delta.index.map(clusters), index=delta.index)
                result = bootstrap(delta, series)
                stats.append({"protocol": protocol, "signal": signal, "strategy": strategy,
                              "metric": metric,
                              "baseline_mean": float(baseline.loc[common, metric].mean()),
                              "strategy_mean": float(arm.loc[common, metric].mean()),
                              "delta": result["mean"], "ci_low": result["cluster_ci_low"],
                              "ci_high": result["cluster_ci_high"], "p": result["p_two_sided"],
                              "wins": result["wins"], "n_targets": result["n_targets"],
                              "n_clusters": result["n_clusters"],
                              "mean_q": float(block[block.strategy == strategy].q.mean())})
        if not stats:
            continue
        table = pd.DataFrame(stats)
        for metric, chunk in table.groupby("metric"):
            table.loc[chunk.index, "p_holm"] = holm(chunk.p.to_numpy())
        summary.append(table)

    if not summary:
        raise SystemExit("no (protocol, signal) block had two comparable targets; "
                         "this is expected only for a --limit smoke run")
    endpoints = pd.concat(summary, ignore_index=True)
    endpoints.to_csv(args.out / f"signed_conformal_endpoints_{args.tag}.csv", index=False)

    pd.set_option("display.width", 220)
    print("\n=== post-hoc sensitivity: one-sided vs two-sided conformal lower bound ===")
    show = endpoints[(endpoints.metric.isin(["precision_at_k", "novel_scaffold_share"]))]
    print(show[["protocol", "signal", "strategy", "metric", "baseline_mean", "strategy_mean",
                "delta", "ci_low", "ci_high", "p_holm", "wins", "n_targets", "mean_q"]]
          .sort_values(["metric", "protocol", "signal", "strategy"]).to_string(index=False))
    print(f"\nwrote {args.out}/signed_conformal_endpoints_{args.tag}.csv")


if __name__ == "__main__":
    main()
