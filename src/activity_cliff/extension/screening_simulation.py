"""Stage 4: does an uncertainty estimate change which molecules a screening campaign buys?

A retrospective simulation, per target and protocol. The candidate pool is the held-out
test partition. A strategy may use every candidate's structure and the labels of the fit,
validation and calibration molecules. It may not use any test label -- not the candidate's
own potency, not the cliff column, not how many actives the pool contains.

Everything below was fixed in `docs/protocols/EXTENSION_PROTOCOL.md` §5 before any screening number was
computed: the definition of an active, the budgets, the six strategies, the five
uncertainty signals, the rule that turns a raw signal into a standard deviation in pKi
units, the primary metric, and the harm endpoint.

Partition roles, each used once
-------------------------------
  fit          base models, out-of-fold residuals, the learned signal combination
  validation   the base model's C, the isotonic signal -> sigma map, kappa and rho
  calibration  the split-conformal quantile for the lower prediction bound
  test         reporting only

Outputs, per cell, under <out>/<target>/<protocol>/<seed>/
  screening_metrics.csv      one row per strategy x budget
  screening_curve.csv        cumulative actives against rank, on a budget grid
  screening_selection.csv    which molecules each strategy picked at the primary budget
  screening_signals.csv      per-molecule predictions, signals and calibrated sigma
  screening_audit.json       provenance, chosen kappa/rho, partition sizes

Run:
  python -m activity_cliff.extension.screening_simulation \
      --data data --glob 'CHEMBL*.csv' --out $RESULTS/screening \
      --protocols official scaffold --seeds 42 43 44
"""
from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
import platform
import sys
import tempfile
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd
import sklearn
from rdkit import rdBase
from sklearn.ensemble import GradientBoostingRegressor, RandomForestRegressor
from sklearn.isotonic import IsotonicRegression
from sklearn.model_selection import GroupKFold, KFold


from activity_cliff.common import (conformal_q, fit_predict, load_target, neighbors,
                    rmse, similarity, split_indices, weighted)

# --------------------------------------------------------------------------- #
# Pre-registered constants.  None of these may be changed after a test number has
# been read; `docs/protocols/EXTENSION_PROTOCOL.md` §5 is the record of what they were.
# --------------------------------------------------------------------------- #
ACTIVE_PKI = 8.0                 # primary: Ki or EC50 <= 10 nM
ACTIVE_QUANTILE = 0.90           # secondary: 90th percentile of fit u validation potency
PRIMARY_BUDGET_FRACTION = 0.05
PRIMARY_BUDGET_FLOOR = 10
BUDGET_FRACTIONS = (0.01, 0.02, 0.05, 0.10, 0.20, 0.50)
BUDGET_ABSOLUTE = (10, 25, 50, 100)
KAPPA_GRID = (0.25, 0.5, 1.0)
RHO_GRID = (0.1, 0.2, 0.3)
ALPHA = 0.10                     # lower prediction bound level
N_RANDOM_DRAWS = 1000
MIN_ACTIVES = 5                  # pools outside this are reported as degenerate
MAX_ACTIVE_SHARE = 0.95
SVR_GRID = (0.3, 1.0, 3.0, 10.0, 30.0)
K_NEIGHBOURS = 16
SIGNALS = ("forest_variance", "local_dispersion", "nn_dissimilarity",
           "local_abs_residual", "learned")
PRIMARY_SIGNAL = "forest_variance"   # declared in advance: the textbook estimator that
                                     # matched the project's own statistic (N11)


# --------------------------------------------------------------------------- #
# Signals
# --------------------------------------------------------------------------- #
def neighbourhood_signals(query_bits, fit_bits, fit_y, oof_residual, k=K_NEIGHBOURS):
    """Label-free difficulty signals: the query structure and fitting labels only."""
    idx, sims = neighbors(query_bits, fit_bits, k)
    values = fit_y[idx]
    mean = weighted(values, sims)
    second = weighted(values ** 2, sims)
    return pd.DataFrame({
        "nn_similarity": sims[:, 0],
        "nn_dissimilarity": 1.0 - sims[:, 0],
        "local_mean": mean,
        "local_dispersion": np.sqrt(np.maximum(0.0, second - mean ** 2)),
        "local_abs_residual": weighted(np.abs(oof_residual)[idx], sims),
    })


def out_of_fold_residuals(bits, y, fit, groups, protocol, seed, model, params, jobs):
    """Residuals on the fitting partition, each obtained without fitting on that molecule."""
    if protocol == "scaffold":
        folds = GroupKFold(n_splits=3).split(fit, groups=groups[fit])
    else:
        folds = KFold(n_splits=3, shuffle=True, random_state=seed).split(fit)
    residual = np.empty(len(fit))
    for train_part, held in folds:
        pred, = fit_predict(model, params, bits, y, fit[train_part], [fit[held]], seed, jobs)
        residual[held] = y[fit[held]] - pred
    return residual


# --------------------------------------------------------------------------- #
# Strategies
# --------------------------------------------------------------------------- #
def rank_scores(strategy, pred, sigma, lower, reliability, kappa, rho, rng):
    """A score whose descending order is the strategy's purchase order.

    Returns (scores, mask) where mask marks candidates the strategy refuses to buy at
    any budget; refused candidates are ranked last in a fixed, reproducible order.
    """
    n = len(pred)
    keep = np.ones(n, dtype=bool)
    if strategy == "random":
        scores = rng.permutation(n).astype(float)
    elif strategy == "predicted_activity":
        scores = pred.copy()
    elif strategy == "uncertainty_penalised":
        scores = pred - kappa * sigma
    elif strategy == "lower_bound":
        scores = lower.copy()
    elif strategy == "reliability_filtered":
        # Discard the least reliable rho fraction, then rank what is left by predicted
        # activity. The filter uses the calibrated sigma, so "least reliable" is a
        # statement in pKi units, not in whatever units the raw signal happened to have.
        cut = np.quantile(reliability, 1.0 - rho)
        keep = reliability <= cut
        scores = np.where(keep, pred, -np.inf)
    elif strategy == "optimistic":
        scores = pred + kappa * sigma
    else:
        raise ValueError(strategy)
    return scores, keep


def purchase_order(scores, rng):
    """Descending order of scores with ties broken at random, reproducibly."""
    jitter = rng.random(len(scores))
    return np.lexsort((jitter, -scores))


# --------------------------------------------------------------------------- #
# Metrics
# --------------------------------------------------------------------------- #
def budgets_for(n_pool):
    grid = {int(np.ceil(f * n_pool)) for f in BUDGET_FRACTIONS}
    grid |= {k for k in BUDGET_ABSOLUTE if k <= n_pool}
    grid = sorted(b for b in grid if 1 <= b <= n_pool)
    return grid


def primary_budget(n_pool):
    return int(min(n_pool, max(PRIMARY_BUDGET_FLOOR,
                               int(np.ceil(PRIMARY_BUDGET_FRACTION * n_pool)))))


def evaluate_selection(order, k, active, potency, cliff, scaffold, fit_scaffolds, n_pool):
    picked = order[:k]
    n_active = int(active.sum())
    hits = int(active[picked].sum())
    ideal = np.sort(potency)[::-1][:k]
    scaffolds_picked = set(scaffold[picked])
    return {
        "k": k,
        "precision_at_k": hits / k,
        "recall_at_k": hits / n_active if n_active else np.nan,
        "n_actives_found": hits,
        "enrichment_factor": (hits / k) / (n_active / n_pool) if n_active else np.nan,
        "topk_regret": float(ideal.mean() - potency[picked].mean()),
        "mean_potency_selected": float(potency[picked].mean()),
        "max_potency_selected": float(potency[picked].max()),
        "cliff_share_selected": float(cliff[picked].mean()),
        "n_cliff_selected": int(cliff[picked].sum()),
        "n_scaffolds_selected": len(scaffolds_picked),
        "scaffold_coverage": len(scaffolds_picked) / k,
        "novel_scaffold_share": float(np.mean([s not in fit_scaffolds for s in scaffold[picked]])),
    }


def random_expectation(k, n_active, n_pool, potency, cliff, scaffold, fit_scaffolds, rng):
    """Exact expectations where they are available, Monte Carlo for the rest."""
    draws = [rng.permutation(n_pool)[:k] for _ in range(N_RANDOM_DRAWS)]
    precision = n_active * k / n_pool / k  # = n_active / n_pool, exact
    ideal = np.sort(potency)[::-1][:k].mean()
    return {
        "k": k,
        "precision_at_k": n_active / n_pool,
        "recall_at_k": k / n_pool if n_active else np.nan,
        "n_actives_found": n_active * k / n_pool,
        "enrichment_factor": 1.0 if n_active else np.nan,
        "topk_regret": float(ideal - potency.mean()),
        "mean_potency_selected": float(potency.mean()),
        "max_potency_selected": float(np.mean([potency[d].max() for d in draws])),
        "cliff_share_selected": float(cliff.mean()),
        "n_cliff_selected": float(cliff.sum() * k / n_pool),
        "n_scaffolds_selected": float(np.mean([len(set(scaffold[d])) for d in draws])),
        "scaffold_coverage": float(np.mean([len(set(scaffold[d])) for d in draws]) / k),
        "novel_scaffold_share": float(np.mean([s not in fit_scaffolds for s in scaffold])),
        "_precision_check": precision,
    }


def area_under_risk_coverage(signal, abs_error):
    """Mean risk over all coverage levels when molecules are dropped worst-signal first."""
    order = np.argsort(signal, kind="stable")
    ordered = abs_error[order]
    counts = np.arange(1, len(ordered) + 1)
    return float((np.cumsum(ordered) / counts).mean())


# --------------------------------------------------------------------------- #
# One cell
# --------------------------------------------------------------------------- #
def run_cell(path: Path, out: Path, seed: int, protocol: str, jobs: int) -> dict:
    t0 = time.perf_counter()
    data, bits = load_target(path)
    y = data.y_p.to_numpy()
    cliff = data.cliff.to_numpy(bool)
    scaffold = data.scaffold.to_numpy()
    fit, val, cal, test = split_indices(data, seed, protocol)
    folder = out / path.stem / protocol / str(seed)
    folder.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)

    audit = {
        "target": path.stem, "protocol": protocol, "seed": seed,
        "data_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "sklearn": sklearn.__version__, "rdkit": rdBase.rdkitVersion,
        "python": platform.python_version(),
        "n_fit": len(fit), "n_val": len(val), "n_cal": len(cal), "n_test": len(test),
        "active_definition_primary": f"pKi >= {ACTIVE_PKI}",
        "active_definition_secondary": f"quantile {ACTIVE_QUANTILE} of fit+validation potency",
        "alpha": ALPHA, "k_neighbours": K_NEIGHBOURS,
    }

    # ---- base model: C on validation only --------------------------------
    trials = [(rmse(y[val], fit_predict("SVR", {"C": c}, bits, y, fit, [val], seed, jobs)[0]), c)
              for c in SVR_GRID]
    val_rmse, best_c = min(trials, key=lambda z: z[0])
    audit["svr_C"] = best_c
    audit["svr_validation_rmse"] = val_rmse

    roles = {"val": val, "cal": cal, "test": test}
    preds = dict(zip(roles, fit_predict("SVR", {"C": best_c}, bits, y, fit,
                                        [roles[r] for r in roles], seed, jobs)))

    # ---- random forest: the ensemble-variance signal and a second predictor
    forest = RandomForestRegressor(n_estimators=400, min_samples_leaf=1, max_features=0.3,
                                   random_state=seed, n_jobs=jobs).fit(bits[fit], y[fit])
    tree_pred = {r: np.stack([t.predict(bits[idx]) for t in forest.estimators_])
                 for r, idx in roles.items()}
    forest_variance = {r: tree_pred[r].var(axis=0) for r in roles}
    forest_pred = {r: tree_pred[r].mean(axis=0) for r in roles}

    # ---- neighbourhood signals, from fitting labels only -----------------
    oof = out_of_fold_residuals(bits, y, fit, scaffold, protocol, seed, "SVR",
                                {"C": best_c}, jobs)
    signal_frames = {r: neighbourhood_signals(bits[idx], bits[fit], y[fit], oof)
                     for r, idx in roles.items()}
    for r in roles:
        signal_frames[r]["forest_variance"] = forest_variance[r]

    # ---- learned combination, trained on the fitting partition only ------
    fit_signals = neighbourhood_signals(bits[fit], bits[fit], y[fit], oof)
    fit_signals["forest_variance"] = np.stack(
        [t.predict(bits[fit]) for t in forest.estimators_]).var(axis=0)
    learner_columns = ["nn_dissimilarity", "local_dispersion", "local_abs_residual",
                       "forest_variance"]
    learner = GradientBoostingRegressor(random_state=seed, n_estimators=200, max_depth=3)
    learner.fit(fit_signals[learner_columns], np.abs(oof))
    for r in roles:
        signal_frames[r]["learned"] = learner.predict(signal_frames[r][learner_columns])

    # ---- signal -> sigma in pKi units, isotonic on validation ------------
    # A raw score is not a standard deviation.  Each signal is mapped monotonically to
    # the absolute residual it predicts, on the validation partition, and that map is
    # then applied unchanged to calibration and test.  Nothing is subtracted from a
    # predicted activity until this has happened.
    val_abs_error = np.abs(y[val] - preds["val"])
    sigma = {r: {} for r in roles}
    calibration_fit = {}
    for name in SIGNALS:
        iso = IsotonicRegression(out_of_bounds="clip", increasing=True)
        iso.fit(signal_frames["val"][name].to_numpy(), val_abs_error)
        for r in roles:
            raw = iso.predict(signal_frames[r][name].to_numpy())
            # an absolute residual is a half-normal draw: E|e| = sigma sqrt(2/pi)
            sigma[r][name] = np.maximum(raw, 1e-6) * np.sqrt(np.pi / 2.0)
        calibration_fit[name] = {
            "validation_spearman_signal_vs_abs_error": float(
                pd.Series(signal_frames["val"][name]).corr(pd.Series(val_abs_error), method="spearman")),
            "validation_sigma_mean": float(sigma["val"][name].mean()),
        }
    audit["signal_calibration"] = calibration_fit

    # ---- conformal lower bound, quantile from calibration only -----------
    lower = {}
    for name in SIGNALS:
        scale_cal = sigma["cal"][name]
        q = conformal_q(np.abs(y[cal] - preds["cal"]) / scale_cal, alpha=ALPHA)
        for r in roles:
            lower.setdefault(name, {})[r] = preds[r] - q * sigma[r][name]
        audit.setdefault("conformal_q", {})[name] = q

    # ---- what counts as active -------------------------------------------
    train_pool = np.concatenate([fit, val])
    secondary_threshold = float(np.quantile(y[train_pool], ACTIVE_QUANTILE))
    audit["active_threshold_secondary_value"] = secondary_threshold
    definitions = {"fixed_pki8": ACTIVE_PKI, "train_quantile90": secondary_threshold}

    fit_scaffolds = set(scaffold[fit])
    rows, curves, selections = [], [], []

    for definition, threshold in definitions.items():
        for role_name, report_index in (("validation", val), ("test", test)):
            pool_y = y[report_index]
            active = pool_y >= threshold
            n_pool, n_active = len(pool_y), int(active.sum())
            degenerate = n_active < MIN_ACTIVES or n_active > MAX_ACTIVE_SHARE * n_pool
            pool_cliff = cliff[report_index]
            pool_scaffold = scaffold[report_index]
            role = "val" if role_name == "validation" else "test"
            abs_error = np.abs(pool_y - preds[role])
            grid = budgets_for(n_pool)
            kprim = primary_budget(n_pool)
            if kprim not in grid:
                grid = sorted(set(grid) | {kprim})

            for name in SIGNALS:
                sig = sigma[role][name]
                for kappa in KAPPA_GRID:
                    for rho in RHO_GRID:
                        for strategy in ("random", "predicted_activity", "uncertainty_penalised",
                                         "lower_bound", "reliability_filtered", "optimistic"):
                            # the baseline and random do not depend on the signal or the knobs
                            if strategy in ("random", "predicted_activity") and (
                                    name != SIGNALS[0] or kappa != KAPPA_GRID[0] or rho != RHO_GRID[0]):
                                continue
                            if strategy in ("uncertainty_penalised", "optimistic") and rho != RHO_GRID[0]:
                                continue
                            if strategy == "lower_bound" and (kappa != KAPPA_GRID[0]
                                                              or rho != RHO_GRID[0]):
                                continue
                            if strategy == "reliability_filtered" and kappa != KAPPA_GRID[0]:
                                continue
                            # Python's hash() of a string is salted per process, so it
                            # cannot seed anything that has to reproduce. Derive the seed
                            # from a digest of the cell identity instead.
                            tag = f"{path.stem}|{protocol}|{seed}|{strategy}|{name}|{kappa}|{rho}"
                            srng = np.random.default_rng(
                                int.from_bytes(hashlib.sha256(tag.encode()).digest()[:8], "big"))
                            scores, keep = rank_scores(strategy, preds[role], sig,
                                                       lower[name][role], sig, kappa, rho, srng)
                            order = purchase_order(scores, srng)
                            for k in grid:
                                if strategy == "random":
                                    metrics = random_expectation(
                                        k, n_active, n_pool, pool_y, pool_cliff,
                                        pool_scaffold, fit_scaffolds, srng)
                                else:
                                    metrics = evaluate_selection(
                                        order, k, active, pool_y, pool_cliff, pool_scaffold,
                                        fit_scaffolds, n_pool)
                                rows.append({
                                    "target": path.stem, "protocol": protocol, "seed": seed,
                                    "partition": role_name, "active_definition": definition,
                                    "active_threshold": threshold, "signal": name,
                                    "strategy": strategy, "kappa": kappa, "rho": rho,
                                    "n_pool": n_pool, "n_active": n_active,
                                    "active_share": n_active / n_pool,
                                    "degenerate_pool": degenerate,
                                    "is_primary_budget": k == kprim,
                                    "n_refused": int((~keep).sum()),
                                    **metrics})
                            if role_name == "test" and definition == "fixed_pki8":
                                cum = np.cumsum(active[order])
                                curves.append(pd.DataFrame({
                                    "target": path.stem, "protocol": protocol, "seed": seed,
                                    "signal": name, "strategy": strategy, "kappa": kappa,
                                    "rho": rho, "rank": grid,
                                    "cumulative_actives": cum[np.array(grid) - 1],
                                    "n_active": n_active, "n_pool": n_pool}))
                                if name == PRIMARY_SIGNAL:
                                    picked = order[:kprim]
                                    selections.append(pd.DataFrame({
                                        "target": path.stem, "protocol": protocol, "seed": seed,
                                        "signal": name, "strategy": strategy, "kappa": kappa,
                                        "rho": rho,
                                        "smiles": data.canonical.iloc[report_index].to_numpy()[picked],
                                        "potency": pool_y[picked], "prediction": preds[role][picked],
                                        "sigma": sig[picked], "is_active": active[picked],
                                        "is_cliff": pool_cliff[picked],
                                        "scaffold": pool_scaffold[picked],
                                        "scaffold_novel": [s not in fit_scaffolds
                                                           for s in pool_scaffold[picked]]}))
                # risk-coverage for the signal itself, on the reported partition
                rows.append({
                    "target": path.stem, "protocol": protocol, "seed": seed,
                    "partition": role_name, "active_definition": definition,
                    "active_threshold": threshold, "signal": name,
                    "strategy": "_risk_coverage", "kappa": np.nan, "rho": np.nan,
                    "n_pool": n_pool, "n_active": n_active,
                    "active_share": n_active / n_pool, "degenerate_pool": degenerate,
                    "is_primary_budget": False, "n_refused": 0, "k": n_pool,
                    "aurc_abs_error": area_under_risk_coverage(sig, abs_error),
                    "spearman_sigma_vs_abs_error": float(
                        pd.Series(sig).corr(pd.Series(abs_error), method="spearman")),
                })

    metrics = pd.DataFrame(rows)

    # ---- kappa and rho are chosen on the validation partition, then frozen
    chosen = {}
    for name in SIGNALS:
        v = metrics[(metrics.partition == "validation") & (metrics.signal == name)
                    & (metrics.active_definition == "fixed_pki8") & metrics.is_primary_budget]
        for strategy, knob in (("uncertainty_penalised", "kappa"), ("optimistic", "kappa"),
                               ("reliability_filtered", "rho")):
            sub = v[v.strategy == strategy]
            if sub.empty or sub.precision_at_k.isna().all():
                chosen[f"{name}:{strategy}"] = {knob: float(KAPPA_GRID[0] if knob == "kappa" else RHO_GRID[0])}
                continue
            best = sub.sort_values(["precision_at_k", knob], ascending=[False, True]).iloc[0]
            chosen[f"{name}:{strategy}"] = {knob: float(best[knob]),
                                            "validation_precision_at_k": float(best.precision_at_k)}
    audit["selected_knobs"] = chosen
    metrics["selected_on_validation"] = False
    for key, value in chosen.items():
        name, strategy = key.split(":")
        knob = "kappa" if "kappa" in value else "rho"
        mask = (metrics.signal == name) & (metrics.strategy == strategy) & (metrics[knob] == value[knob])
        metrics.loc[mask, "selected_on_validation"] = True
    # random, the baseline, the conformal lower bound and the risk-coverage rows carry no
    # knob to select, so they are always the reported configuration.
    metrics.loc[metrics.strategy.isin(["random", "predicted_activity", "lower_bound",
                                       "_risk_coverage"]), "selected_on_validation"] = True

    metrics.to_csv(folder / "screening_metrics.csv", index=False)
    if curves:
        pd.concat(curves, ignore_index=True).to_csv(folder / "screening_curve.csv", index=False)
    if selections:
        pd.concat(selections, ignore_index=True).to_csv(folder / "screening_selection.csv", index=False)

    per_molecule = pd.DataFrame({
        "target": path.stem, "protocol": protocol, "seed": seed, "partition": "test",
        "smiles": data.canonical.iloc[test].to_numpy(), "potency": y[test],
        "prediction": preds["test"], "forest_prediction": forest_pred["test"],
        "abs_error": np.abs(y[test] - preds["test"]), "cliff": cliff[test],
        "scaffold": scaffold[test],
        "scaffold_in_fit": [s in fit_scaffolds for s in scaffold[test]],
    })
    for name in SIGNALS:
        per_molecule[f"raw_{name}"] = signal_frames["test"][name].to_numpy()
        per_molecule[f"sigma_{name}"] = sigma["test"][name]
        per_molecule[f"lower_{name}"] = lower[name]["test"]
    per_molecule.to_csv(folder / "screening_signals.csv", index=False)

    audit["seconds"] = round(time.perf_counter() - t0, 1)
    (folder / "screening_audit.json").write_text(json.dumps(audit, indent=2, default=float))
    test_primary = metrics[(metrics.partition == "test") & metrics.is_primary_budget
                           & (metrics.active_definition == "fixed_pki8")
                           & (metrics.signal == PRIMARY_SIGNAL) & metrics.selected_on_validation]
    print(f"  {path.stem} {protocol} s{seed} pool={len(test)} "
          f"actives={int((y[test] >= ACTIVE_PKI).sum())} K={primary_budget(len(test))} "
          f"baseline P@K={test_primary[test_primary.strategy=='predicted_activity'].precision_at_k.mean():.3f} "
          f"({audit['seconds']}s)", flush=True)
    return audit


def validate(folder: Path, target: str, protocol: str, seed: int) -> None:
    audit = json.loads((folder / "screening_audit.json").read_text())
    assert audit["target"] == target and audit["protocol"] == protocol and audit["seed"] == seed
    assert audit["sklearn"] == sklearn.__version__ and audit["rdkit"] == rdBase.rdkitVersion
    m = pd.read_csv(folder / "screening_metrics.csv")
    assert len(m) and set(m.target) == {target}
    assert {"validation", "test"} <= set(m.partition)
    assert pd.read_csv(folder / "screening_signals.csv").smiles.is_unique


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", required=True, type=Path)
    ap.add_argument("--glob", default="*.csv")
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--targets", nargs="*")
    ap.add_argument("--protocols", nargs="+", default=["official", "scaffold"])
    ap.add_argument("--seeds", nargs="+", type=int, default=[42, 43, 44])
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--shards", type=int, default=1)
    args = ap.parse_args()

    targets = sorted(p for p in args.data.glob(args.glob) if not p.name.startswith("."))
    if args.targets:
        wanted = set(args.targets)
        targets = [p for p in targets if p.stem in wanted]
    if not targets:
        raise SystemExit(f"no targets under {args.data} matching {args.glob}")
    args.out.mkdir(parents=True, exist_ok=True)

    cells = [(p, protocol, seed) for protocol in args.protocols
             for seed in args.seeds for p in targets]
    mine = cells[args.shard::args.shards]
    print(f"[screening] shard {args.shard}/{args.shards}: {len(mine)} of {len(cells)} cells",
          flush=True)

    failures, done, skipped = [], 0, 0
    for p, protocol, seed in mine:
        dest = args.out / p.stem / protocol / str(seed)
        dest.parent.mkdir(parents=True, exist_ok=True)
        with (dest.parent / f".{seed}.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            try:
                if dest.exists():
                    validate(dest, p.stem, protocol, seed)
                    skipped += 1
                    continue
                with tempfile.TemporaryDirectory(dir=args.out, prefix=".stage-") as tmp:
                    stage = Path(tmp)
                    run_cell(p, stage, seed, protocol, args.jobs)
                    folder = stage / p.stem / protocol / str(seed)
                    validate(folder, p.stem, protocol, seed)
                    os.rename(folder, dest)
                done += 1
            except Exception:
                failures.append([p.stem, protocol, seed, traceback.format_exc()])
                print("FAILED", p.stem, protocol, seed, flush=True)
                print(failures[-1][3], flush=True)

    (args.out / f"failures_screening_{args.shard}.json").write_text(json.dumps(failures, indent=2))
    print(f"[screening] shard {args.shard}: {done} computed, {skipped} present, "
          f"{len(failures)} failed", flush=True)
    if failures:
        sys.exit(1)


if __name__ == "__main__":
    main()
