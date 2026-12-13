"""Can hard molecules be identified before their activity is measured?

Findings 4 and 5 in FINDINGS.md imply that cliff error is largely a property of
the *neighbourhood* a molecule falls into rather than of the molecule's label:
error is inflated where the local label distribution is dispersed, and a
substantial part of that inflation is unavoidable. If so, difficulty should be
predictable from training data alone, without the molecule's own measurement.
That is the practically useful question, because a prospective user has the
structure but not the activity.

What is computed
----------------
For every evaluated molecule, features that use the structure and the *training*
labels but never the molecule's own label:

  nn_similarity        Tanimoto to the most similar fitting molecule
  mean_similarity_k    mean similarity over the k nearest fitting molecules
  local_dispersion_k   similarity-weighted standard deviation of the fitting
                       labels in the neighbourhood (the central quantity)
  local_abs_residual_k similarity-weighted mean |out-of-fold residual| of the
                       neighbours, i.e. how badly the model does near here
  local_cliff_density  share of neighbour pairs in the neighbourhood that are
                       themselves a cliff pair by the benchmark's potency rule,
                       computed from training labels only
  forest_variance      spread of the random-forest ensemble over its trees

Out-of-fold residuals come from cross-fitting inside the fitting partition, so no
reference contributes its own error. A learned difficulty model (gradient
boosting on the features above) is trained on the validation partition against
observed absolute error, and never sees calibration or test labels.

Three things are then measured:

1. *Explanation.* Does local dispersion account for the cliff/non-cliff error
   gap? The gap is recomputed after stratifying on dispersion, which tests
   whether "cliff molecules are hard" reduces to "locally heterogeneous
   neighbourhoods are hard".
2. *Ranking.* Spearman correlation of each difficulty signal with absolute
   error, and risk--coverage behaviour for selective prediction.
3. *Calibration.* Split-conformal intervals with several scale functions,
   reporting marginal coverage, coverage conditional on the cliff subsets, and
   mean width. Conditional coverage is the quantity that matters: a constant
   width achieves nominal marginal coverage while under-covering exactly the
   molecules a chemist cares about.

Partition discipline
--------------------
fitting -> models and out-of-fold residuals; validation -> hyperparameters and
the difficulty model; calibration -> conformal quantiles only; test -> reporting
only. In ``--development`` mode the calibration partition stands in for test so
that design choices are made without touching test, and the conformal quantile is
then taken from validation to keep the two roles separate.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import platform
import time

import numpy as np
import pandas as pd
from rdkit import rdBase
from scipy.stats import spearmanr
from sklearn.ensemble import HistGradientBoostingRegressor, RandomForestRegressor
from sklearn.model_selection import GroupKFold, KFold
from sklearn.svm import SVR

import sklearn
from activity_cliff.experiments.baselines import TIGHT_THRESHOLDS, tight_cliff_mask
from activity_cliff.common import conformal_q, load_target, neighbors, rmse, similarity, split_indices

NEIGHBOURHOOD_SIZES = (5, 16, 50)
ALPHA = 0.1


def interval_score(y, lo, hi, alpha=ALPHA):
    """Winkler interval score: width plus a penalty for each miss, scaled by 2/alpha.

    A proper scoring rule, so it rewards narrow intervals only when they still
    cover. Lower is better. Reported because coverage alone can be achieved by
    making every interval wide.
    """
    width = hi - lo
    below = np.maximum(lo - y, 0.0)
    above = np.maximum(y - hi, 0.0)
    return width + (2.0 / alpha) * (below + above)


def risk_coverage(signal, abs_error, orientation):
    """Selective-prediction risk as coverage falls, with the signal oriented so
    that larger means more difficult. `orientation` comes from validation data, so
    the sign is never chosen using the evaluated partition."""
    oriented = signal * orientation
    order = np.argsort(oriented, kind="stable")      # easiest first
    kept = abs_error[order]
    risk = np.cumsum(kept) / np.arange(1, len(kept) + 1)
    return risk


# --------------------------------------------------------------------------- #
# Label-free difficulty features
# --------------------------------------------------------------------------- #
def weighted_stats(values: np.ndarray, sims: np.ndarray, power: int = 4):
    """Similarity-weighted mean and standard deviation over neighbours."""
    w = np.maximum(sims, 1e-8) ** power
    w = w / w.sum(1, keepdims=True)
    mean = (w * values).sum(1)
    var = np.maximum((w * (values - mean[:, None]) ** 2).sum(1), 0.0)
    return mean, np.sqrt(var)


def difficulty_features(query_bits, fit_bits, fit_y, oof_residual, max_k=50) -> pd.DataFrame:
    ids, sims = neighbors(query_bits, fit_bits, max_k)
    columns = {"nn_similarity": sims[:, 0]}
    for k in NEIGHBOURHOOD_SIZES:
        kk = min(k, sims.shape[1])
        sub_ids, sub_sims = ids[:, :kk], sims[:, :kk]
        labels = fit_y[sub_ids]
        mean, dispersion = weighted_stats(labels, sub_sims)
        columns[f"mean_similarity_{k}"] = sub_sims.mean(1)
        columns[f"local_mean_{k}"] = mean
        columns[f"local_dispersion_{k}"] = dispersion
        columns[f"local_range_{k}"] = labels.max(1) - labels.min(1)
        columns[f"local_abs_residual_{k}"] = weighted_stats(np.abs(oof_residual[sub_ids]), sub_sims)[0]
        # Share of neighbour pairs that are a cliff pair by the potency rule,
        # using training labels only.
        gaps = np.abs(labels[:, :, None] - labels[:, None, :]) > 1.0
        columns[f"local_cliff_density_{k}"] = gaps.sum((1, 2)) / max(kk * (kk - 1), 1)
    return pd.DataFrame(columns)


FEATURE_ORDER = (["nn_similarity"] +
                 [f"{name}_{k}" for k in NEIGHBOURHOOD_SIZES
                  for name in ("mean_similarity", "local_mean", "local_dispersion",
                               "local_range", "local_abs_residual", "local_cliff_density")])


# --------------------------------------------------------------------------- #
# Conformal scales
# --------------------------------------------------------------------------- #
def scales(frame: pd.DataFrame, predicted_error: np.ndarray, floor: float = 0.15) -> dict:
    """Candidate positive scale functions for normalised conformal prediction."""
    return {
        "constant": np.ones(len(frame)),
        "similarity_only": floor + (1.0 - frame.nn_similarity.to_numpy()),
        "dispersion_only": floor + frame.local_dispersion_16.to_numpy(),
        "residual_only": floor + frame.local_abs_residual_16.to_numpy(),
        "similarity_plus_residual": floor + frame.local_abs_residual_16.to_numpy()
                                    + (1.0 - frame.nn_similarity.to_numpy()),
        "learned_error_model": floor + np.maximum(predicted_error, 0.0),
    }


def run_target(path, out, seed, protocol, jobs, development=False):
    t_start = time.perf_counter()
    data, bits = load_target(path)
    y = data.y_p.to_numpy()
    cliff_official = data.cliff.to_numpy(bool)
    fit, val, cal, te = split_indices(data, seed, protocol)
    folder = out / path.stem / protocol / str(seed)
    folder.mkdir(parents=True, exist_ok=True)

    report_index = cal if development else te
    quantile_index = val if development else cal
    subsets = {"official": cliff_official}
    for threshold in TIGHT_THRESHOLDS:
        subsets[f"tight{int(threshold * 100)}"] = tight_cliff_mask(bits, y, threshold)

    # ---- base model: Tanimoto SVR, C chosen on validation ----
    k_fit = similarity(bits[fit], bits[fit])
    k_val = similarity(bits[val], bits[fit])
    best = None
    for c in (0.3, 1, 3, 10, 30):
        model = SVR(kernel="precomputed", C=c, epsilon=0.1).fit(k_fit, y[fit])
        score = rmse(y[val], model.predict(k_val))
        if best is None or score < best[0]:
            best = (score, c)
    base_c = best[1]
    base = SVR(kernel="precomputed", C=base_c, epsilon=0.1).fit(k_fit, y[fit])
    predict = {name: base.predict(similarity(bits[idx], bits[fit]))
               for name, idx in (("val", val), ("quantile", quantile_index), ("report", report_index))}

    # ---- cross-fitted residuals inside the fitting partition ----
    if protocol == "scaffold":
        folds = GroupKFold(n_splits=3).split(fit, groups=data.scaffold.to_numpy()[fit])
    else:
        folds = KFold(n_splits=3, shuffle=True, random_state=seed).split(fit)
    oof = np.empty(len(fit))
    for inner_train, inner_test in folds:
        sub = SVR(kernel="precomputed", C=base_c, epsilon=0.1).fit(
            k_fit[np.ix_(inner_train, inner_train)], y[fit[inner_train]])
        oof[inner_test] = y[fit[inner_test]] - sub.predict(k_fit[np.ix_(inner_test, inner_train)])

    # ---- forest variance, a model-specific uncertainty signal ----
    forest = RandomForestRegressor(n_estimators=300, min_samples_leaf=1, max_features=0.5,
                                   random_state=seed, n_jobs=jobs).fit(bits[fit], y[fit])

    def forest_spread(idx):
        per_tree = np.stack([t.predict(bits[idx]) for t in forest.estimators_])
        return per_tree.std(0)

    features = {}
    for name, idx in (("val", val), ("quantile", quantile_index), ("report", report_index)):
        frame = difficulty_features(bits[idx], bits[fit], y[fit], oof)
        frame["forest_variance"] = forest_spread(idx)
        features[name] = frame

    # ---- learned difficulty model, trained inside the fitting partition ----
    # Training it on validation would be unsafe: in development mode the conformal
    # quantile also comes from validation, so the scale function would fit its own
    # calibration data and coverage collapses. Instead the model is trained on
    # cross-fitted fit-partition residuals, with each fold's features computed
    # against the other folds only, so no molecule is its own reference and
    # validation and calibration both stay untouched.
    if protocol == "scaffold":
        inner_folds = list(GroupKFold(n_splits=3).split(fit, groups=data.scaffold.to_numpy()[fit]))
    else:
        inner_folds = list(KFold(n_splits=3, shuffle=True, random_state=seed).split(fit))
    fit_frames, fit_targets = [], []
    for inner_train, inner_test in inner_folds:
        reference = fit[inner_train]
        held = fit[inner_test]
        sub_oof = oof[inner_train]
        frame = difficulty_features(bits[held], bits[reference], y[reference], sub_oof)
        sub_forest = RandomForestRegressor(n_estimators=120, min_samples_leaf=1, max_features=0.5,
                                           random_state=seed, n_jobs=jobs).fit(bits[reference], y[reference])
        per_tree = np.stack([t.predict(bits[held]) for t in sub_forest.estimators_])
        frame["forest_variance"] = per_tree.std(0)
        fit_frames.append(frame)
        fit_targets.append(np.abs(oof[inner_test]))
    error_columns = FEATURE_ORDER + ["forest_variance"]
    training_frame = pd.concat(fit_frames, ignore_index=True)
    error_model = HistGradientBoostingRegressor(max_iter=200, learning_rate=0.08,
                                                random_state=seed).fit(
        training_frame[error_columns].to_numpy(), np.concatenate(fit_targets))
    predicted_error = {name: error_model.predict(features[name][error_columns].to_numpy())
                       for name in features}

    # Orientation of every candidate difficulty signal, fixed on validation only.
    val_abs_error = np.abs(y[val] - predict["val"])
    orientations = {}
    for column in error_columns:
        values = features["val"][column].to_numpy()
        if np.ptp(values) == 0:
            orientations[column] = 1.0
            continue
        rho = spearmanr(values, val_abs_error).statistic
        orientations[column] = -1.0 if (rho is not None and rho < 0) else 1.0
    orientations["learned_error_model"] = 1.0

    # ---- 1. does dispersion explain the cliff gap? ----
    report_frame = features["report"]
    abs_error = np.abs(y[report_index] - predict["report"])
    cliff_here = cliff_official[report_index]
    rows_gap = []
    dispersion = report_frame.local_dispersion_16.to_numpy()
    try:
        strata = pd.qcut(dispersion, 4, labels=False, duplicates="drop")
    except ValueError:
        strata = np.zeros(len(dispersion), dtype=int)
    overall = {"target": path.stem, "protocol": protocol, "seed": seed, "stratum": "all",
               "n_cliff": int(cliff_here.sum()), "n_noncliff": int((~cliff_here).sum()),
               "rmse_cliff": rmse(y[report_index][cliff_here], predict["report"][cliff_here]),
               "rmse_noncliff": rmse(y[report_index][~cliff_here], predict["report"][~cliff_here]),
               "mean_dispersion_cliff": float(dispersion[cliff_here].mean()) if cliff_here.any() else np.nan,
               "mean_dispersion_noncliff": float(dispersion[~cliff_here].mean()) if (~cliff_here).any() else np.nan}
    overall["gap_ratio"] = overall["rmse_cliff"] / overall["rmse_noncliff"] if overall["rmse_noncliff"] else np.nan
    rows_gap.append(overall)
    for stratum in np.unique(strata):
        pick = strata == stratum
        c, nc = pick & cliff_here, pick & ~cliff_here
        if c.sum() < 5 or nc.sum() < 5:
            continue
        entry = {"target": path.stem, "protocol": protocol, "seed": seed, "stratum": f"q{int(stratum)}",
                 "n_cliff": int(c.sum()), "n_noncliff": int(nc.sum()),
                 "rmse_cliff": rmse(y[report_index][c], predict["report"][c]),
                 "rmse_noncliff": rmse(y[report_index][nc], predict["report"][nc]),
                 "mean_dispersion_cliff": float(dispersion[c].mean()),
                 "mean_dispersion_noncliff": float(dispersion[nc].mean())}
        entry["gap_ratio"] = entry["rmse_cliff"] / entry["rmse_noncliff"] if entry["rmse_noncliff"] else np.nan
        rows_gap.append(entry)

    # ---- 2. ranking quality of each difficulty signal ----
    rows_rank = []
    signals = {name: report_frame[name].to_numpy() for name in error_columns}
    signals["learned_error_model"] = predicted_error["report"]
    for name, values in signals.items():
        if np.ptp(values) == 0:
            continue
        rho = spearmanr(values, abs_error).statistic
        risk = risk_coverage(values, abs_error, orientations.get(name, 1.0))
        rows_rank.append({"target": path.stem, "protocol": protocol, "seed": seed, "signal": name,
                          "orientation": orientations.get(name, 1.0),
                          "spearman_vs_abs_error": float(rho),
                          "aurc_mae": float(risk.mean()),
                          "mae_at_coverage_50": float(risk[max(int(0.5 * len(risk)) - 1, 0)]),
                          "mae_at_coverage_80": float(risk[max(int(0.8 * len(risk)) - 1, 0)]),
                          "mae_full_coverage": float(risk[-1])})

    # ---- 3. conformal intervals: marginal and conditional coverage ----
    quantile_scales = scales(features["quantile"], predicted_error["quantile"])
    report_scales = scales(features["report"], predicted_error["report"])
    rows_cov = []
    for name in report_scales:
        sq = np.maximum(quantile_scales[name], 1e-6)
        sr = np.maximum(report_scales[name], 1e-6)
        q = conformal_q(np.abs(y[quantile_index] - predict["quantile"]) / sq, ALPHA)
        lo, hi = predict["report"] - q * sr, predict["report"] + q * sr
        covered = (y[report_index] >= lo) & (y[report_index] <= hi)
        width = hi - lo
        score = interval_score(y[report_index], lo, hi)
        entry = {"target": path.stem, "protocol": protocol, "seed": seed, "scale": name,
                 "quantile": float(q), "coverage": float(covered.mean()),
                 "mean_width": float(width.mean()), "median_width": float(np.median(width)),
                 "interval_score": float(score.mean()),
                 "n_report": len(report_index)}
        for subset, mask in subsets.items():
            pick = mask[report_index]
            entry[f"coverage_{subset}"] = float(covered[pick].mean()) if pick.any() else np.nan
            entry[f"width_{subset}"] = float(width[pick].mean()) if pick.any() else np.nan
            entry[f"interval_score_{subset}"] = float(score[pick].mean()) if pick.any() else np.nan
            entry[f"n_{subset}"] = int(pick.sum())
            entry[f"coverage_{subset}_complement"] = float(covered[~pick].mean()) if (~pick).any() else np.nan
        rows_cov.append(entry)

    audit = {"target": path.stem, "protocol": protocol, "seed": seed, "development": development,
             "reported_partition": "calibration" if development else "test",
             "quantile_partition": "validation" if development else "calibration",
             "data_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
             "base_model": f"SVR-Tanimoto(C={base_c})", "alpha": ALPHA,
             "n_fit": len(fit), "n_val": len(val), "n_cal": len(cal), "n_test": len(te),
             "rdkit": rdBase.rdkitVersion, "sklearn": sklearn.__version__,
             "python": platform.python_version(),
             "seconds": round(time.perf_counter() - t_start, 1)}
    (folder / "difficulty_audit.json").write_text(json.dumps(audit, indent=2))
    # ---- per-molecule records, so later analyses need no refitting ----
    # 'local_mean_16' is the similarity-weighted mean of the fitting labels around
    # the molecule. The deviation of the true label from it, y - local_mean, is the
    # quantity the cliff rule selects on, and comparing it with the model's own
    # error shows how far the model behaves like a local averager.
    per_molecule = pd.DataFrame({
        "target": path.stem, "protocol": protocol, "seed": seed,
        "partition": "calibration" if development else "test",
        "smiles": data.canonical.iloc[report_index].to_numpy(),
        "y": y[report_index], "prediction": predict["report"],
        "abs_error": abs_error, "cliff_official": cliff_here,
        "predicted_abs_error": predicted_error["report"],
    })
    for subset, mask in subsets.items():
        if subset != "official":
            per_molecule[f"cliff_{subset}"] = mask[report_index]
    for column in report_frame.columns:
        per_molecule[column] = report_frame[column].to_numpy()
    per_molecule["deviation_from_local_mean"] = y[report_index] - report_frame.local_mean_16.to_numpy()
    per_molecule["prediction_minus_local_mean"] = predict["report"] - report_frame.local_mean_16.to_numpy()
    suffix = "_dev" if development else ""
    per_molecule.to_csv(folder / f"per_molecule{suffix}.csv", index=False)
    pd.DataFrame(rows_gap).to_csv(folder / f"dispersion_gap{suffix}.csv", index=False)
    pd.DataFrame(rows_rank).to_csv(folder / f"difficulty_ranking{suffix}.csv", index=False)
    pd.DataFrame(rows_cov).to_csv(folder / f"conformal_coverage{suffix}.csv", index=False)
    print(f"{path.stem} {protocol} s{seed} gap={overall['gap_ratio']:.3f} "
          f"disp(cliff)={overall['mean_dispersion_cliff']:.3f} vs {overall['mean_dispersion_noncliff']:.3f} "
          f"({audit['seconds']}s)", flush=True)
    return rows_gap, rows_rank, rows_cov


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=pathlib.Path, default=pathlib.Path("data"))
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("results_difficulty"))
    parser.add_argument("--targets", nargs="*")
    parser.add_argument("--seeds", nargs="+", type=int, default=[42])
    parser.add_argument("--protocols", nargs="+", choices=["official", "scaffold"], default=["official"])
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--development", action="store_true")
    parser.add_argument("--tag", default="all")
    args = parser.parse_args()

    files = sorted(args.data.glob("CHEMBL*.csv"))
    if args.targets:
        files = [f for f in files if f.stem in args.targets]
    if not files:
        raise SystemExit("No benchmark CSVs found.")
    failures = []
    for path in files:
        for protocol in args.protocols:
            for seed in args.seeds:
                try:
                    run_target(path, args.out, seed, protocol, args.jobs, args.development)
                except Exception as exc:
                    failures.append({"target": path.stem, "protocol": protocol, "seed": seed, "error": repr(exc)})
                    print("FAILED", failures[-1], flush=True)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / f"difficulty_failures_{args.tag}.json").write_text(json.dumps(failures, indent=2))
    if failures:
        raise SystemExit(f"{len(failures)} failed runs; see difficulty_failures_{args.tag}.json")


if __name__ == "__main__":
    main()
