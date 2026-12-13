"""Does the molecular representation explain the activity-cliff error gap?

The audit established that collisions between distinct molecules sharing one
fingerprint are too rare to matter, and the selection analysis established that
the official cliff subset is defined by a similarity rule that mostly flags pairs
which are *not* close in the fingerprint space the models consume. What remains
is the direct question: holding the model fixed, does changing the molecular
representation change the error on cliff compounds?

Design
------
One model family, Random Forest, is applied to every representation. Trees accept
binary, count and continuous features without a kernel, so the representation is
the only thing that varies and the comparison is clean. Three further models are
run on the reference representation to connect the results to the published
fingerprint baselines and to nearest-neighbour behaviour:

  * Tanimoto-kernel support vector regression, the strongest published
    fingerprint model on this benchmark;
  * weighted k-nearest-neighbour regression with k and the similarity exponent
    tuned on validation;
  * local kernel ridge regression, fitted per query on the k nearest references.

Every model sees identical fit/validation/calibration/test partitions from
``common.split_indices``, selects hyperparameters on validation only, takes its
conformal quantile from calibration only, and is scored by ``common.evaluate``.

Cliff subsets reported
----------------------
``cliff_rmse``        official published labels (three-measure consensus rule);
``tight80_rmse``      pairs with Tanimoto >= 0.8 in the reference fingerprint and
                      a potency gap above one log unit;
``tight90_rmse``      the same at Tanimoto >= 0.9.

The tight subsets are representation-consistent: they contain only molecules that
really do have a near-identical counterpart in the space the models use. They are
metric definitions computed post hoc from the full dataset, exactly as the
official labels are, and they never enter fitting, selection or calibration.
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
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import Descriptors, MACCSkeys, rdFingerprintGenerator
from sklearn.ensemble import RandomForestRegressor
from sklearn.svm import SVR

import sklearn
from activity_cliff.common import (conformal_q, evaluate, load_target, local_features, neighbors,
                    rmse, scale_local, similarity, split_indices, weighted)

RDLogger.DisableLog("rdApp.*")

REFERENCE = "ecfp2_bin_2048"
TIGHT_THRESHOLDS = (0.8, 0.9)
POTENCY_LOG_GAP = 1.0


# --------------------------------------------------------------------------- #
# Representations
# --------------------------------------------------------------------------- #
def _morgan(radius, size, counts=False, features=False):
    kw = {"radius": radius, "fpSize": size, "includeChirality": True}
    if features:
        kw["atomInvariantsGenerator"] = rdFingerprintGenerator.GetMorganFeatureAtomInvGen()
    gen = rdFingerprintGenerator.GetMorganGenerator(**kw)
    if counts:
        return lambda mols: np.stack([gen.GetCountFingerprintAsNumPy(m) for m in mols]).astype(np.float32)
    return lambda mols: np.stack([gen.GetFingerprintAsNumPy(m) for m in mols]).astype(np.float32)


def _atompair(size=2048):
    gen = rdFingerprintGenerator.GetAtomPairGenerator(fpSize=size, includeChirality=True)
    return lambda mols: np.stack([gen.GetCountFingerprintAsNumPy(m) for m in mols]).astype(np.float32)


def _maccs(mols):
    return np.stack([np.frombuffer(MACCSkeys.GenMACCSKeys(m).ToBitString().encode(), dtype=np.uint8) - ord("0")
                     for m in mols]).astype(np.float32)


_DESCRIPTOR_NAMES = [name for name, _ in Descriptors.descList]


def _descriptors(mols):
    rows = []
    for m in mols:
        values = Descriptors.CalcMolDescriptors(m)
        rows.append([values.get(n, np.nan) for n in _DESCRIPTOR_NAMES])
    matrix = np.asarray(rows, dtype=np.float64)
    matrix[~np.isfinite(matrix)] = 0.0
    # Standardisation constants come from the whole target file, which uses no
    # labels; this is unsupervised preprocessing, not label leakage.
    centre = matrix.mean(0)
    scale = matrix.std(0)
    scale[scale < 1e-12] = 1.0
    return ((matrix - centre) / scale).astype(np.float32)


REPRESENTATIONS = {
    "ecfp2_bin_2048": _morgan(2, 2048),
    "ecfp2_cnt_2048": _morgan(2, 2048, counts=True),
    "ecfp3_bin_2048": _morgan(3, 2048),
    "ecfp1_bin_2048": _morgan(1, 2048),
    "fcfp2_bin_2048": _morgan(2, 2048, features=True),
    "atompair_cnt_2048": _atompair(),
    "maccs_166": _maccs,
    "descriptors": _descriptors,
}


# --------------------------------------------------------------------------- #
# Cliff subsets that are consistent with the representation
# --------------------------------------------------------------------------- #
def tight_cliff_mask(bits: np.ndarray, y: np.ndarray, threshold: float,
                     gap: float = POTENCY_LOG_GAP, chunk: int = 512) -> np.ndarray:
    """Molecules having a neighbour at Tanimoto >= threshold and |dy| > gap.

    Computed over the whole dataset, matching the convention of the published
    labels, which also pool the training and test partitions.
    """
    n = len(y)
    out = np.zeros(n, dtype=bool)
    for start in range(0, n, chunk):
        stop = min(start + chunk, n)
        sim = similarity(bits[start:stop], bits)
        far = np.abs(y[start:stop, None] - y[None, :]) > gap
        block = (sim >= threshold) & far
        for local, row in enumerate(range(start, stop)):
            block[local, row] = False
        out[start:stop] = block.any(axis=1)
    return out


# --------------------------------------------------------------------------- #
# Models
# --------------------------------------------------------------------------- #
def fit_rf(X, y, fit, queries, seed, jobs, params):
    model = RandomForestRegressor(n_estimators=params["n"], min_samples_leaf=params["leaf"],
                                  max_features=params["features"], random_state=seed, n_jobs=jobs)
    model.fit(X[fit], y[fit])
    return {name: model.predict(X[idx]) for name, idx in queries.items()}


def fit_svr_kernel(kernel_fn, X, y, fit, queries, params):
    model = SVR(kernel="precomputed", C=params["C"], epsilon=0.1)
    model.fit(kernel_fn(X[fit], X[fit]), y[fit])
    return {name: model.predict(kernel_fn(X[idx], X[fit])) for name, idx in queries.items()}


def fit_knn(y, fit, order, sims, params):
    """Weighted k-NN from a precomputed neighbour ordering."""
    k, power = params["k"], params["power"]
    out = {}
    for name in order:
        ids, sim = order[name][:, :k], sims[name][:, :k]
        out[name] = weighted(y[fit][ids], sim, power)
    return out


def fit_local_krr(y, fit, order, sims, k_ff, params):
    """Kernel ridge fitted per query on its k nearest references.

    The fit-to-fit and query-to-fit similarities are precomputed once per
    representation, so each query costs only a k x k solve.
    """
    k, alpha = params["k"], params["alpha"]
    out = {}
    for name in order:
        ids, sim = order[name][:, :k], sims[name][:, :k]
        predictions = np.empty(len(ids))
        for row in range(len(ids)):
            members = ids[row]
            local_k = k_ff[np.ix_(members, members)].astype(np.float64)
            weights = np.maximum(sim[row], 1e-8).astype(np.float64)
            # Weighted ridge: a less similar reference is penalised more heavily.
            try:
                dual = np.linalg.solve(local_k + alpha * np.diag(1.0 / weights), y[fit][members])
            except np.linalg.LinAlgError:
                predictions[row] = float(y[fit][members].mean())
                continue
            predictions[row] = float(sim[row].astype(np.float64) @ dual)
        out[name] = predictions
    return out


RF_GRID = [{"n": 300, "leaf": 1, "features": 0.3}, {"n": 300, "leaf": 1, "features": 0.7},
           {"n": 300, "leaf": 2, "features": 0.5}]
SVR_GRID = [{"C": c} for c in (0.3, 1, 3, 10, 30)]
KNN_GRID = [{"k": k, "power": p} for k in (1, 3, 5, 10, 25, 50) for p in (1, 2, 4, 8)]
LKRR_GRID = [{"k": k, "alpha": a} for k in (25, 50, 100) for a in (0.01, 0.1, 1.0)]


def run_target_baselines(path, out, seed, protocol, jobs, development=False, fast=False,
                         representations=None):
    t_start = time.perf_counter()
    data, reference_bits = load_target(path)
    y = data.y_p.to_numpy()
    cliff_official = data.cliff.to_numpy(bool)
    fit, val, cal, te = split_indices(data, seed, protocol)
    folder = out / path.stem / protocol / str(seed)
    folder.mkdir(parents=True, exist_ok=True)
    roles = {"val": val, "cal": cal} if development else {"val": val, "cal": cal, "test": te}
    role = "val" if development else "test"
    index = roles[role]

    mols = [Chem.MolFromSmiles(s) for s in data.canonical]
    subsets = {"official": cliff_official}
    for threshold in TIGHT_THRESHOLDS:
        subsets[f"tight{int(threshold * 100)}"] = tight_cliff_mask(reference_bits, y, threshold)

    feat = {name: local_features(reference_bits[idx], reference_bits[fit], y[fit], np.zeros(len(fit)))
            for name, idx in roles.items()}

    chosen = representations or list(REPRESENTATIONS)
    if fast:
        chosen = [REFERENCE]
    audit = {"target": path.stem, "seed": seed, "protocol": protocol, "development": development,
             "data_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
             "rdkit": rdBase.rdkitVersion, "sklearn": sklearn.__version__,
             "python": platform.python_version(), "n_fit": len(fit), "n_val": len(val),
             "n_cal": len(cal), "n_test": len(te), "representations": chosen,
             "subset_counts": {k: int(v[index].sum()) for k, v in subsets.items()},
             "selected": {}, "timings_seconds": {}}

    records = []
    rows = []

    def record(method, predictions):
        for interval in ("constant", "local"):
            sc = scale_local(feat["cal"]) if interval == "local" else np.ones(len(cal))
            sq = scale_local(feat[role]) if interval == "local" else np.ones(len(index))
            q = conformal_q(np.abs(y[cal] - predictions["cal"]) / sc)
            lo, hi = predictions[role] - q * sq, predictions[role] + q * sq
            entry = {"target": path.stem, "seed": seed, "protocol": protocol, "method": method,
                     "interval": interval, "partition": "validation" if development else "test",
                     **evaluate(y[index], predictions[role], cliff_official[index], feat[role], lo, hi)}
            for name, mask in subsets.items():
                selected = mask[index]
                entry[f"n_{name}"] = int(selected.sum())
                entry[f"{name}_rmse"] = rmse(y[index][selected], predictions[role][selected])
                entry[f"{name}_rmse_complement"] = rmse(y[index][~selected], predictions[role][~selected])
            if not development:
                records.append(pd.DataFrame({"smiles": data.canonical.iloc[index].to_numpy(),
                                             "truth": y[index], "pred": predictions[role], "method": method,
                                             "interval": interval, "lo": lo, "hi": hi}))
            rows.append(entry)

    # ---- Random Forest on every representation ----
    for name in chosen:
        t0 = time.perf_counter()
        features = REPRESENTATIONS[name](mols)
        grid = RF_GRID[:1] if fast else RF_GRID
        trials = []
        for params in grid:
            pv = fit_rf(features, y, fit, {"val": val}, seed, jobs, params)["val"]
            trials.append((rmse(y[val], pv), params))
        score, params = min(trials, key=lambda z: z[0])
        predictions = fit_rf(features, y, fit, roles, seed, jobs, params)
        record(f"RF[{name}]", predictions)
        audit["selected"][f"RF[{name}]"] = {"params": params, "validation_rmse": score}
        audit["timings_seconds"][f"RF[{name}]"] = round(time.perf_counter() - t0, 1)
        if name == REFERENCE:
            reference_features = features

    # ---- reference-representation models ----
    if REFERENCE in chosen:
        X = reference_features
        max_k = max(p["k"] for p in KNN_GRID + LKRR_GRID)
        order, sims = {}, {}
        for name, idx in roles.items():
            ids, sim = neighbors(X[idx], X[fit], max_k)
            order[name], sims[name] = ids, sim
        k_ff = similarity(X[fit], X[fit])

        t0 = time.perf_counter()
        use = SVR_GRID[:1] if fast else SVR_GRID
        k_fit = similarity(X[fit], X[fit])
        k_query = {name: similarity(X[idx], X[fit]) for name, idx in roles.items()}
        trials = []
        for params in use:
            model = SVR(kernel="precomputed", C=params["C"], epsilon=0.1).fit(k_fit, y[fit])
            trials.append((rmse(y[val], model.predict(k_query["val"])), params))
        score, params = min(trials, key=lambda z: z[0])
        model = SVR(kernel="precomputed", C=params["C"], epsilon=0.1).fit(k_fit, y[fit])
        record(f"SVR-Tanimoto[{REFERENCE}]", {n: model.predict(k_query[n]) for n in roles})
        audit["selected"][f"SVR-Tanimoto[{REFERENCE}]"] = {"params": params, "validation_rmse": score}
        audit["timings_seconds"][f"SVR-Tanimoto[{REFERENCE}]"] = round(time.perf_counter() - t0, 1)

        for method, grid, fitter in (
            ("KNN-weighted", KNN_GRID, lambda p, sub: fit_knn(y, fit, sub[0], sub[1], p)),
            ("Local-KRR", LKRR_GRID, lambda p, sub: fit_local_krr(y, fit, sub[0], sub[1], k_ff, p)),
        ):
            t0 = time.perf_counter()
            use = grid[:1] if fast else grid
            val_only = ({"val": order["val"]}, {"val": sims["val"]})
            trials = [(rmse(y[val], fitter(p, val_only)["val"]), p) for p in use]
            score, params = min(trials, key=lambda z: z[0])
            record(f"{method}[{REFERENCE}]", fitter(params, (order, sims)))
            audit["selected"][f"{method}[{REFERENCE}]"] = {"params": params, "validation_rmse": score}
            audit["timings_seconds"][f"{method}[{REFERENCE}]"] = round(time.perf_counter() - t0, 1)

    audit["timings_seconds"]["total"] = round(time.perf_counter() - t_start, 1)
    (folder / "baseline_audit.json").write_text(json.dumps(audit, indent=2, default=str))
    if records:
        pd.concat(records, ignore_index=True).to_csv(folder / "predictions.csv.gz", index=False)
    name = "baseline_validation_metrics.csv" if development else "baseline_metrics.csv"
    frame = pd.DataFrame(rows)
    frame.to_csv(folder / name, index=False)
    best = frame[frame.interval == "constant"].nsmallest(1, "rmse")
    print(f"{path.stem} {protocol} s{seed} best={best.method.iloc[0]} rmse={best.rmse.iloc[0]:.4f} "
          f"cliff={best.official_rmse.iloc[0]:.4f} tight80={best.tight80_rmse.iloc[0]:.4f} "
          f"({audit['timings_seconds']['total']}s)", flush=True)
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=pathlib.Path, default=pathlib.Path("data"))
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("results_baselines"))
    parser.add_argument("--targets", nargs="*")
    parser.add_argument("--seeds", nargs="+", type=int, default=[42])
    parser.add_argument("--protocols", nargs="+", choices=["official", "scaffold"], default=["official"])
    parser.add_argument("--representations", nargs="*", choices=list(REPRESENTATIONS))
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--development", action="store_true")
    parser.add_argument("--fast", action="store_true")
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
                    run_target_baselines(path, args.out, seed, protocol, args.jobs,
                                         args.development, args.fast, args.representations)
                except Exception as exc:
                    failures.append({"target": path.stem, "protocol": protocol, "seed": seed, "error": repr(exc)})
                    print("FAILED", failures[-1], flush=True)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / f"baseline_failures_{args.tag}.json").write_text(json.dumps(failures, indent=2))
    if failures:
        raise SystemExit(f"{len(failures)} failed baseline runs; see baseline_failures_{args.tag}.json")


if __name__ == "__main__":
    main()
