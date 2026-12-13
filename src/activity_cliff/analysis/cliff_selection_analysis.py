"""Is the activity-cliff RMSE gap a property of the models, or of the metric?

The question
------------
On this benchmark, error restricted to activity-cliff compounds is consistently
larger than overall error, and that gap is read as evidence that models fail on
discontinuous regions of chemical space. The cliff label, however, is computed
from the very labels being predicted: molecule i is a cliff compound when some
structurally similar j satisfies |y_i - y_j| > 1. Conditioning on a large
observed label gap selects molecules whose label is extreme relative to their
structural neighbourhood, and any predictor that smooths over a neighbourhood
must incur inflated error on such a subset. Part of the reported gap is
therefore attributable to the subset definition rather than to model behaviour.

This module separates the two.

Analytical component
--------------------
Take the regression function to be locally constant over a similar pair, so
y_i = mu + e_i and y_j = mu + e_j with e ~ N(0, sigma^2) independent, and let a
predictor recover mu exactly. Its squared error on i is e_i^2, and
unconditionally E[e_i^2] = sigma^2. Write u = e_i - e_j and v = e_i + e_j; both
are N(0, 2 sigma^2) and they are uncorrelated, hence independent, and
e_i = (u + v) / 2. The pair is labelled a cliff exactly when |u| > tau, which
constrains u alone, so

    E[e_i^2 | cliff] = (1/4) ( E[u^2 | |u| > tau] + E[v^2] ).

With a = tau / (sigma sqrt(2)) and the standard truncation identity
E[z^2 | |z| > a] = 1 + a phi(a) / (1 - Phi(a)) for a standard normal z,

    E[e_i^2 | cliff] = sigma^2 ( 1 + Q/2 ),     Q = a phi(a) / (1 - Phi(a)),

so the RMSE inflation factor of a perfect predictor of mu is sqrt(1 + Q/2),
which exceeds one for every tau > 0 and grows as the noise shrinks relative to
tau. No discontinuity of the underlying function is involved: the inflation is
produced entirely by conditioning on the outcome. The real definition takes a
maximum over all similar neighbours, which strengthens the selection; that case
is evaluated by Monte Carlo rather than in closed form.

Simulation component
--------------------
The analytical model is deliberately crude. The simulation keeps everything real
except the labels. For each target it reuses the real molecules, the real
fingerprints and the real similarity structure of the official cliff definition,
and replaces the labels by a draw from a Gaussian process plus independent
noise. The GP kernel is exp(-gamma (1 - T)) for Tanimoto similarity T, which is
a positive-definite function of the Tanimoto distance and, unlike T itself,
becomes arbitrarily smooth as gamma decreases: a pair at T = 0.9 has prior
correlation exp(-0.1 gamma), so for small gamma the function is nearly constant
across exactly those pairs the cliff rule inspects. The raw Tanimoto kernel is
not suitable here, because at T = 0.9 it leaves prior variance 2(1 - T) sigma^2
between similar molecules and therefore manufactures large gaps by itself. With
the smoothed kernel, large gaps between similar molecules come from the noise
term, so by construction there are no genuine activity cliffs. Applying the
official cliff rule to these synthetic labels and fitting the same kernel-ridge
model then yields the cliff/non-cliff gap attributable to selection alone, which
can be compared with the gap measured on the real labels of the same target.

Calibration uses only quantities that do not involve test error: the total label
variance is matched exactly, and the smoothness gamma and noise share are chosen
so that the synthetic cliff fraction matches the published one. Because a null
forced to reproduce a large cliff fraction by noise alone is necessarily noisy,
the overall RMSE of the matched null is reported alongside the real value so that
the reader can judge whether the comparison is conservative or generous.
"""
from __future__ import annotations

import argparse
import json
import pathlib
import time
from concurrent.futures import ProcessPoolExecutor
from functools import partial

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from scipy.stats import norm

from activity_cliff.data.audit_data import (FP_CLIFF, FP_EXPERIMENT, fold_change_exceeds, generic_framework,
                        levenshtein_similarity, tanimoto_matrix)

RDLogger.DisableLog("rdApp.*")

CLIFF_SIMILARITY = 0.9
CLIFF_LOG_GAP = 1.0


# --------------------------------------------------------------------------- #
# Analytical inflation
# --------------------------------------------------------------------------- #
def analytic_inflation(sigma: float, tau: float = CLIFF_LOG_GAP) -> float:
    """RMSE inflation factor of an exact predictor of mu, single-neighbour case."""
    a = tau / (sigma * np.sqrt(2.0))
    survival = norm.sf(a)
    if survival <= 0:
        return float("inf")
    q = a * norm.pdf(a) / survival
    return float(np.sqrt(1.0 + q / 2.0))


def monte_carlo_inflation(sigma: float, n_neighbours: int, tau: float = CLIFF_LOG_GAP,
                          n: int = 2_000_000, seed: int = 0) -> dict:
    """Inflation when cliff status is a maximum over `n_neighbours` similar molecules."""
    rng = np.random.default_rng(seed)
    e_i = rng.normal(0, sigma, n)
    others = rng.normal(0, sigma, (n, n_neighbours))
    is_cliff = (np.abs(others - e_i[:, None]) > tau).any(axis=1)
    if not is_cliff.any():
        return {"sigma": sigma, "n_neighbours": n_neighbours, "cliff_fraction": 0.0,
                "inflation": float("nan")}
    return {"sigma": sigma, "n_neighbours": n_neighbours,
            "cliff_fraction": float(is_cliff.mean()),
            "inflation": float(np.sqrt((e_i[is_cliff] ** 2).mean() / (e_i ** 2).mean()))}


# --------------------------------------------------------------------------- #
# Kernel ridge regression on the Tanimoto kernel: a smooth reference model
# --------------------------------------------------------------------------- #
def krr_fit_predict(kernel: np.ndarray, y: np.ndarray, train: np.ndarray,
                    queries: dict, alphas=(1e-3, 1e-2, 1e-1, 1.0), validation=None) -> dict:
    """Fit KRR, choosing the ridge on `validation` only. Returns predictions."""
    k_tr = kernel[np.ix_(train, train)].astype(np.float64)
    y_tr = y[train]
    best, best_alpha = None, None
    if validation is not None and len(validation):
        k_val = kernel[np.ix_(validation, train)].astype(np.float64)
        for alpha in alphas:
            dual = np.linalg.solve(k_tr + alpha * np.eye(len(train)), y_tr)
            score = np.sqrt(np.mean((y[validation] - k_val @ dual) ** 2))
            if best is None or score < best:
                best, best_alpha = score, alpha
    else:
        best_alpha = alphas[len(alphas) // 2]
    dual = np.linalg.solve(k_tr + best_alpha * np.eye(len(train)), y_tr)
    out = {name: kernel[np.ix_(idx, train)].astype(np.float64) @ dual for name, idx in queries.items()}
    out["_alpha"] = best_alpha
    return out


def smoothed_kernel(tanimoto: np.ndarray, gamma: float) -> np.ndarray:
    """exp(-gamma (1 - T)): positive definite, and smooth at the cliff scale."""
    return np.exp(-gamma * (1.0 - tanimoto.astype(np.float64)))


def gp_draws(kernel: np.ndarray, n_draws: int, rng, jitter: float = 1e-8) -> np.ndarray:
    """`n_draws` standardised samples from GP(0, kernel), one per row."""
    n = len(kernel)
    k = kernel + jitter * np.eye(n)
    try:
        factor = np.linalg.cholesky(k)
    except np.linalg.LinAlgError:
        values, vectors = np.linalg.eigh(k)
        factor = vectors * np.sqrt(np.clip(values, 0, None))
    out = factor @ rng.standard_normal((n, n_draws))
    return ((out - out.mean(0)) / (out.std(0) + 1e-12)).T


class RidgeSolver:
    """Pre-factorised kernel ridge regression: the factorisation depends only on
    the training indices and the ridge, not on the labels, so one factorisation
    serves every synthetic label draw."""

    def __init__(self, kernel: np.ndarray, train: np.ndarray, alphas=(1e-3, 1e-2, 1e-1, 1.0)):
        from scipy.linalg import cho_factor
        self.kernel, self.train, self.alphas = kernel, train, alphas
        k_tr = kernel[np.ix_(train, train)].astype(np.float64)
        eye = np.eye(len(train))
        self.factors = {a: cho_factor(k_tr + a * eye, lower=True) for a in alphas}

    def predict(self, y: np.ndarray, validation: np.ndarray, queries: dict) -> dict:
        from scipy.linalg import cho_solve
        k_val = self.kernel[np.ix_(validation, self.train)].astype(np.float64)
        best, best_alpha, best_dual = None, None, None
        for alpha, factor in self.factors.items():
            dual = cho_solve(factor, y[self.train])
            score = float(np.sqrt(np.mean((y[validation] - k_val @ dual) ** 2)))
            if best is None or score < best:
                best, best_alpha, best_dual = score, alpha, dual
        out = {name: self.kernel[np.ix_(idx, self.train)].astype(np.float64) @ best_dual
               for name, idx in queries.items()}
        out["_alpha"] = best_alpha
        return out


# --------------------------------------------------------------------------- #
# Per-target analysis
# --------------------------------------------------------------------------- #
def official_similarity_mask(mols, smiles) -> np.ndarray:
    """The label-independent half of the official cliff rule (three measures, >= 0.9)."""
    bits = np.stack([FP_CLIFF.GetFingerprintAsNumPy(m) for m in mols]).astype(np.float32)
    mask = tanimoto_matrix(bits) >= CLIFF_SIMILARITY
    del bits
    scaf = np.stack([FP_CLIFF.GetFingerprintAsNumPy(generic_framework(m)) for m in mols]).astype(np.float32)
    mask |= tanimoto_matrix(scaf) >= CLIFF_SIMILARITY
    del scaf
    lev = levenshtein_similarity(list(smiles))
    if lev is not None:
        mask |= lev >= CLIFF_SIMILARITY
        del lev
    np.fill_diagonal(mask, False)
    return mask


def cliff_labels_from(mask: np.ndarray, y: np.ndarray, gap: float = CLIFF_LOG_GAP) -> np.ndarray:
    """Cliff compound iff some similar neighbour differs by more than `gap` log units."""
    n = len(y)
    out = np.zeros(n, dtype=bool)
    for start in range(0, n, 512):
        block = slice(start, min(start + 512, n))
        far = np.abs(y[block, None] - y[None, :]) > gap
        out[block] = (mask[block] & far).any(axis=1)
    return out


def rmse(y, p):
    return float(np.sqrt(np.mean((y - p) ** 2))) if len(y) else float("nan")


def similarity_components(mols, smiles) -> dict:
    """The three label-independent similarity matrices of the official cliff rule,
    plus the fingerprint similarity the models actually consume."""
    bits = np.stack([FP_CLIFF.GetFingerprintAsNumPy(m) for m in mols]).astype(np.float32)
    ecfp_cliff = tanimoto_matrix(bits)
    del bits
    scaf = np.stack([FP_CLIFF.GetFingerprintAsNumPy(generic_framework(m)) for m in mols]).astype(np.float32)
    framework = tanimoto_matrix(scaf)
    del scaf
    lev = levenshtein_similarity(list(smiles))
    model_bits = np.stack([FP_EXPERIMENT.GetFingerprintAsNumPy(m) for m in mols]).astype(np.float32)
    model = tanimoto_matrix(model_bits)
    del model_bits
    # Diagonals are cleared only on the matrices used to build pair masks. The
    # model similarity doubles as the regression kernel and the GP covariance, so
    # its unit diagonal must be preserved or it stops being positive definite.
    for m in (ecfp_cliff, framework):
        np.fill_diagonal(m, 0.0)
    if lev is not None:
        np.fill_diagonal(lev, 0.0)
    return {"ecfp_cliff": ecfp_cliff, "framework": framework, "levenshtein": lev, "model": model}


def analyse_target(path: pathlib.Path, n_draws: int, seed: int,
                   gammas=(0.25, 0.5, 1.0, 2.0),
                   noise_shares=(0.02, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6)) -> tuple[list[dict], dict]:
    data = pd.read_csv(path)
    mols = [Chem.MolFromSmiles(s) for s in data.smiles]
    y_real = data["y [pEC50/pKi]"].to_numpy(float)
    cliff_official = data.cliff_mol.to_numpy().astype(bool)
    split = data.split.astype(str).str.strip().str.lower().to_numpy()
    train_all = np.flatnonzero(split == "train")
    test = np.flatnonzero(split == "test")

    rng = np.random.default_rng(seed)
    shuffled = rng.permutation(train_all)
    cut = int(0.8 * len(shuffled))
    train, validation = shuffled[:cut], shuffled[cut:]

    sims = similarity_components(mols, data.smiles)
    model_sim = sims["model"]
    mask_official = (sims["ecfp_cliff"] >= CLIFF_SIMILARITY) | (sims["framework"] >= CLIFF_SIMILARITY)
    if sims["levenshtein"] is not None:
        mask_official |= sims["levenshtein"] >= CLIFF_SIMILARITY
    np.fill_diagonal(mask_official, False)
    # The cliff rule restricted to the space the models actually see. A fixed
    # threshold of 0.9 on this fingerprint flags far fewer pairs than the
    # three-measure consensus, which would leave too small a cliff subset to
    # compare. The threshold is therefore calibrated per target so that the
    # number of similar pairs equals the number flagged by the official rule.
    # This matching uses pair counts only and involves no labels.
    upper = np.triu_indices(len(y_real), k=1)
    n_official_pairs = int(mask_official[upper].sum())
    model_pair_sims = model_sim[upper]
    if 0 < n_official_pairs < len(model_pair_sims):
        model_threshold = float(np.partition(model_pair_sims, -n_official_pairs)[-n_official_pairs])
    else:
        model_threshold = CLIFF_SIMILARITY
    mask_model = model_sim >= model_threshold
    np.fill_diagonal(mask_model, False)

    agreement = float((cliff_labels_from(mask_official, y_real) == cliff_official).mean())

    # ---- diagnostic: are official cliff pairs close in the model's own space? ----
    far = np.zeros_like(mask_official)
    for start in range(0, len(y_real), 512):
        block = slice(start, min(start + 512, len(y_real)))
        far[block] = np.abs(y_real[block, None] - y_real[None, :]) > CLIFF_LOG_GAP
    cliff_pairs = mask_official & far
    iu = upper
    pair_model_sim = model_sim[iu][cliff_pairs[iu]]
    attribution = {
        "n_cliff_pairs": int(cliff_pairs[iu].sum()),
        "share_pairs_model_sim_ge_0.9": float((pair_model_sim >= 0.9).mean()) if len(pair_model_sim) else np.nan,
        "share_pairs_model_sim_ge_0.7": float((pair_model_sim >= 0.7).mean()) if len(pair_model_sim) else np.nan,
        "share_pairs_model_sim_lt_0.5": float((pair_model_sim < 0.5).mean()) if len(pair_model_sim) else np.nan,
        "median_model_sim_of_cliff_pairs": float(np.median(pair_model_sim)) if len(pair_model_sim) else np.nan,
    }
    for name in ("ecfp_cliff", "framework", "levenshtein"):
        matrix = sims[name]
        if matrix is None:
            continue
        flagged = (matrix >= CLIFF_SIMILARITY)
        np.fill_diagonal(flagged, False)
        attribution[f"share_cliff_pairs_flagged_by_{name}"] = (
            float((flagged[iu] & cliff_pairs[iu]).sum() / max(cliff_pairs[iu].sum(), 1)))

    solver = RidgeSolver(model_sim, train)
    rows = []
    pred = solver.predict(y_real, validation, {"test": test})
    for label_name, labels in (("official_published", cliff_official),
                               ("official_recomputed", cliff_labels_from(mask_official, y_real)),
                               ("model_space_only", cliff_labels_from(mask_model, y_real))):
        c = labels[test]
        if c.sum() < 5 or (~c).sum() < 5:
            continue
        rows.append({"target": path.stem, "arm": "real", "cliff_definition": label_name,
                     "gamma": np.nan, "draw": -1, "signal_sd": float(y_real.std()), "noise_sd": np.nan,
                     "cliff_fraction": float(labels.mean()), "cliff_fraction_test": float(c.mean()),
                     "rmse_all": rmse(y_real[test], pred["test"]),
                     "rmse_cliff": rmse(y_real[test][c], pred["test"][c]),
                     "rmse_noncliff": rmse(y_real[test][~c], pred["test"][~c]),
                     "n_test": len(test), "n_cliff_test": int(c.sum()), "alpha": pred["_alpha"]})

    # ---- smooth null, evaluated under the model-space cliff rule so that the
    # smoothness of the null and the similarity used to define cliffs agree ----
    total_sd = float(y_real.std())
    for gamma in gammas:
        draws = gp_draws(smoothed_kernel(model_sim, gamma), n_draws,
                         np.random.default_rng(seed + int(gamma * 1000)))
        for draw_index, smooth_unit in enumerate(draws):
            for share in noise_shares:
                noise_sd = total_sd * share
                signal_sd = float(np.sqrt(max(total_sd ** 2 - noise_sd ** 2, 1e-9)))
                noise_rng = np.random.default_rng(seed + 7919 * draw_index + int(share * 1000) + int(gamma * 101))
                y_syn = signal_sd * smooth_unit + noise_rng.normal(0, noise_sd, len(smooth_unit))
                cliff_syn = cliff_labels_from(mask_model, y_syn)
                cs = cliff_syn[test]
                if cs.sum() < 5 or (~cs).sum() < 5:
                    continue
                p = solver.predict(y_syn, validation, {"test": test})
                rows.append({"target": path.stem, "arm": "smooth_null", "cliff_definition": "model_space_only",
                             "gamma": gamma, "draw": draw_index, "signal_sd": signal_sd, "noise_sd": noise_sd,
                             "cliff_fraction": float(cliff_syn.mean()), "cliff_fraction_test": float(cs.mean()),
                             "rmse_all": rmse(y_syn[test], p["test"]),
                             "rmse_cliff": rmse(y_syn[test][cs], p["test"][cs]),
                             "rmse_noncliff": rmse(y_syn[test][~cs], p["test"][~cs]),
                             "n_test": len(test), "n_cliff_test": int(cs.sum()), "alpha": p["_alpha"]})
    meta = {"target": path.stem, "cliff_mask_agreement_with_published": agreement,
            "label_sd": total_sd, "published_cliff_fraction": float(cliff_official.mean()),
            "n_molecules": len(y_real), "n_train": len(train), "n_validation": len(validation),
            "n_test": len(test), "model_space_threshold": model_threshold,
            "n_official_similar_pairs": n_official_pairs, **attribution}
    return rows, meta


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=pathlib.Path, default=pathlib.Path("data"))
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("analysis"))
    parser.add_argument("--targets", nargs="*")
    parser.add_argument("--draws", type=int, default=3, help="GP draws per noise level.")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()

    files = sorted(args.data.glob("CHEMBL*.csv"))
    if args.targets:
        files = [f for f in files if f.stem in args.targets]
    if not files:
        raise SystemExit("No benchmark CSVs found.")
    args.out.mkdir(parents=True, exist_ok=True)

    # ---- analytical and Monte Carlo table ----
    theory = []
    for sigma in (0.2, 0.3, 0.4, 0.5, 0.7, 1.0):
        row = {"sigma": sigma, "analytic_inflation_single_neighbour": analytic_inflation(sigma)}
        for m in (1, 5, 20):
            mc = monte_carlo_inflation(sigma, m, n=400_000, seed=args.seed)
            row[f"mc_inflation_m{m}"] = mc["inflation"]
            row[f"mc_cliff_fraction_m{m}"] = mc["cliff_fraction"]
        theory.append(row)
    theory = pd.DataFrame(theory)
    theory.to_csv(args.out / "selection_inflation_theory.csv", index=False)
    pd.set_option("display.width", 220)
    print("=== Selection-induced RMSE inflation for an exact predictor of a locally constant mean ===")
    print(theory.to_string(index=False))

    # ---- simulation ----
    rows, metas = [], []
    if args.jobs > 1:
        worker = partial(analyse_target, n_draws=args.draws, seed=args.seed)
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            for path, (r, meta) in zip(files, pool.map(worker, files)):
                rows += r
                metas.append(meta)
                print(f"  {path.stem:17s} mask agreement "
                      f"{meta['cliff_mask_agreement_with_published']:.4f}", flush=True)
    else:
        for path in files:
            t0 = time.perf_counter()
            r, meta = analyse_target(path, args.draws, args.seed)
            rows += r
            metas.append(meta)
            print(f"  {path.stem:17s} mask agreement {meta['cliff_mask_agreement_with_published']:.4f} "
                  f"({time.perf_counter()-t0:.1f}s)", flush=True)

    frame = pd.DataFrame(rows)
    frame.to_csv(args.out / "cliff_selection_raw.csv", index=False)
    pd.DataFrame(metas).to_csv(args.out / "cliff_selection_meta.csv", index=False)

    frame["gap_ratio"] = frame.rmse_cliff / frame.rmse_noncliff
    real = frame[(frame.arm == "real") & (frame.cliff_definition == "model_space_only")]
    null = frame[frame.arm == "smooth_null"]

    # For each target pick the null setting whose cliff fraction is closest to the
    # published one, so the comparison is matched on a label-independent summary.
    matched = []
    for target, block in null.groupby("target"):
        reference = real.loc[real.target == target]
        if reference.empty:          # no comparable real arm for this target
            continue
        published = reference["cliff_fraction"].iloc[0]
        grouped = block.groupby(["gamma", "noise_sd"]).agg(
            cliff_fraction=("cliff_fraction", "mean"), rmse_all=("rmse_all", "mean"),
            rmse_cliff=("rmse_cliff", "mean"), rmse_noncliff=("rmse_noncliff", "mean"),
            gap_ratio=("gap_ratio", "mean"), n=("gap_ratio", "size")).reset_index()
        pick = grouped.iloc[(grouped.cliff_fraction - published).abs().idxmin()]
        row = reference.iloc[0]
        matched.append({"target": target, "gamma": pick.gamma, "noise_sd": pick.noise_sd,
                        "null_cliff_fraction": pick.cliff_fraction,
                        "published_cliff_fraction": float(published),
                        "null_rmse_all": pick.rmse_all, "null_rmse_cliff": pick.rmse_cliff,
                        "null_rmse_noncliff": pick.rmse_noncliff, "null_gap_ratio": pick.gap_ratio,
                        "real_rmse_all": row.rmse_all, "real_rmse_cliff": row.rmse_cliff,
                        "real_rmse_noncliff": row.rmse_noncliff, "real_gap_ratio": row.gap_ratio,
                        "n_null_runs": int(pick.n)})
    matched = pd.DataFrame(matched)
    matched["explained_share"] = (matched.null_gap_ratio - 1) / (matched.real_gap_ratio - 1)
    matched.to_csv(args.out / "cliff_selection_matched.csv", index=False)

    print("\n=== Cliff/non-cliff RMSE ratio: real labels vs a smooth null with no true cliffs ===")
    print(matched[["target", "published_cliff_fraction", "null_cliff_fraction", "gamma", "noise_sd",
                   "real_rmse_all", "null_rmse_all", "real_gap_ratio", "null_gap_ratio",
                   "explained_share"]].to_string(index=False))
    print(f"\nmacro real gap ratio : {matched.real_gap_ratio.mean():.3f}")
    print(f"macro null gap ratio : {matched.null_gap_ratio.mean():.3f}")
    print(f"median share of the excess ratio reproduced by selection alone: "
          f"{matched.explained_share.median():.3f}")
    (args.out / "cliff_selection_environment.json").write_text(json.dumps(
        {"numpy": np.__version__, "pandas": pd.__version__, "draws": args.draws, "seed": args.seed},
        indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
