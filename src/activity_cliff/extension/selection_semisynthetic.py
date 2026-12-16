"""Stage 2, control arm: what would the replicate test show if the whole excess were selection?

The replicate test (M1, M2) measures how much of the activity-cliff error excess disappears
when error is scored against an independent repeat of the assay. On its own that number has
no scale: a small attenuation could mean the selection mechanism is weak, or that the design
is diluted by tied records and a small sample.

This arm supplies the scale. It keeps the real structures, the real similarity graph and the
real partitions, and replaces the labels with

    y = s(x) + e,     s(x) = a kernel model's prediction fitted to the real potencies

so the latent activity is smooth over the similarity graph by construction and **no
structure-activity discontinuity exists anywhere**. Every cliff label is then produced by
noise alone, so the attenuation measured here is what the test would read if selection
explained the entire excess.

Four arms as in the real test, plus two nuisance conditions:

  ties    "none" -- every molecule has two genuinely independent measurements
          "matched" -- a share of molecules has y_B copied from y_A, matching that target's
          observed share of bit-identical cross-document pairs, so the dilution of the real
          design is reproduced

  noise   gaussian, student_t3 (scaled to the same standard deviation), and a
          two-component mixture (90% at sigma, 10% at 3 sigma)

Outputs (results/extension/):
  semisynthetic_selection_per_cell.csv
  semisynthetic_selection_summary.csv

Run:
  python -m activity_cliff.extension.selection_semisynthetic \
      --data data --out results/extension --overlap audit/cross_target_overlap.csv \
      --tie-shares results/extension/replicate_selection_per_target.csv
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import sys
import time

import numpy as np
import pandas as pd

CODE_ROOT = pathlib.Path(__file__).resolve().parents[4]

from activity_cliff.cluster_statistics import build_clusters, cluster_bootstrap
from activity_cliff.common import fit_predict, load_target, rmse, split_indices
from activity_cliff.extension.selection_replicate_test import (CLIFF_LOG_GAP, membership, ratio,
                                      similarity_graph)

SVR_C = 3.0          # the configuration the main study selected most often
NOISE_KINDS = ("gaussian", "student_t3", "mixture")
DEFAULT_SIGMA = 0.50  # log units, the median measured from ChEMBL replicate pairs
MIN_PER_SUBSET = 5


def draw_noise(kind: str, sigma: float, n: int, rng: np.random.Generator) -> np.ndarray:
    if kind == "gaussian":
        return rng.normal(0.0, sigma, n)
    if kind == "student_t3":
        # Student-t with 3 degrees of freedom has variance 3, so rescale to sigma.
        return rng.standard_t(3, n) * sigma / np.sqrt(3.0)
    if kind == "mixture":
        heavy = rng.random(n) < 0.10
        scale = np.where(heavy, 3.0 * sigma, sigma)
        # match the nominal standard deviation of the mixture to sigma
        norm = np.sqrt(0.9 + 0.1 * 9.0)
        return rng.normal(0.0, 1.0, n) * scale / norm
    raise ValueError(kind)


def solve_sigma(adjacency, latent, test, target_fraction, kind, rng, draws=4,
                low=0.05, high=3.0, iterations=18):
    """Noise level at which the synthetic cliff fraction matches the observed one.

    Without this the comparison is not like for like: a fixed sigma on a smooth field
    manufactures a cliff subset of its own size, and the attenuation depends on that size.
    Bisection is on a monotone quantity -- more noise means more noise-driven cliff pairs.
    """
    def fraction(sigma):
        # Built exactly as the reported arms build it, otherwise the solved sigma targets a
        # different quantity from the one that is then measured: non-test partners carry a
        # full noise draw, test partners the mean of two draws.
        shares = []
        for _ in range(draws):
            consensus = latent + draw_noise(kind, sigma, len(latent), rng)
            y_a = latent[test] + draw_noise(kind, sigma, len(test), rng)
            y_b = latent[test] + draw_noise(kind, sigma, len(test), rng)
            consensus[test] = 0.5 * (y_a + y_b)
            shares.append(membership(adjacency, consensus, test, y_a).mean())
        return float(np.mean(shares))

    if fraction(high) < target_fraction:
        return high, False
    if fraction(low) > target_fraction:
        return low, False
    for _ in range(iterations):
        mid = 0.5 * (low + high)
        if fraction(mid) < target_fraction:
            low = mid
        else:
            high = mid
    return 0.5 * (low + high), True


def run_target(path: pathlib.Path, seed: int, protocol: str, sigma: float,
               tie_share: float, repeats: int, jobs: int,
               match_cliff_fraction: bool = False) -> list[dict]:
    data, bits = load_target(path)
    y_real = data.y_p.to_numpy()
    fit, val, cal, test = split_indices(data, seed, protocol)
    adjacency = similarity_graph(data)
    observed_cliff_fraction = float(data.cliff.to_numpy(bool)[test].mean())

    # The latent field: a kernel model fitted to the real potencies, evaluated everywhere.
    # It is smooth over the same similarity structure the cliff rule reads, so any excess
    # error on the cliff subset below is selection and nothing else.
    latent, = fit_predict("SVR", {"C": SVR_C}, bits, y_real, fit,
                          [np.arange(len(data))], seed, jobs)
    latent = latent - latent.mean() + y_real.mean()

    rows = []
    for kind in NOISE_KINDS:
        sigma_kind, solved = sigma, False
        if match_cliff_fraction:
            solver_rng = np.random.default_rng(int.from_bytes(hashlib.sha256(
                f"sigma|{path.stem}|{protocol}|{seed}|{kind}".encode()).digest()[:8], "big"))
            sigma_kind, solved = solve_sigma(adjacency, latent, test,
                                             observed_cliff_fraction, kind, solver_rng)
        for ties in ("none", "matched"):
            for repeat in range(repeats):
                rng = np.random.default_rng(int.from_bytes(hashlib.sha256(
                    f"{path.stem}|{protocol}|{seed}|{kind}|{ties}|{repeat}".encode()
                ).digest()[:8], "big"))
                sigma = sigma_kind
                # the training labels the model sees: latent plus its own noise draw
                y_train = latent + draw_noise(kind, sigma, len(latent), rng)
                prediction, = fit_predict("SVR", {"C": SVR_C}, bits, y_train, fit,
                                          [test], seed, jobs)
                y_a = latent[test] + draw_noise(kind, sigma, len(test), rng)
                y_b = latent[test] + draw_noise(kind, sigma, len(test), rng)
                if ties == "matched" and tie_share > 0:
                    copied = rng.random(len(test)) < tie_share
                    y_b = np.where(copied, y_a, y_b)
                # partners carry a consensus label, as in the real test
                consensus = y_train.copy()
                consensus[test] = 0.5 * (y_a + y_b)

                cliff_a = membership(adjacency, consensus, test, y_a)
                cliff_b = membership(adjacency, consensus, test, y_b)
                arms = {}
                for label, member, truth in (("A", cliff_a, y_a), ("B", cliff_a, y_b),
                                             ("Aprime", cliff_b, y_b), ("Bprime", cliff_b, y_a)):
                    if member.sum() < MIN_PER_SUBSET or (~member).sum() < MIN_PER_SUBSET:
                        arms[label] = (np.nan, np.nan, np.nan)
                    else:
                        arms[label] = ratio(truth - prediction, member)
                rows.append({
                    "target": path.stem, "protocol": protocol, "seed": seed,
                    "noise": kind, "ties": ties, "repeat": repeat, "sigma": sigma,
                    "sigma_solved": solved,
                    "observed_cliff_fraction": observed_cliff_fraction,
                    "tie_share": tie_share if ties == "matched" else 0.0,
                    "n_test": len(test), "n_cliff_a": int(cliff_a.sum()),
                    "cliff_fraction": float(cliff_a.mean()),
                    "membership_agreement": float((cliff_a == cliff_b).mean()),
                    "measurement_sd": float(np.std(y_a - y_b, ddof=1) / np.sqrt(2)),
                    "model_rmse": rmse(latent[test], prediction),
                    **{f"{stat}_{label}": value for label, triple in arms.items()
                       for stat, value in zip(("cliff_rmse", "noncliff_rmse", "ratio"), triple)},
                })
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", required=True, type=pathlib.Path)
    ap.add_argument("--glob", default="CHEMBL*.csv")
    ap.add_argument("--out", required=True, type=pathlib.Path)
    ap.add_argument("--overlap", type=pathlib.Path)
    ap.add_argument("--tie-shares", type=pathlib.Path,
                    help="replicate_selection_per_target.csv, for the matched-tie condition")
    ap.add_argument("--protocol", default="official")
    ap.add_argument("--seeds", nargs="+", type=int, default=[42])
    ap.add_argument("--sigma", type=float, default=DEFAULT_SIGMA)
    ap.add_argument("--repeats", type=int, default=10)
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--match-cliff-fraction", action="store_true",
                    help="solve sigma per target so the synthetic cliff fraction "
                         "equals the observed one")
    ap.add_argument("--targets", nargs="*")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    tie_by_target = {}
    if args.tie_shares and args.tie_shares.exists():
        t = pd.read_csv(args.tie_shares)
        tie_by_target = t.groupby("target").tie_share.mean().to_dict()

    paths = sorted(p for p in args.data.glob(args.glob) if not p.name.startswith("."))
    if args.targets:
        paths = [p for p in paths if p.stem in set(args.targets)]
    rows = []
    for path in paths:
        tie_share = float(tie_by_target.get(path.stem, 0.0))
        for seed in args.seeds:
            try:
                rows.extend(run_target(path, seed, args.protocol, args.sigma,
                                       tie_share, args.repeats, args.jobs,
                                       args.match_cliff_fraction))
            except ValueError as exc:
                print(f"  {path.stem}: skipped ({exc})", flush=True)
                continue
        print(f"  {path.stem:<18} tie_share={tie_share:.3f}", flush=True)

    cells = pd.DataFrame(rows)
    cells.to_csv(args.out / "semisynthetic_selection_per_cell.csv", index=False)

    summary = []
    for (kind, ties), block in cells.groupby(["noise", "ties"]):
        per_target = block.groupby("target").mean(numeric_only=True)
        per_target["m1"] = per_target.ratio_A - per_target.ratio_B
        per_target["m2"] = per_target.ratio_Aprime - per_target.ratio_Bprime
        targets = sorted(per_target.index)
        clusters = build_clusters(args.overlap, targets) if args.overlap else {t: t for t in targets}
        series = pd.Series(per_target.index.map(clusters), index=per_target.index)
        record = {"noise": kind, "ties": ties, "n_targets": len(per_target),
                  "mean_tie_share": float(per_target.tie_share.mean()),
                  "mean_sigma": float(per_target.sigma.mean()),
                  "mean_cliff_fraction": float(per_target.cliff_fraction.mean()),
                  "mean_membership_agreement": float(per_target.membership_agreement.mean()),
                  "mean_measurement_sd": float(per_target.measurement_sd.mean()),
                  "mean_observed_cliff_fraction": float(
                      per_target.observed_cliff_fraction.mean())
                  if "observed_cliff_fraction" in per_target else float("nan")}
        for name in ("ratio_A", "ratio_B", "m1", "m2"):
            stats = cluster_bootstrap(per_target[name].dropna(),
                                      series.reindex(per_target[name].dropna().index))
            record[f"{name}_mean"] = stats.get("mean")
            record[f"{name}_ci_low"] = stats.get("cluster_ci_low")
            record[f"{name}_ci_high"] = stats.get("cluster_ci_high")
        record["excess_A"] = record["ratio_A_mean"] - 1.0
        record["attenuation_share_of_excess"] = (record["m1_mean"] / record["excess_A"]
                                                 if record["excess_A"] else np.nan)
        summary.append(record)
    table = pd.DataFrame(summary)
    table.to_csv(args.out / "semisynthetic_selection_summary.csv", index=False)
    (args.out / "semisynthetic_selection_environment.json").write_text(json.dumps({
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"), "sigma": args.sigma,
        "repeats": args.repeats, "protocol": args.protocol, "seeds": args.seeds,
        "latent": f"SVR-Tanimoto(C={SVR_C}) fitted to the real potencies, used as a smooth "
                  f"latent field; no discontinuity is introduced anywhere",
        "cliff_log_gap": CLIFF_LOG_GAP,
    }, indent=2))

    print()
    print(table[["noise", "ties", "n_targets", "mean_sigma", "mean_tie_share",
                 "mean_membership_agreement", "mean_cliff_fraction", "ratio_A_mean",
                 "ratio_B_mean", "m1_mean", "m1_ci_low", "m1_ci_high",
                 "attenuation_share_of_excess"]].to_string(index=False))


if __name__ == "__main__":
    main()
