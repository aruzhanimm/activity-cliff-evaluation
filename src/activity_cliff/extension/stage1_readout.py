"""Read out Stage 1: the five declared endpoints on the independent potency panel.

Consumes only the cells written by `run_extension.py` on the MTAC panel and the strata
fixed in `docs/DATA_AUDIT_EXTENSION.md` §1.6. Nothing is refitted and no configuration is chosen here.

  E1 (primary)  at matched subset size, does a label-free difficulty axis separate test
                error better than the panel's own cliff subset?  Paired per-target
                difference of ratios, sizing from the non-test cliff fraction with labels
                restricted to non-test molecules.
  E2            the cliff/non-cliff ratio band across the eleven predictors, and the paired
                difference between the tuned kernel model and the k = 16 local mean.
  E3            the closed-form selection account, applied to a panel it was never fitted
                to: per-target noise solved from that target's own cliff fraction, degrees
                measured from the structures, ratio predicted by quadrature. The account is
                calibrated per target on three observed quantities -- that target's test
                cliff fraction, its test mean squared error and its degree distribution --
                so the only free quantity is how that error splits between the cliff and
                non-cliff subsets. It is a consistency check, not an out-of-sample forecast,
                and it is reported per stratum because the pooled residual is a cancellation.
  E4            does the ranking of the sixteen label-free signals transfer from
                MoleculeACE to this panel?
  E5            monotonicity of error across difficulty quartiles.

Every endpoint is computed three times: on the primary stratum, on the secondary stratum
(reported as a reproduction, never pooled), and on the structurally disjoint subset.

Run:
  .venv/bin/python -I activity_cliff/extension/stage1_readout.py \
      --results $RESULTS/mtac --data $MTAC_PANEL \
      --eligibility results/extension/mtac_eligibility.csv \
      --fractions results/extension/mtac_nontest_cliff_fraction.csv \
      --overlap results/extension/mtac_cross_target_overlap.csv \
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
from scipy.optimize import brentq
from scipy.stats import pearsonr, spearmanr

CODE_ROOT = pathlib.Path(__file__).resolve().parents[4]

from activity_cliff.audit.audit_ndse_signals import (PRIMARY, SIGNALS, benjamini_hochberg, bootstrap,
                               holm, ratio, sizing_rules, top_fraction)
from activity_cliff.cluster_statistics import build_clusters
from activity_cliff.audit.verify_statistics import selection_moments

STRATA = ("primary_new_target", "secondary_shared_target")
REFERENCE_METHOD = "Global-selected"     # the validation-selected kernel model
LOCAL_METHOD = "KNN"                     # the similarity-weighted average of 16 fitting labels


# --------------------------------------------------------------------------- #
# E1, E4, E5 — from the difficulty cells
# --------------------------------------------------------------------------- #
def difficulty_cells(results: pathlib.Path, fractions: pd.DataFrame,
                     expected: int | None = None) -> pd.DataFrame:
    files = sorted(glob.glob(str(results / "difficulty" / "*/*/*/per_molecule.csv")))
    if not files:
        raise SystemExit(f"no difficulty cells under {results}")
    if expected is not None and len(files) != expected:
        raise SystemExit(f"expected {expected} difficulty cells under {results}, found "
                         f"{len(files)}; refusing to aggregate a partial run")
    key = fractions.set_index(["target", "protocol", "seed"])
    rows, quartiles = [], []
    for path in files:
        frame = pd.read_csv(path)
        target = frame.target.iloc[0]
        protocol = frame.protocol.iloc[0]
        seed = int(frame.seed.iloc[0])
        assert set(frame.partition) == {"test"}, f"{path}: not the test partition"
        frame["abs_prediction_minus_local_mean"] = frame.prediction_minus_local_mean.abs()
        frame["abs_deviation_from_local_mean"] = frame.deviation_from_local_mean.abs()
        error = frame.abs_error.to_numpy()
        cliff = frame.cliff_official.to_numpy().astype(bool)
        row = key.loc[(target, protocol, seed)]
        rules = sizing_rules(cliff, float(row.frac_published_nontest), float(row.frac_restricted))
        entry = {"target": target, "protocol": protocol, "seed": seed, "n_test": len(frame),
                 "cliff_fraction": float(cliff.mean()), "ratio_cliff": ratio(error, cliff),
                 "rmse": float(np.sqrt((error ** 2).mean()))}
        entry.update({f"frac_{name}": value for name, value in rules.items()})
        for column, orientation, _ in SIGNALS:
            score = orientation * frame[column].to_numpy(float)
            for name, fraction in rules.items():
                hard = top_fraction(score, fraction)
                entry[f"ratio::{column}::{name}"] = ratio(error, hard)
                if column == PRIMARY:
                    entry[f"overlap::{name}"] = float(cliff[hard].mean())
        rows.append(entry)

        # E5: error across quartiles of the primary label-free axis
        axis = frame[PRIMARY].to_numpy(float)
        edges = np.quantile(axis, [0.25, 0.5, 0.75])
        bucket = np.digitize(axis, edges)
        record = {"target": target, "protocol": protocol, "seed": seed}
        for q in range(4):
            mask = bucket == q
            record[f"q{q + 1}_rmse"] = (float(np.sqrt((error[mask] ** 2).mean()))
                                        if mask.any() else np.nan)
            record[f"q{q + 1}_n"] = int(mask.sum())
        record["q4_over_q1"] = (record["q4_rmse"] / record["q1_rmse"]
                                if record["q1_rmse"] else np.nan)
        record["monotone"] = bool(np.all(np.diff([record[f"q{q+1}_rmse"] for q in range(4)]) > 0))
        quartiles.append(record)
    return pd.DataFrame(rows), pd.DataFrame(quartiles)


def e1_and_e4(cells: pd.DataFrame, clusters: dict, sizing: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    sizing_rows, signal_rows = [], []
    for protocol, block in cells.groupby("protocol"):
        per_target = block.groupby("target", as_index=False).mean(numeric_only=True).set_index("target")
        series = pd.Series(per_target.index.map(clusters), index=per_target.index)
        rules = [c[len("frac_"):] for c in per_target.columns if c.startswith("frac_")]
        for name in rules:
            delta = per_target[f"ratio::{PRIMARY}::{name}"] - per_target.ratio_cliff
            sizing_rows.append({
                "protocol": protocol, "signal": PRIMARY, "sizing": name,
                "mean_fraction": float(per_target[f"frac_{name}"].mean()),
                "ratio_signal": float(per_target[f"ratio::{PRIMARY}::{name}"].mean()),
                "ratio_cliff": float(per_target.ratio_cliff.mean()),
                "sizing_depends_on_test_labels": {"cliff_observed": "direct",
                                                  "nontest_published": "indirect"}.get(name, "none"),
                "overlap_with_cliff_subset": float(per_target[f"overlap::{name}"].mean()),
                **bootstrap(delta, series)})
        stats = []
        for column, orientation, label_free in SIGNALS:
            value = per_target[f"ratio::{column}::{sizing}"]
            vs_cliff = bootstrap(value - per_target.ratio_cliff, series)
            stats.append({"protocol": protocol, "sizing": sizing, "signal": column,
                          "orientation": orientation, "label_free": label_free,
                          "ratio_mean": float(value.mean()),
                          "vs_cliff_delta": vs_cliff["mean"],
                          "vs_cliff_ci_low": vs_cliff["cluster_ci_low"],
                          "vs_cliff_ci_high": vs_cliff["cluster_ci_high"],
                          "vs_cliff_p": vs_cliff["p_two_sided"],
                          "vs_cliff_wins": vs_cliff["wins"],
                          "n_targets": vs_cliff["n_targets"],
                          "n_clusters": vs_cliff["n_clusters"]})
        table = pd.DataFrame(stats)
        family = table.label_free.to_numpy()
        p = table.vs_cliff_p.to_numpy().copy()
        adj_holm = np.full(len(p), np.nan)
        adj_bh = np.full(len(p), np.nan)
        adj_holm[family] = holm(p[family])
        adj_bh[family] = benjamini_hochberg(p[family])
        table["vs_cliff_p_holm"] = adj_holm
        table["vs_cliff_p_bh"] = adj_bh
        signal_rows.append(table)
    return pd.DataFrame(sizing_rows), pd.concat(signal_rows, ignore_index=True)


# --------------------------------------------------------------------------- #
# E2 — from the fingerprint cells
# --------------------------------------------------------------------------- #
def e2(results: pathlib.Path, clusters: dict,
       members: set[str] | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    files = sorted(glob.glob(str(results / "fingerprint" / "*/*/*/metrics.csv")))
    if not files:
        return pd.DataFrame(), pd.DataFrame()
    frame = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    frame = frame[frame.interval == "constant"]
    if members is not None:
        # The band is a property of the stratum, not of the whole panel: without this the
        # same numbers were written under every stratum's name.
        frame = frame[frame.target.isin(members)]
    if frame.empty:
        return pd.DataFrame(), pd.DataFrame()
    frame["ratio"] = frame.cliff_rmse / frame.noncliff_rmse
    band, paired = [], []
    for protocol, block in frame.groupby("protocol"):
        per_target = block.pivot_table(index="target", columns="method", values="ratio",
                                       aggfunc="mean")
        cliff_rmse = block.pivot_table(index="target", columns="method", values="cliff_rmse",
                                       aggfunc="mean")
        series = pd.Series(per_target.index.map(clusters), index=per_target.index)
        for method in per_target.columns:
            band.append({"protocol": protocol, "method": method,
                         "ratio_mean": float(per_target[method].mean()),
                         "cliff_rmse_mean": float(cliff_rmse[method].mean()),
                         "n_targets": int(per_target[method].notna().sum())})
        if {REFERENCE_METHOD, LOCAL_METHOD} <= set(per_target.columns):
            delta = (per_target[REFERENCE_METHOD] - per_target[LOCAL_METHOD]).dropna()
            paired.append({"protocol": protocol,
                           "comparison": f"{REFERENCE_METHOD} - {LOCAL_METHOD}",
                           **bootstrap(delta, pd.Series(delta.index.map(clusters),
                                                        index=delta.index))})
    return pd.DataFrame(band), pd.DataFrame(paired)


# --------------------------------------------------------------------------- #
# E3 — the closed-form account on a panel it was not fitted to
# --------------------------------------------------------------------------- #
def e3(results: pathlib.Path, degrees: pd.DataFrame) -> pd.DataFrame:
    files = sorted(glob.glob(str(results / "difficulty" / "*/official/*/per_molecule.csv")))
    index = degrees.set_index(["target", "smiles"]).degree
    rows = []
    for path in files:
        frame = pd.read_csv(path)
        target = frame.target.iloc[0]
        seed = int(frame.seed.iloc[0])
        try:
            m = index.loc[target].loc[frame.smiles].to_numpy()
        except KeyError:
            continue
        d, counts = np.unique(m, return_counts=True)
        probs = counts / counts.sum()
        cliff = frame.cliff_official.to_numpy().astype(bool)
        e2_ = frame.abs_error.to_numpy() ** 2
        f, v = float(cliff.mean()), float(e2_.mean())
        if selection_moments(np.sqrt(v), d, probs)[0] >= f:
            sigma = brentq(lambda s: selection_moments(s, d, probs)[0] - f, 0.05, np.sqrt(v))
            fraction, predicted = selection_moments(sigma, d, probs, v - sigma ** 2)
        else:
            sigma = fraction = predicted = np.nan
        rows.append({"target": target, "protocol": "official", "seed": seed,
                     "cliff_fraction": f, "degree_mean": float(m.mean()),
                     "degree_zero_share": float(np.mean(m == 0)), "sigma": sigma,
                     "fraction_reproduced": fraction, "ratio_predicted": predicted,
                     "ratio_observed": float(np.sqrt(e2_[cliff].mean() / e2_[~cliff].mean()))})
    return pd.DataFrame(rows)


def declared_family(sizing_all: pd.DataFrame, paired: pd.DataFrame, quartiles: pd.DataFrame,
                    theory_rows: list, transfer: dict, sizing: str) -> pd.DataFrame:
    """The Stage 1 family of five declared in EXTENSION_PROTOCOL.md 2.4, Holm-corrected.

    One family per protocol, on the primary stratum only, exactly as pre-registered. E3 is
    entered as its declared statistic -- the correlation between the predicted and observed
    per-target ratio -- in the Pearson form the closed phase used, and only on `official`,
    which is the protocol the account was solved on. Everything else this read-out prints
    (other sizings, other signals, the secondary and robustness strata) is exploratory and
    carries no family-wise claim.
    """
    primary_theory = next((r for r in theory_rows if r["stratum"] == "primary_new_target"), None)
    rows = []
    for protocol in ("official", "scaffold"):
        members = []
        e1 = sizing_all[(sizing_all.stratum == "primary_new_target")
                        & (sizing_all.protocol == protocol) & (sizing_all.sizing == sizing)]
        if len(e1):
            members.append(("E1", "difficulty axis minus cliff subset, prospective sizing",
                            float(e1["mean"].iloc[0]), float(e1.p_two_sided.iloc[0])))
        e2 = paired[(paired.stratum == "primary_new_target") & (paired.protocol == protocol)]
        if len(e2):
            members.append(("E2", "SVR-Tanimoto minus k=16 local mean, ratio",
                            float(e2["mean"].iloc[0]), float(e2.p_two_sided.iloc[0])))
        if primary_theory is not None and protocol == "official":
            members.append(("E3", "Pearson r, predicted vs observed per-target ratio",
                            primary_theory["pearson_r"], primary_theory["pearson_p"]))
        if protocol in transfer:
            members.append(("E4", "Spearman, signal ranking MoleculeACE -> MTAC",
                            transfer[protocol]["spearman"], transfer[protocol]["p"]))
        e5 = quartiles[(quartiles.stratum == "primary_new_target")
                       & (quartiles.protocol == protocol)]
        if len(e5):
            members.append(("E5", "Q4 minus Q1 macro RMSE",
                            float(e5.delta_mean.iloc[0]), float(e5.delta_p_two_sided.iloc[0])))
        if not members:
            continue
        p = np.array([m[3] for m in members])
        adjusted = holm(p)
        for (eid, what, statistic, raw), adj in zip(members, adjusted):
            rows.append({"protocol": protocol, "endpoint": eid, "statistic_name": what,
                         "statistic": statistic, "p": raw, "p_holm": float(adj),
                         "family_size": len(members), "resolves_at_005": bool(adj < 0.05),
                         "stratum": "primary_new_target", "role":
                         "primary" if eid == "E1" else "secondary, in the declared family"})
    return pd.DataFrame(rows)


def theory_stats(name: str, per_target: pd.DataFrame, members: set) -> dict | None:
    """E3 for one stratum, in both correlation forms.

    The closed phase quoted a Pearson r (`manuscript_ieee/make_figures.py`, `theory_figure`),
    so Pearson is the like-for-like comparison and is reported first; Spearman is reported
    beside it because the Pearson value on MoleculeACE is carried by a single distant target.
    """
    block = per_target[per_target.index.isin(members)].dropna(subset=["ratio_predicted"])
    if len(block) < 3:
        return None
    pear = pearsonr(block.ratio_predicted, block.ratio_observed)
    spear = spearmanr(block.ratio_predicted, block.ratio_observed)
    return {
        "stratum": name,
        "n_targets": int(len(block)),
        "mean_predicted": float(block.ratio_predicted.mean()),
        "mean_observed": float(block.ratio_observed.mean()),
        "signed_residual": float((block.ratio_predicted - block.ratio_observed).mean()),
        "mean_absolute_residual": float((block.ratio_predicted - block.ratio_observed).abs().mean()),
        "pearson_r": float(pear.statistic), "pearson_p": float(pear.pvalue),
        "spearman_rho": float(spear.statistic), "spearman_p": float(spear.pvalue),
        "median_implied_sigma": float(block.sigma.median()),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results", required=True, type=pathlib.Path)
    ap.add_argument("--eligibility", required=True, type=pathlib.Path)
    ap.add_argument("--fractions", required=True, type=pathlib.Path)
    ap.add_argument("--overlap", required=True, type=pathlib.Path)
    ap.add_argument("--degrees", type=pathlib.Path)
    ap.add_argument("--reference-signals", type=pathlib.Path,
                    help="ndse_signal_comparison.csv from the MoleculeACE study, for E4")
    ap.add_argument("--out", required=True, type=pathlib.Path)
    ap.add_argument("--expected-cells", type=int,
                    help="refuse to aggregate unless exactly this many cells exist")
    ap.add_argument("--sizing", default="nontest_restricted")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    eligibility = pd.read_csv(args.eligibility)
    fractions = pd.read_csv(args.fractions)
    cells, quartiles = difficulty_cells(args.results, fractions, args.expected_cells)
    cells.to_csv(args.out / "mtac_ndse_per_cell.csv", index=False)
    quartiles.to_csv(args.out / "mtac_quartile_monotonicity.csv", index=False)

    strata = {
        "primary_new_target": set(eligibility[eligibility.stratum == "primary_new_target"].target),
        "secondary_shared_target": set(
            eligibility[eligibility.stratum == "secondary_shared_target"].target),
        "robustness_disjoint": set(eligibility[eligibility.in_robustness_subset].target),
    }
    # the result tables name targets with the endpoint suffix the panel was staged under
    strata = {name: {f"{t}_Ki" for t in members} for name, members in strata.items()}

    sizing_tables, signal_tables, quartile_rows = [], [], []
    for name, members in strata.items():
        block = cells[cells.target.isin(members)]
        if block.empty:
            continue
        clusters = build_clusters(args.overlap, sorted(block.target.unique()))
        sizing_table, signal_table = e1_and_e4(block, clusters, args.sizing)
        sizing_tables.append(sizing_table.assign(stratum=name))
        signal_tables.append(signal_table.assign(stratum=name))

        q = quartiles[quartiles.target.isin(members)]
        for protocol, qb in q.groupby("protocol"):
            per_target = qb.groupby("target").mean(numeric_only=True)
            series = pd.Series(per_target.index.map(clusters), index=per_target.index)
            quartile_rows.append({
                "stratum": name, "protocol": protocol,
                **{f"q{i+1}_rmse": float(per_target[f"q{i+1}_rmse"].mean()) for i in range(4)},
                "q4_over_q1": float(per_target.q4_over_q1.mean()),
                "n_monotone_targets": int(per_target.monotone.sum()),
                "n_targets": int(len(per_target)),
                **{f"delta_{k}": v for k, v in bootstrap(
                    per_target.q4_rmse - per_target.q1_rmse, series).items()}})

    sizing_all = pd.concat(sizing_tables, ignore_index=True)
    sizing_all.to_csv(args.out / "mtac_sizing_sensitivity.csv", index=False)
    signals = pd.concat(signal_tables, ignore_index=True)
    signals.to_csv(args.out / "mtac_signal_comparison.csv", index=False)
    quartile_summary = pd.DataFrame(quartile_rows)
    quartile_summary.to_csv(args.out / "mtac_quartile_summary.csv", index=False)

    # E2
    band_rows, paired_rows = [], []
    for name, members in strata.items():
        clusters = build_clusters(args.overlap, sorted(members))
        band, paired = e2(args.results, clusters, members)
        if len(band):
            band_rows.append(band[band.method.notna()].assign(stratum=name))
        if len(paired):
            paired_rows.append(paired.assign(stratum=name))
    if band_rows:
        pd.concat(band_rows, ignore_index=True).to_csv(
            args.out / "mtac_ratio_band.csv", index=False)
    paired_all = pd.concat(paired_rows, ignore_index=True) if paired_rows else pd.DataFrame()
    if paired_rows:
        paired_all.to_csv(args.out / "mtac_ratio_paired.csv", index=False)

    # E3
    if args.degrees and args.degrees.exists():
        theory = e3(args.results, pd.read_csv(args.degrees))
        theory.to_csv(args.out / "mtac_degree_null.csv", index=False)
    else:
        theory = pd.DataFrame()

    # E4 transfer of the signal ranking
    transfer = {}
    if args.reference_signals and args.reference_signals.exists():
        reference = pd.read_csv(args.reference_signals)
        for protocol in signals.protocol.unique():
            ours = signals[(signals.stratum == "primary_new_target")
                           & (signals.protocol == protocol)].set_index("signal").ratio_mean
            theirs = reference[(reference.protocol == protocol)
                               & (reference.sizing == args.sizing)].set_index("signal").ratio_mean
            common = sorted(set(ours.index) & set(theirs.index))
            if len(common) >= 5:
                rho = spearmanr(ours[common], theirs[common])
                transfer[protocol] = {"n_signals": len(common),
                                      "spearman": float(rho.statistic),
                                      "p": float(rho.pvalue)}

    summary = {
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "n_cells": int(len(cells)), "sizing": args.sizing,
        "strata_sizes": {name: len(members & set(cells.target)) for name, members in strata.items()},
        "e4_signal_ranking_transfer": transfer,
    }
    if len(theory):
        per_target = theory.groupby("target").mean(numeric_only=True)
        blocks = {name: set(members) for name, members in strata.items()}
        blocks["pooled_all_targets"] = set(per_target.index)
        e3_rows = [theory_stats(name, per_target, members)
                   for name, members in blocks.items()]
        e3_rows = [row for row in e3_rows if row is not None]
        pd.DataFrame(e3_rows).to_csv(args.out / "mtac_theory_by_stratum.csv", index=False)
        by_name = {row["stratum"]: row for row in e3_rows}
        # The primary stratum is the endpoint; the pooled figure is kept only because it was
        # published once, and is marked as what it is.
        summary["e3"] = {
            "primary_endpoint": "primary_new_target",
            "calibrated_on": ["observed test cliff fraction of that target",
                              "observed test mean squared error of that target",
                              "consensus-graph degree distribution of that target"],
            "free_quantity": "the cliff / non-cliff split of that error",
            "comparable_form_vs_moleculeace": "pearson",
            "strata": by_name,
        }
    else:
        e3_rows = []

    family = declared_family(sizing_all, paired_all, quartile_summary, e3_rows, transfer,
                             args.sizing)
    if len(family):
        family.to_csv(args.out / "mtac_stage1_families.csv", index=False)
        summary["declared_family"] = {
            protocol: {row.endpoint: {"statistic": row.statistic, "p": row.p,
                                      "p_holm": row.p_holm,
                                      "resolves": row.resolves_at_005}
                       for row in block.itertuples()}
            for protocol, block in family.groupby("protocol")}
    (args.out / "mtac_stage1_summary.json").write_text(json.dumps(summary, indent=2))

    print(json.dumps(summary, indent=2))
    print("\n=== E1: primary endpoint, sizing = %s ===" % args.sizing)
    sizing_all = pd.concat(sizing_tables, ignore_index=True)
    show = sizing_all[(sizing_all.sizing == args.sizing)]
    for _, r in show.iterrows():
        print(f"  {r.stratum:<26}{r.protocol:<10} cliff={r.ratio_cliff:.4f} "
              f"signal={r.ratio_signal:.4f} delta={r['mean']:+.4f} "
              f"[{r.cluster_ci_low:+.4f}, {r.cluster_ci_high:+.4f}] p={r.p_two_sided:.4f} "
              f"n={r.n_targets} clusters={r.n_clusters}")


if __name__ == "__main__":
    main()
