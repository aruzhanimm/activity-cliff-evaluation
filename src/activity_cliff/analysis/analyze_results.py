"""Aggregate every experiment into summary tables and figures.

Reads whatever result directories exist and writes to ``report/``. Each table is
a CSV so that every number in any later write-up can be traced back to it, and
each figure is generated from exactly that CSV.

Statistical conventions used throughout
---------------------------------------
* Targets carry equal weight (macro averaging), matching the benchmark's own
  convention.
* Across-target intervals are reported as a paired bootstrap over targets and are
  explicitly exploratory: 103 target pairs share molecules and CHEMBL233_Ki and
  CHEMBL237_Ki share 1979, so targets are not independent samples.
* Where several seeds exist, per-target values are averaged over seeds before any
  across-target statistic, so seeds do not inflate the apparent sample size.
"""
from __future__ import annotations

import argparse
import glob
import json
import pathlib

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({
    "figure.dpi": 160, "savefig.dpi": 300, "font.size": 9,
    "axes.grid": True, "grid.alpha": 0.25, "axes.spines.top": False,
    "axes.spines.right": False, "savefig.bbox": "tight",
})
PALETTE = ["#3b6ea5", "#c1554a", "#4f8a5b", "#8a6fa8", "#b8873a", "#5f8ca8", "#8c8c8c"]


def load_many(pattern: str) -> pd.DataFrame:
    files = sorted(glob.glob(pattern))
    if not files:
        return pd.DataFrame()
    return pd.concat([pd.read_csv(f) for f in files], ignore_index=True)


def paired_bootstrap(values: pd.Series, n: int = 10000, seed: int = 42) -> tuple[float, float, float]:
    """Mean and a percentile interval over targets. Exploratory, see module docstring."""
    data = values.dropna().to_numpy()
    if len(data) < 2:
        return (float(data.mean()) if len(data) else np.nan, np.nan, np.nan)
    rng = np.random.default_rng(seed)
    draws = rng.choice(data, (n, len(data)), replace=True).mean(1)
    return float(data.mean()), float(np.quantile(draws, 0.025)), float(np.quantile(draws, 0.975))


# --------------------------------------------------------------------------- #
def representation_floors(out: pathlib.Path) -> None:
    path = pathlib.Path("audit/representation_floors_summary.csv")
    if not path.is_file():
        return
    table = pd.read_csv(path)
    keep = ["ecfp_binary_r1_b2048", "ecfp_binary_r2_b1024", "ecfp_binary_r2_b2048",
            "ecfp_binary_r2_b8192", "ecfp_count_r2_b2048", "ecfp_binary_r3_b2048",
            "ecfp_count_r3_b2048", "maccs_166", "fcfp_binary_r2_b2048",
            "atompair_count_b2048", "rdkit_descriptors", "graph_canonical_smiles"]
    sub = table[table.representation.isin(keep)].copy()
    sub["label"] = sub.representation.str.replace("_", " ")
    sub = sub.sort_values("macro_rmse_floor_test_cliff")
    fig, ax = plt.subplots(figsize=(6.2, 3.4))
    ax.barh(sub.label, sub.macro_rmse_floor_test_cliff, color=PALETTE[0], label="cliff subset")
    ax.barh(sub.label, sub.macro_rmse_floor_test, color=PALETTE[5], alpha=0.55, height=0.5,
            label="all test molecules")
    ax.set_xlabel("attainable RMSE floor from representation collisions (log units)")
    ax.legend(frameon=False, fontsize=8)
    ax.set_title("Collisions bound the error only for low-resolution representations", fontsize=9)
    fig.savefig(out / "fig_representation_floors.png")
    plt.close(fig)
    sub.to_csv(out / "table_representation_floors.csv", index=False)

    taxonomy = pathlib.Path("audit/collision_taxonomy.csv")
    if taxonomy.is_file():
        tax = pd.read_csv(taxonomy)
        agg = tax.groupby("cause").agg(groups=("cause", "size"), molecules=("group_size", "sum"),
                                       harmful=("potency_range_log", lambda s: int((s > 1).sum())),
                                       max_range=("potency_range_log", "max")).reset_index()
        agg.to_csv(out / "table_collision_taxonomy.csv", index=False)
        fig, ax = plt.subplots(figsize=(4.2, 2.6))
        order = ["hashing", "binarisation", "representation"]
        agg = agg.set_index("cause").reindex([c for c in order if c in set(agg.cause)]).reset_index()
        ax.bar(agg.cause, agg.groups, color=PALETTE[1], label="collision groups")
        ax.bar(agg.cause, agg.harmful, color=PALETTE[2], label="groups with >1 log gap")
        ax.set_ylabel("count")
        ax.set_title("Cause of fingerprint collisions (ECFP r=2, 2048 bits)", fontsize=9)
        ax.legend(frameon=False, fontsize=8)
        fig.savefig(out / "fig_collision_taxonomy.png")
        plt.close(fig)


def selection_effect(out: pathlib.Path) -> None:
    theory = pathlib.Path("analysis/selection_inflation_theory.csv")
    if theory.is_file():
        t = pd.read_csv(theory)
        fig, ax = plt.subplots(figsize=(4.6, 3.0))
        ax.plot(t.sigma, t.analytic_inflation_single_neighbour, "o-", color=PALETTE[0],
                label="analytic, 1 neighbour")
        for i, m in enumerate((1, 5, 20)):
            col = f"mc_inflation_m{m}"
            if col in t:
                ax.plot(t.sigma, t[col], "s--", color=PALETTE[i + 1], ms=3.5,
                        label=f"simulated, {m} neighbours")
        ax.axhline(1.0, color="black", lw=0.8)
        ax.set_xlabel("label noise $\\sigma$ (log units)")
        ax.set_ylabel("RMSE inflation on the cliff subset")
        ax.set_title("A perfect predictor of a smooth mean still fails the cliff metric", fontsize=9)
        ax.legend(frameon=False, fontsize=7.5)
        fig.savefig(out / "fig_selection_theory.png")
        plt.close(fig)

    matched = pathlib.Path("analysis/cliff_selection_matched.csv")
    if matched.is_file():
        m = pd.read_csv(matched)
        well = m[(m.null_cliff_fraction - m.published_cliff_fraction).abs() <= 0.1]
        rows = [{"set": "all targets", "n": len(m), "real_gap_ratio": m.real_gap_ratio.mean(),
                 "null_gap_ratio": m.null_gap_ratio.mean()},
                {"set": "cliff-fraction matched", "n": len(well),
                 "real_gap_ratio": well.real_gap_ratio.mean(),
                 "null_gap_ratio": well.null_gap_ratio.mean()}]
        summary = pd.DataFrame(rows)
        summary.to_csv(out / "table_selection_null.csv", index=False)
        fig, ax = plt.subplots(figsize=(4.4, 3.4))
        ax.scatter(m.real_gap_ratio, m.null_gap_ratio, s=22, color=PALETTE[0], alpha=0.8)
        lim = [0.7, max(2.4, m.real_gap_ratio.max() * 1.05)]
        ax.plot(lim, lim, color="black", lw=0.8, ls="--", label="equal")
        ax.axhline(1.0, color=PALETTE[1], lw=0.8, label="no gap")
        ax.set_xlim(lim); ax.set_ylim(0.7, 1.6)
        ax.set_xlabel("real data: cliff / non-cliff RMSE ratio")
        ax.set_ylabel("smooth null with no true cliffs")
        ax.set_title("Part of the gap survives without any discontinuity", fontsize=9)
        ax.legend(frameon=False, fontsize=8)
        fig.savefig(out / "fig_selection_null.png")
        plt.close(fig)


def similarity_mismatch(out: pathlib.Path) -> None:
    path = pathlib.Path("analysis/cliff_selection_meta.csv")
    if not path.is_file():
        return
    m = pd.read_csv(path)
    cols = {"share_cliff_pairs_flagged_by_ecfp_cliff": "ECFP Tanimoto",
            "share_cliff_pairs_flagged_by_framework": "generic framework",
            "share_cliff_pairs_flagged_by_levenshtein": "SMILES edit distance"}
    present = [c for c in cols if c in m.columns]
    if not present:
        return
    summary = pd.DataFrame({"measure": [cols[c] for c in present],
                            "mean_share_of_cliff_pairs_flagged": [m[c].mean() for c in present],
                            "min": [m[c].min() for c in present],
                            "max": [m[c].max() for c in present]})
    summary["n_targets"] = len(m)
    summary.to_csv(out / "table_similarity_attribution.csv", index=False)
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9))
    axes[0].bar(summary.measure, summary.mean_share_of_cliff_pairs_flagged, color=PALETTE[:3])
    axes[0].set_ylabel("share of official cliff pairs flagged")
    axes[0].set_title("Which rule makes a pair a cliff", fontsize=9)
    axes[0].tick_params(axis="x", labelrotation=18)
    if "median_model_sim_of_cliff_pairs" in m:
        axes[1].hist(m.median_model_sim_of_cliff_pairs, bins=14, color=PALETTE[0])
        axes[1].axvline(0.9, color=PALETTE[1], lw=1.2, label="similarity threshold 0.9")
        axes[1].set_xlabel("median Tanimoto of cliff pairs\nin the model's own fingerprint space")
        axes[1].set_ylabel("targets")
        axes[1].legend(frameon=False, fontsize=7.5)
        axes[1].set_title("Cliff pairs are not fingerprint-similar", fontsize=9)
    fig.savefig(out / "fig_similarity_mismatch.png")
    plt.close(fig)


def method_comparison(out: pathlib.Path, results: str, name: str, metric_cliff="cliff_rmse") -> pd.DataFrame:
    frame = load_many(f"{results}/*/*/*/*metrics.csv")
    if frame.empty:
        return frame
    frame = frame[frame.interval == "local"] if "interval" in frame else frame
    frame = frame.copy()
    frame["seed_ratio"] = frame[metric_cliff] / frame.noncliff_rmse
    per_target = frame.groupby(["protocol", "target", "method"], as_index=False).mean(numeric_only=True)
    rows = []
    for (protocol, method), block in per_target.groupby(["protocol", "method"]):
        entry = {"protocol": protocol, "method": method, "n_targets": block.target.nunique()}
        for column in ("rmse", metric_cliff, "noncliff_rmse", "coverage", "width", "aurc_mae"):
            if column in block:
                mean, low, high = paired_bootstrap(block[column])
                entry[column] = mean
                entry[f"{column}_ci_low"], entry[f"{column}_ci_high"] = low, high
        if metric_cliff in block and "noncliff_rmse" in block:
            entry["gap_ratio"] = block.seed_ratio.mean()
            entry["ratio_of_macro_rmses"] = block[metric_cliff].mean() / block.noncliff_rmse.mean()
        rows.append(entry)
    table = pd.DataFrame(rows).sort_values(["protocol", metric_cliff])
    table.to_csv(out / f"table_{name}.csv", index=False)

    for protocol in table.protocol.unique():
        sub = table[table.protocol == protocol].copy()
        fig, ax = plt.subplots(figsize=(6.0, 0.32 * len(sub) + 1.4))
        ypos = np.arange(len(sub))
        ax.barh(ypos, sub[metric_cliff], color=PALETTE[0], height=0.62)
        if f"{metric_cliff}_ci_low" in sub:
            ax.errorbar(sub[metric_cliff], ypos,
                        xerr=[sub[metric_cliff] - sub[f"{metric_cliff}_ci_low"],
                              sub[f"{metric_cliff}_ci_high"] - sub[metric_cliff]],
                        fmt="none", ecolor="black", elinewidth=0.8, capsize=2)
        ax.set_yticks(ypos); ax.set_yticklabels(sub.method, fontsize=7.5)
        ax.invert_yaxis()
        ax.set_xlabel("macro cliff RMSE (log units), equal weight per target")
        ax.set_title(f"{name}, {protocol} split", fontsize=9)
        lo = min(sub[metric_cliff]) * 0.95
        ax.set_xlim(lo, max(sub[metric_cliff]) * 1.02)
        fig.savefig(out / f"fig_{name}_{protocol}.png")
        plt.close(fig)
    return table


def difficulty(out: pathlib.Path, results="results_difficulty_dev", suffix="_dev") -> None:
    rank = load_many(f"{results}/*/*/*/difficulty_ranking{suffix}.csv")
    if not rank.empty:
        per = rank.groupby(["target", "signal"], as_index=False).mean(numeric_only=True)
        rows = []
        for signal, block in per.groupby("signal"):
            mean, low, high = paired_bootstrap(block.spearman_vs_abs_error)
            rows.append({"signal": signal, "n_targets": block.target.nunique(),
                         "spearman_vs_abs_error": mean, "ci_low": low, "ci_high": high,
                         "aurc_mae": block.aurc_mae.mean(),
                         "mae_at_coverage_50": block.mae_at_coverage_50.mean(),
                         "mae_full_coverage": block.mae_full_coverage.mean()})
        table = pd.DataFrame(rows).sort_values("spearman_vs_abs_error", ascending=False)
        table.to_csv(out / "table_difficulty_signals.csv", index=False)
        fig, ax = plt.subplots(figsize=(5.6, 0.3 * len(table) + 1.2))
        ypos = np.arange(len(table))
        ax.barh(ypos, table.spearman_vs_abs_error, color=PALETTE[0], height=0.6)
        ax.errorbar(table.spearman_vs_abs_error, ypos,
                    xerr=[table.spearman_vs_abs_error - table.ci_low,
                          table.ci_high - table.spearman_vs_abs_error],
                    fmt="none", ecolor="black", elinewidth=0.8, capsize=2)
        ax.set_yticks(ypos); ax.set_yticklabels(table.signal, fontsize=7.5); ax.invert_yaxis()
        ax.set_xlabel("Spearman correlation with absolute error")
        ax.set_title("Difficulty signals computable without the molecule's own label", fontsize=9)
        fig.savefig(out / "fig_difficulty_signals.png")
        plt.close(fig)

    cover = load_many(f"{results}/*/*/*/conformal_coverage{suffix}.csv")
    if not cover.empty:
        per = cover.groupby(["target", "scale"], as_index=False).mean(numeric_only=True)
        cols = ["coverage", "coverage_official", "coverage_tight80", "mean_width", "width_official"]
        table = per.groupby("scale", as_index=False)[[c for c in cols if c in per]].mean()
        table["n_targets"] = per.groupby("scale").target.nunique().to_numpy()
        table.to_csv(out / "table_conformal_coverage.csv", index=False)
        fig, ax = plt.subplots(figsize=(5.8, 3.2))
        ypos = np.arange(len(table))
        ax.barh(ypos - 0.2, table.coverage, height=0.38, color=PALETTE[0], label="all molecules")
        if "coverage_official" in table:
            ax.barh(ypos + 0.2, table.coverage_official, height=0.38, color=PALETTE[1],
                    label="official cliff molecules")
        ax.axvline(0.9, color="black", lw=1.0, ls="--", label="nominal 0.90")
        ax.set_yticks(ypos); ax.set_yticklabels(table.scale, fontsize=8); ax.invert_yaxis()
        ax.set_xlim(0.6, 1.0)
        ax.set_xlabel("empirical coverage")
        ax.set_title("Conditional coverage on cliff compounds by interval scale", fontsize=9)
        ax.legend(frameon=False, fontsize=7.5, loc="lower left")
        fig.savefig(out / "fig_conformal_coverage.png")
        plt.close(fig)

    gap = load_many(f"{results}/*/*/*/dispersion_gap{suffix}.csv")
    if not gap.empty:
        table = gap.groupby("stratum", as_index=False).agg(
            n_runs=("target", "size"), n_cliff=("n_cliff", "sum"), n_noncliff=("n_noncliff", "sum"),
            rmse_cliff=("rmse_cliff", "mean"), rmse_noncliff=("rmse_noncliff", "mean"),
            gap_ratio=("gap_ratio", "mean"),
            dispersion_cliff=("mean_dispersion_cliff", "mean"),
            dispersion_noncliff=("mean_dispersion_noncliff", "mean"))
        table.to_csv(out / "table_dispersion_stratified_gap.csv", index=False)


def per_molecule_mechanism(out: pathlib.Path, results="results_difficulty_dev", suffix="_dev") -> None:
    """How far does the model behave like a local averager?"""
    frame = load_many(f"{results}/*/*/*/per_molecule{suffix}.csv")
    if frame.empty:
        return
    rows = []
    for target, block in frame.groupby("target"):
        deviation = block.deviation_from_local_mean.abs()
        rows.append({
            "target": target, "n": len(block),
            "corr_abs_error_vs_abs_deviation": float(np.corrcoef(block.abs_error, deviation)[0, 1]),
            "mean_abs_deviation_cliff": float(deviation[block.cliff_official].mean()),
            "mean_abs_deviation_noncliff": float(deviation[~block.cliff_official].mean()),
            "mean_abs_error_cliff": float(block.abs_error[block.cliff_official].mean()),
            "mean_abs_error_noncliff": float(block.abs_error[~block.cliff_official].mean()),
            "rmse_of_prediction_vs_local_mean": float(np.sqrt((block.prediction_minus_local_mean ** 2).mean())),
            "label_sd": float(block.y.std()),
        })
    table = pd.DataFrame(rows)
    table.to_csv(out / "table_local_averaging.csv", index=False)
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.1))
    sample = frame.sample(min(len(frame), 20000), random_state=42)
    axes[0].scatter(sample.deviation_from_local_mean.abs(), sample.abs_error, s=2, alpha=0.12,
                    color=PALETTE[0], rasterized=True)
    axes[0].set_xlabel("|true label − local mean of training neighbours|")
    axes[0].set_ylabel("|prediction error|")
    axes[0].set_title("Error tracks deviation from the neighbourhood", fontsize=9)
    axes[1].bar(["cliff", "non-cliff"],
                [table.mean_abs_deviation_cliff.mean(), table.mean_abs_deviation_noncliff.mean()],
                color=[PALETTE[1], PALETTE[0]])
    axes[1].set_ylabel("mean |label − local mean| (log units)")
    axes[1].set_title("The cliff rule selects deviating molecules", fontsize=9)
    fig.savefig(out / "fig_local_averaging.png")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("report"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    representation_floors(args.out)
    selection_effect(args.out)
    similarity_mismatch(args.out)
    for results, name in (("results_dev", "fingerprint_methods_validation"),
                          ("results", "fingerprint_methods_test"),
                          ("results_baselines_dev", "representations_validation"),
                          ("results_baselines", "representations_test"),
                          ("results_graph_dev", "graph_models_validation"),
                          ("results_graph", "graph_models_test")):
        if pathlib.Path(results).is_dir():
            method_comparison(args.out, results, name)
    difficulty(args.out)
    per_molecule_mechanism(args.out)

    produced = sorted(p.name for p in args.out.iterdir())
    (args.out / "MANIFEST.json").write_text(json.dumps({"files": produced}, indent=2))
    print(f"wrote {len(produced)} artefacts to {args.out}/")
    for item in produced:
        print("  ", item)


if __name__ == "__main__":
    main()
