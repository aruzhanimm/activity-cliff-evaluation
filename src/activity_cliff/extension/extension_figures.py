"""Figures for the extension study, drawn from stored tables and the benchmark structures.

Every panel reads a CSV an analysis script already wrote, or the benchmark files themselves;
no model is fitted here and no number is recomputed. Sizes follow IEEE two-column practice --
a single-column panel is 3.5 in wide, a double-column one 7.16 in -- rendered at 600 dpi with
8 pt type, saved as both PDF with embedded Type-42 fonts and PNG.

  fig_cliff_pair          a real activity-cliff pair from the benchmark: two structures with
                          the differing substructure highlighted, both measured potencies,
                          the three similarity channels and the target identifier
  fig_dataset_overview    potency distributions, panel sizes, cliff prevalence and a
                          chemical-space projection, for both panels side by side
  fig_methodology         what is computed from what, and which partition each step may read
  fig_selection_effect    the closed-form account against the measured per-target ratio, and
                          the replicate test against its semi-synthetic reference
  fig_signal_comparison   label-free difficulty signals against the cliff subset, with
                          cluster-robust intervals, on both panels
  fig_independent         the primary endpoint by stratum and sizing rule
  fig_screening           hits against assay budget, enrichment, and what the uncertainty
                          penalty costs in novel chemotypes

A figure whose inputs are absent is skipped with a message rather than drawn from partial data.

Run:
  python -m activity_cliff.extension.extension_figures \
      --tables results/extension --data data --mtac $MTAC_PANEL \
      --out figures
"""
from __future__ import annotations

import argparse
import json
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.ticker
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Draw, rdFingerprintGenerator, rdFMCS
from rdkit.Chem.Draw import rdMolDraw2D

CODE_ROOT = pathlib.Path(__file__).resolve().parents[4]

RDLogger.DisableLog("rdApp.*")

plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8.5,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.alpha": 0.25, "grid.linewidth": 0.5,
    "lines.linewidth": 1.0, "savefig.bbox": "tight", "savefig.dpi": 600,
    "figure.dpi": 150, "pdf.fonttype": 42, "ps.fonttype": 42,
})
SINGLE, DOUBLE = 3.5, 7.16
BLUE, RED, GREEN, PURPLE, GREY = "#3b6ea5", "#c1554a", "#4f8a5b", "#8a6fa8", "#6e6e6e"

FP_CLIFF = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024, includeChirality=False)

PRETTY_SIGNAL = {
    "forest_variance": "ensemble variance (RF)",
    "local_dispersion": "neighbourhood dispersion",
    "local_dispersion_16": "neighbourhood dispersion, k=16",
    "local_dispersion_5": "neighbourhood dispersion, k=5",
    "local_dispersion_50": "neighbourhood dispersion, k=50",
    "local_abs_residual": "neighbourhood |residual|",
    "local_abs_residual_16": "neighbourhood |residual|, k=16",
    "nn_dissimilarity": "1 - nearest-neighbour similarity",
    "nn_similarity": "nearest-neighbour similarity",
    "learned": "learned combination",
    "predicted_abs_error": "learned error model",
    "abs_deviation_from_local_mean": "|y - local mean| (oracle)",
    "local_abs_residual_5": "neighbourhood |residual|, k=5",
    "local_abs_residual_50": "neighbourhood |residual|, k=50",
    "local_range_16": "neighbourhood range, k=16",
    "local_cliff_density_5": "local cliff density, k=5",
    "local_cliff_density_16": "local cliff density, k=16",
    "mean_similarity_5": "mean similarity, k=5",
    "mean_similarity_16": "mean similarity, k=16",
    "mean_similarity_50": "mean similarity, k=50",
    "abs_prediction_minus_local_mean": "|prediction - local mean|",
}
PRETTY_SIZING = {
    "nontest_restricted": "non-test,\nlabels restricted",
    "cliff_observed": "observed cliff\nfraction",
    "nontest_published": "non-test,\npublished labels",
    "fixed_0.2000": "fixed 20%",
    "fixed_0.2500": "fixed 25%",
    "fixed_0.3333": "fixed 1/3",
    "fixed_0.5000": "fixed 50%",
}
PRETTY_STRATEGY = {
    "random": "random",
    "predicted_activity": "rank by predicted activity",
    "uncertainty_penalised": "activity - $\\kappa\\hat{\\sigma}$",
    "lower_bound": "conformal lower bound",
    "reliability_filtered": "reliability filter, then rank",
    "optimistic": "activity + $\\kappa\\hat{\\sigma}$",
}


def save(fig, out: pathlib.Path, name: str) -> None:
    out.mkdir(parents=True, exist_ok=True)
    for suffix in ("pdf", "png"):
        fig.savefig(out / f"{name}.{suffix}")
    plt.close(fig)
    print(f"  wrote {name}.pdf and .png", flush=True)


def tanimoto(a, b) -> float:
    x = FP_CLIFF.GetFingerprintAsNumPy(a).astype(float)
    y = FP_CLIFF.GetFingerprintAsNumPy(b).astype(float)
    inter = float(x @ y)
    union = float(x.sum() + y.sum() - inter)
    return inter / union if union else 0.0


# --------------------------------------------------------------------------- #
# 1. a real activity-cliff pair
# --------------------------------------------------------------------------- #
def fig_cliff_pair(data_dir: pathlib.Path, out: pathlib.Path, target: str,
                   min_gap: float = 2.0) -> None:
    """The pair is chosen by a rule fixed here, not by appearance.

    Among test-partition pairs of the named target that satisfy the benchmark's own cliff
    rule -- similarity of at least 0.90 in **any** of ECFP4 Tanimoto, Tanimoto of the generic
    graph framework, or length-normalised Levenshtein similarity of the SMILES, together with
    more than a tenfold potency difference -- take the one with the highest ECFP4 Tanimoto;
    break ties by the larger potency difference. All three channels are printed, because only
    2.4 % of the benchmark's cliff pairs reach 0.90 in the fingerprint a model actually
    consumes, and a figure that showed only the fingerprint value would misrepresent what the
    rule means.
    """
    path = data_dir / f"{target}.csv"
    if not path.exists():
        print(f"  skipping fig_cliff_pair: {path} not found")
        return
    frame = pd.read_csv(path)
    frame = frame[frame.split.astype(str).str.lower() == "test"].reset_index(drop=True)
    mols = [Chem.MolFromSmiles(s) for s in frame.smiles]
    potency = 9.0 - np.log10(pd.to_numeric(frame["exp_mean [nM]"]).to_numpy())
    cliff = pd.to_numeric(frame.cliff_mol).to_numpy().astype(bool)
    index = np.flatnonzero(cliff)

    from rapidfuzz.distance import Levenshtein
    from rdkit.Chem.Scaffolds.MurckoScaffold import MakeScaffoldGeneric

    def framework_similarity(a, b) -> float:
        try:
            return tanimoto(MakeScaffoldGeneric(a), MakeScaffoldGeneric(b))
        except Exception:
            return 0.0

    def sequence_similarity(a: str, b: str) -> float:
        return 1.0 - Levenshtein.distance(a, b) / max(len(a), len(b), 1)

    smiles = list(frame.smiles)
    best = None
    for a in range(len(index)):
        for b in range(a + 1, len(index)):
            i, j = index[a], index[b]
            gap = abs(potency[i] - potency[j])
            if gap < min_gap:
                continue
            channels = (tanimoto(mols[i], mols[j]),
                        framework_similarity(mols[i], mols[j]),
                        sequence_similarity(smiles[i], smiles[j]))
            if max(channels) < 0.9:
                continue
            key = (channels[0], gap)
            if best is None or key > best[0]:
                best = (key, i, j, channels)
    if best is None:
        print(f"  skipping fig_cliff_pair: no cliff pair satisfies the benchmark rule in "
              f"the {target} test set")
        return
    (sim, gap), i, j, channels = best
    hi, lo = (i, j) if potency[i] > potency[j] else (j, i)

    mcs = rdFMCS.FindMCS([mols[hi], mols[lo]], timeout=30,
                         atomCompare=rdFMCS.AtomCompare.CompareElements,
                         bondCompare=rdFMCS.BondCompare.CompareOrder,
                         ringMatchesRingOnly=True)
    common = Chem.MolFromSmarts(mcs.smartsString) if mcs.smartsString else None

    panels = []
    for position in (hi, lo):
        mol = Chem.Mol(mols[position])
        Chem.rdDepictor.Compute2DCoords(mol)
        shared = set(mol.GetSubstructMatch(common)) if common is not None else set()
        differing = [a.GetIdx() for a in mol.GetAtoms() if a.GetIdx() not in shared]
        bonds = [b.GetIdx() for b in mol.GetBonds()
                 if b.GetBeginAtomIdx() in differing or b.GetEndAtomIdx() in differing]
        drawer = rdMolDraw2D.MolDraw2DCairo(620, 420)
        options = drawer.drawOptions()
        options.addStereoAnnotation = True
        options.bondLineWidth = 2
        rdMolDraw2D.PrepareAndDrawMolecule(
            drawer, mol, highlightAtoms=differing, highlightBonds=bonds,
            highlightAtomColors={a: (0.86, 0.33, 0.29) for a in differing},
            highlightBondColors={b: (0.86, 0.33, 0.29) for b in bonds})
        drawer.FinishDrawing()
        import io
        panels.append(plt.imread(io.BytesIO(drawer.GetDrawingText()), format="png"))

    fig, axes = plt.subplots(1, 2, figsize=(SINGLE, SINGLE * 0.44))
    labels = [f"p$K_i$ = {potency[hi]:.2f}", f"p$K_i$ = {potency[lo]:.2f}"]
    for ax, image, label in zip(axes, panels, labels):
        ax.imshow(image)
        ax.set_axis_off()
        ax.set_title(label, fontsize=8, pad=2)
    endpoint = "p$K_i$" if target.endswith("_Ki") else "p$EC_{50}$"
    fig.suptitle(f"{target.replace('_', ' ')}:  $\\Delta${endpoint} = {gap:.2f} "
                 f"({10 ** gap:.0f}-fold)", fontsize=8, y=1.04)
    fig.subplots_adjust(top=0.84, bottom=0.02, wspace=0.02)
    fig.text(0.5, -0.05,
             f"similarity: ECFP4 {channels[0]:.2f}, generic framework {channels[1]:.2f}, "
             f"SMILES {channels[2]:.2f}  (the rule needs 0.90 in any one)",
             ha="center", fontsize=6.3, color=GREY)
    fig.text(0.5, -0.16, "red: atoms outside the maximum common substructure",
             ha="center", fontsize=6.3, color=GREY)
    save(fig, out, "fig_cliff_pair")

    (out / "fig_cliff_pair_provenance.json").write_text(json.dumps({
        "target": target,
        "selection_rule": f"test-partition pair satisfying the benchmark cliff rule with a "
                          f"potency difference of at least {min_gap} log units, taking the "
                          f"highest ECFP4 Tanimoto; ties broken by the larger difference",
        "min_gap_log_units": min_gap,
        "smiles_more_potent": frame.smiles.iloc[hi],
        "smiles_less_potent": frame.smiles.iloc[lo],
        "potency_more_potent": float(potency[hi]),
        "potency_less_potent": float(potency[lo]),
        "potency_difference_log_units": float(gap),
        "ecfp4_tanimoto_1024_nochirality": float(channels[0]),
        "generic_framework_tanimoto": float(channels[1]),
        "smiles_levenshtein_similarity": float(channels[2]),
        "mcs_smarts": mcs.smartsString,
        "mcs_num_atoms": int(mcs.numAtoms), "mcs_num_bonds": int(mcs.numBonds),
    }, indent=2))


# --------------------------------------------------------------------------- #
# 2. dataset overview
# --------------------------------------------------------------------------- #
def fig_dataset_overview(data_dir: pathlib.Path, mtac_dir: pathlib.Path,
                         tables: pathlib.Path, out: pathlib.Path) -> None:
    def panel_summary(folder: pathlib.Path, pattern: str):
        rows, potencies = [], []
        for path in sorted(p for p in folder.glob(pattern) if not p.name.startswith(".")):
            d = pd.read_csv(path)
            pot = 9.0 - np.log10(pd.to_numeric(d["exp_mean [nM]"]).to_numpy())
            rows.append({"target": path.stem, "n": len(d),
                         "cliff_fraction": float(pd.to_numeric(d.cliff_mol).mean()),
                         "median_potency": float(np.median(pot))})
            potencies.append(pot)
        return pd.DataFrame(rows), np.concatenate(potencies) if potencies else np.array([])

    bench, bench_pot = panel_summary(data_dir, "CHEMBL*.csv")
    mtac, mtac_pot = panel_summary(mtac_dir, "*.csv")
    if bench.empty or mtac.empty:
        print("  skipping fig_dataset_overview: a panel is missing")
        return

    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 2.0))
    ax = axes[0]
    bins = np.linspace(3, 12, 40)
    ax.hist(bench_pot, bins=bins, histtype="step", color=BLUE, label="MoleculeACE", density=True)
    ax.hist(mtac_pot, bins=bins, histtype="step", color=RED, label="MTAC panel", density=True)
    ax.set_xlabel("potency (p$K_i$ / p$EC_{50}$)")
    ax.set_ylabel("density")
    ax.legend(frameon=False, loc="upper left")
    ax.set_title("activity distribution")

    ax = axes[1]
    ax.scatter(bench.n, bench.cliff_fraction, s=11, color=BLUE, label="MoleculeACE",
               edgecolor="none", alpha=0.85)
    ax.scatter(mtac.n, mtac.cliff_fraction, s=11, color=RED, marker="^", label="MTAC panel",
               edgecolor="none", alpha=0.85)
    ax.set_xscale("log")
    ax.set_xlabel("compounds per target")
    ax.set_ylabel("cliff fraction")
    ax.set_title("size against cliff prevalence")
    ax.legend(frameon=False, loc="upper left", fontsize=6.4)

    # chemical space: PCA of folded fingerprints, both panels in one projection
    ax = axes[2]
    overlap = tables / "mtac_overlap_molecules.csv"
    try:
        from sklearn.decomposition import PCA
        rng = np.random.default_rng(42)

        def sample_bits(folder, pattern, per_target=120):
            bits = []
            for path in sorted(p for p in folder.glob(pattern) if not p.name.startswith(".")):
                d = pd.read_csv(path)
                take = rng.choice(len(d), size=min(per_target, len(d)), replace=False)
                for s in d.smiles.to_numpy()[take]:
                    m = Chem.MolFromSmiles(s)
                    if m is not None:
                        bits.append(FP_CLIFF.GetFingerprintAsNumPy(m))
            return np.asarray(bits, dtype=np.float32)

        a = sample_bits(data_dir, "CHEMBL*.csv")
        b = sample_bits(mtac_dir, "*.csv")
        both = np.vstack([a, b])
        coords = PCA(n_components=2, random_state=42).fit_transform(both)
        ax.scatter(coords[:len(a), 0], coords[:len(a), 1], s=2, color=BLUE, alpha=0.35,
                   edgecolor="none", label="MoleculeACE", rasterized=True)
        ax.scatter(coords[len(a):, 0], coords[len(a):, 1], s=2, color=RED, alpha=0.35,
                   edgecolor="none", label="MTAC panel", rasterized=True)
        ax.set_xlabel("PC 1")
        ax.set_ylabel("PC 2")
        ax.set_title(f"chemical space ({len(both)} sampled)")
        ax.legend(frameon=False, markerscale=4, loc="upper right")
    except Exception as exc:  # the projection is illustrative, never load-bearing
        ax.set_axis_off()
        ax.text(0.5, 0.5, f"projection unavailable\n{type(exc).__name__}", ha="center",
                va="center", fontsize=7, color=GREY)
    if overlap.exists():
        share = pd.read_csv(overlap).share_overlap_parent
        fig.text(0.5, -0.16,
                 f"MTAC structural overlap with MoleculeACE: median {share.median():.1%}, "
                 f"range {share.min():.1%} to {share.max():.1%}",
                 ha="center", fontsize=6.5, color=GREY)
    fig.tight_layout(w_pad=1.5)
    save(fig, out, "fig_dataset_overview")


# --------------------------------------------------------------------------- #
# 3. methodology
# --------------------------------------------------------------------------- #
def fig_methodology(out: pathlib.Path) -> None:
    fig, ax = plt.subplots(figsize=(DOUBLE, 2.6))
    ax.set_axis_off()
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 54)

    def box(x, y, w, h, text, colour, fontsize=6.8):
        ax.add_patch(mpatches.FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=1.1", linewidth=0.8,
            edgecolor=colour, facecolor="white"))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
                fontsize=fontsize, color="black", linespacing=1.25)

    def arrow(x1, y1, x2, y2):
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                    arrowprops=dict(arrowstyle="-|>", linewidth=0.8, color=GREY,
                                    shrinkA=1.5, shrinkB=1.5))

    box(1, 36, 20, 13, "MoleculeACE\n30 targets, 48 714\n+ MTAC panel\n33 targets, 43 800", BLUE)
    box(26, 38, 17, 9, "ECFP4\n2048 bits,\nchirality", GREY)
    box(26, 25, 17, 9, "molecular\ngraph\n(GINE, MPNN)", GREY)
    box(48, 31, 18, 16, "fit 70%\nvalidation 15%\ncalibration 15%\n test (held out)", PURPLE)
    box(71, 38, 27, 9, "predictions: kernel SVR,\nrandom forest, graph models", GREEN)
    box(71, 25, 27, 10, "five label-free signals\n-> isotonic map ->\n$\\hat{\\sigma}$ in p$K_i$ units", GREEN)
    box(71, 11, 27, 10, "six budgeted selection\nrules, Precision@K,\nenrichment, regret", RED)
    box(26, 11, 36, 9, "cliff-label audit, replicate measurements,\nselection-effect arms A / B", RED)

    arrow(21, 43, 26, 43)
    arrow(21, 40, 26, 31)
    arrow(43, 43, 48, 41)
    arrow(43, 30, 48, 36)
    arrow(66, 41, 71, 42)
    arrow(66, 36, 71, 31)
    arrow(84, 25, 84, 21)
    arrow(48, 31, 44, 20)

    ax.text(50, 51.5, "validation fixes every hyperparameter, $\\kappa$ and $\\rho$;  "
                      "calibration fixes the conformal quantile;  test is read once",
            ha="center", fontsize=6.8, color=GREY)
    save(fig, out, "fig_methodology")


# --------------------------------------------------------------------------- #
# 7. screening
# --------------------------------------------------------------------------- #
BUDGET_GRID = (0.01, 0.02, 0.05, 0.10, 0.20, 0.50)


def _budget_curves(per_target: pd.DataFrame, metric: str) -> pd.DataFrame:
    """Average a metric over targets at the declared budget fractions.

    The stored budgets mix fractions of the pool with absolute counts, and pools differ in
    size, so grouping by the absolute k mixes a 1 % budget on one target with a 10 % budget
    on another. Each target's curve is therefore interpolated onto the declared fraction
    grid first, and only then averaged.
    """
    rows = []
    keys = ["protocol", "active_definition", "signal", "strategy"]
    for key, block in per_target.groupby(keys + ["target"]):
        block = block.sort_values("fraction")
        if len(block) < 2:
            continue
        values = np.interp(BUDGET_GRID, block.fraction.to_numpy(), block[metric].to_numpy(),
                           left=np.nan, right=np.nan)
        for fraction, value in zip(BUDGET_GRID, values):
            rows.append({**dict(zip(keys + ["target"], key)), "fraction": fraction,
                         metric: value})
    frame = pd.DataFrame(rows)
    return frame.groupby(keys + ["fraction"])[metric].mean().reset_index()


def fig_screening(tables: pathlib.Path, out: pathlib.Path, tag: str = "moleculeace",
                  signal: str = "forest_variance",
                  definition: str = "fixed_pki8") -> None:
    """Panels for Stage 4.

    `definition` defaults to the **pre-registered** active criterion, pKi >= 8.0. The
    train-quantile criterion is secondary; an earlier version of this figure defaulted to it.
    The third panel plots the novel-scaffold harm endpoint, which exists on the official
    protocol only -- on a scaffold-disjoint split every test scaffold is novel by construction,
    so the baseline is exactly 1.0 and every difference is exactly 0.
    """
    budget_path = tables / f"screening_by_budget_{tag}.csv"
    endpoint_path = tables / f"screening_endpoints_{tag}.csv"
    curve_path = tables / f"screening_curve_targets_{tag}.csv"
    if not (budget_path.exists() and endpoint_path.exists()):
        print(f"  skipping fig_screening: {budget_path.name} or {endpoint_path.name} missing")
        return
    endpoints = pd.read_csv(endpoint_path)
    if not curve_path.exists():
        print(f"  skipping the budget panels: {curve_path.name} missing "
              f"(re-run screening_readout.py)")
        per_fraction = pd.DataFrame()
    else:
        per_target = pd.read_csv(curve_path)
        per_target = per_target[(per_target.protocol == "official")
                                & (per_target.active_definition == definition)
                                & (per_target.signal == signal)]
        per_fraction = pd.concat([
            _budget_curves(per_target, "recall").set_index(
                ["protocol", "active_definition", "signal", "strategy", "fraction"]),
            _budget_curves(per_target, "precision").set_index(
                ["protocol", "active_definition", "signal", "strategy", "fraction"]),
            _budget_curves(per_target, "enrichment").set_index(
                ["protocol", "active_definition", "signal", "strategy", "fraction"]),
        ], axis=1).reset_index()

    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 2.3))
    colours = {"random": GREY, "predicted_activity": "black",
               "uncertainty_penalised": BLUE, "lower_bound": RED,
               "reliability_filtered": PURPLE, "optimistic": GREEN}
    styles = {"random": ":", "predicted_activity": "-", "uncertainty_penalised": "--",
              "lower_bound": "-.", "reliability_filtered": (0, (3, 1, 1, 1)),
              "optimistic": (0, (5, 1))}
    order = ["predicted_activity", "optimistic", "uncertainty_penalised",
             "reliability_filtered", "lower_bound", "random"]

    for ax, metric, label, title in (
            (axes[0], "recall", "actives found (share of all actives)", "discovery against budget"),
            (axes[1], "precision", "Precision@K",
             "hit rate against budget (pK$_i \\geq$ 8)")):
        for strategy in order:
            block = per_fraction[per_fraction.strategy == strategy].sort_values("fraction") \
                if len(per_fraction) else pd.DataFrame()
            if block.empty:
                continue
            ax.plot(100 * block.fraction, block[metric], color=colours[strategy],
                    linestyle=styles[strategy], label=PRETTY_STRATEGY[strategy], marker="o",
                    markersize=2.2)
        ax.set_xscale("log")
        ax.set_xticks([1, 2, 5, 10, 20, 50])
        ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
        ax.set_xlabel("assay budget (% of pool)")
        ax.set_ylabel(label)
        ax.set_title(title)

    ax = axes[2]
    harm = endpoints[(endpoints.protocol == "official")
                     & (endpoints.active_definition == definition)
                     & (endpoints.metric == "novel_scaffold_share")
                     & (endpoints.strategy != "random")]
    bars = ["uncertainty_penalised", "lower_bound", "reliability_filtered", "optimistic"]
    signals = sorted(harm.signal.unique())
    width = 0.84 / max(len(signals), 1)
    for position, name in enumerate(signals):
        block = harm[harm.signal == name].set_index("strategy").reindex(bars)
        x = np.arange(len(bars)) + position * width - 0.42 + width / 2
        ax.bar(x, block.delta, width=width * 0.9, label=PRETTY_SIGNAL.get(name, name),
               color=plt.get_cmap("tab10")(position), edgecolor="none")
        ax.errorbar(x, block.delta,
                    yerr=[np.clip(block.delta - block.ci_low, 0, None),
                          np.clip(block.ci_high - block.delta, 0, None)],
                    fmt="none", ecolor="black", elinewidth=0.5, capsize=1.0)
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_xticks(np.arange(len(bars)))
    ax.set_xticklabels(["$-\\kappa\\hat{\\sigma}$", "lower\nbound", "reliability\nfilter",
                        "$+\\kappa\\hat{\\sigma}$"], fontsize=6.5)
    ax.set_ylabel("$\\Delta$ novel-scaffold share")
    ax.set_title("what the penalty costs\n(official protocol only)", fontsize=7.2)
    ax.legend(frameon=False, fontsize=5.4, ncol=1, loc="lower left", handlelength=1.1,
              borderpad=0.2, labelspacing=0.25)

    handles, labels = axes[0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, frameon=False, fontsize=6.6, ncol=3,
                   loc="lower center", bbox_to_anchor=(0.5, -0.24))
    fig.tight_layout(w_pad=1.6)
    save(fig, out, "fig_screening")




# --------------------------------------------------------------------------- #
# 4. the selection-effect analysis
# --------------------------------------------------------------------------- #
def fig_selection_effect(tables: pathlib.Path, out: pathlib.Path) -> None:
    degree = tables / "mtac_degree_null.csv"
    replicate = tables / "replicate_selection_aggregated.csv"
    control = tables / "semisynthetic_selection_summary.csv"
    if not (degree.exists() and replicate.exists() and control.exists()):
        print("  skipping fig_selection_effect: an input table is missing")
        return
    theory = pd.read_csv(degree).groupby("target").mean(numeric_only=True)
    arms = pd.read_csv(replicate)
    reference = pd.read_csv(control)

    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 2.2))

    ax = axes[0]
    # The declared primary stratum is what the endpoint is about; the shared and excluded
    # targets are shown hollow so the figure cannot be read as a 32-target agreement. The
    # account carries one fitted parameter per target (sigma, solved to match that target's
    # own cliff fraction), so the panel is a consistency check and is labelled as one.
    eligibility = pathlib.Path(tables / "mtac_eligibility.csv")
    primary_ids = set()
    if eligibility.exists():
        table = pd.read_csv(eligibility)
        primary_ids = {f"{t}_Ki" for t in table[table.stratum == "primary_new_target"].target}
    is_primary = theory.index.isin(primary_ids) if primary_ids else np.ones(len(theory), bool)
    ax.scatter(theory.ratio_observed[~is_primary], theory.ratio_predicted[~is_primary], s=14,
               facecolor="none", edgecolor=GREY, linewidth=0.7,
               label="shared / excluded strata")
    ax.scatter(theory.ratio_observed[is_primary], theory.ratio_predicted[is_primary], s=14,
               color=BLUE, edgecolor="none", label="19 primary targets")
    limits = [0.9, max(theory.ratio_observed.max(), theory.ratio_predicted.max()) * 1.03]
    ax.plot(limits, limits, color=GREY, linewidth=0.8, linestyle="--")
    ax.set_xlim(limits); ax.set_ylim(limits)
    ax.set_xlabel("observed cliff / non-cliff ratio")
    ax.set_ylabel("predicted by the closed form")
    ax.set_title("independent panel, one fitted $\\sigma$ per target")
    from scipy.stats import pearsonr, spearmanr
    block = theory[is_primary].dropna(subset=["ratio_predicted"])
    pear = pearsonr(block.ratio_predicted, block.ratio_observed)
    rho = spearmanr(block.ratio_predicted, block.ratio_observed)
    ax.text(0.04, 0.95, f"primary stratum: mean {block.ratio_predicted.mean():.3f} vs "
                        f"{block.ratio_observed.mean():.3f}\n"
                        f"Pearson {pear.statistic:.2f} (p = {pear.pvalue:.2f}), "
                        f"Spearman {rho.statistic:.2f}\n"
                        f"MoleculeACE: Pearson 0.76, Spearman 0.40",
            transform=ax.transAxes, va="top", fontsize=6.0)

    ax = axes[1]
    order = arms.sort_values("ratio_A").target
    y = np.arange(len(order))
    ax.scatter(arms.set_index("target").loc[order].ratio_A, y, s=10, color=BLUE,
               label="membership and error from the same measurement", edgecolor="none")
    ax.scatter(arms.set_index("target").loc[order].ratio_B, y, s=10, color=RED, marker="^",
               label="error from an independent repeat", edgecolor="none")
    ax.axvline(1.0, color=GREY, linewidth=0.8, linestyle="--")
    ax.set_yticks([])
    ax.set_ylabel(f"{len(order)} targets")
    ax.set_xlabel("cliff / non-cliff RMSE ratio")
    ax.set_title("the replicate test")
    ax.legend(frameon=False, fontsize=5.6, loc="lower right")

    ax = axes[2]
    real = (arms.ratio_A.mean() - arms.ratio_B.mean()) / (arms.ratio_A.mean() - 1.0)
    bars, labels, colours = [real], ["measured"], [BLUE]
    # Short labels: the long ones collided at single-column width.
    for ties, label in (("matched", "control,\nties matched"),
                        ("none", "control,\nno ties")):
        block = reference[(reference.ties == ties)]
        bars.append(float(block.attenuation_share_of_excess.mean()))
        labels.append(label)
        colours.append(GREY if ties == "matched" else RED)
    ax.bar(np.arange(len(bars)), bars, color=colours, edgecolor="none", width=0.62)
    lo = arms.m1.mean() - 1.96 * arms.m1.std() / np.sqrt(len(arms))
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_xticks(np.arange(len(bars)))
    ax.set_xticklabels(labels, fontsize=6.0)
    ax.set_ylabel("share of the excess that\ndisappears under the swap")
    ax.set_title("how much should have gone")
    ax.set_ylim(0, 1.05)
    for position, value in enumerate(bars):
        ax.text(position, value + 0.03, f"{value:.0%}", ha="center", fontsize=6.4)
    fig.tight_layout(w_pad=1.4)
    save(fig, out, "fig_selection_effect")


# --------------------------------------------------------------------------- #
# 5. difficulty signals, both panels
# --------------------------------------------------------------------------- #
def fig_signal_comparison(tables: pathlib.Path, root: pathlib.Path, out: pathlib.Path,
                          sizing: str = "nontest_restricted") -> None:
    mtac_path = tables / "mtac_signal_comparison.csv"
    bench_path = root / "audit" / "final_independent" / "ndse_signal_comparison.csv"
    if not mtac_path.exists():
        print("  skipping fig_signal_comparison: mtac_signal_comparison.csv missing")
        return
    mtac = pd.read_csv(mtac_path)
    mtac = mtac[(mtac.stratum == "primary_new_target") & (mtac.protocol == "official")
                & (mtac.sizing == sizing)]
    bench = pd.DataFrame()
    if bench_path.exists():
        bench = pd.read_csv(bench_path)
        bench = bench[(bench.protocol == "official") & (bench.sizing == sizing)]

    order = mtac.sort_values("vs_cliff_delta").signal.tolist()
    y = np.arange(len(order))
    fig, ax = plt.subplots(figsize=(SINGLE, 0.20 * len(order) + 1.0))
    for frame, colour, marker, label, offset in (
            (bench, GREY, "s", "MoleculeACE, 30 targets", -0.17),
            (mtac, BLUE, "o", "independent panel, 19 targets", +0.17)):
        if frame.empty:
            continue
        block = frame.set_index("signal").reindex(order)
        significant = (block.vs_cliff_p_holm < 0.05).fillna(False).to_numpy()
        ax.errorbar(block.vs_cliff_delta, y + offset,
                    xerr=[np.clip(block.vs_cliff_delta - block.vs_cliff_ci_low, 0, None),
                          np.clip(block.vs_cliff_ci_high - block.vs_cliff_delta, 0, None)],
                    fmt=marker, markersize=3.2, elinewidth=0.7, capsize=1.3,
                    color=colour, markerfacecolor=np.where(significant, colour, "white")[0]
                    if False else colour, label=label, linestyle="none")
        ax.scatter(block.vs_cliff_delta[~significant], (y + offset)[~significant],
                   s=14, facecolor="white", edgecolor=colour, linewidth=0.8, zorder=3)
    ax.axvline(0, color="black", linewidth=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels([PRETTY_SIGNAL.get(s, s) for s in order], fontsize=6.2)
    ax.set_xlabel("ratio of the signal's hard subset minus the cliff ratio")
    ax.legend(frameon=False, fontsize=6.2, loc="lower right")
    ax.set_title("matched subset size, leakage-free sizing", fontsize=8)
    fig.text(0.5, -0.05, "open markers: not significant after Holm correction over the family",
             ha="center", fontsize=6, color=GREY)
    fig.tight_layout()
    save(fig, out, "fig_signal_comparison")


# --------------------------------------------------------------------------- #
# 6. independent validation
# --------------------------------------------------------------------------- #
def fig_independent(tables: pathlib.Path, out: pathlib.Path,
                    sizing: str = "nontest_restricted") -> None:
    path = tables / "mtac_sizing_sensitivity.csv"
    quartiles = tables / "mtac_quartile_summary.csv"
    if not path.exists():
        print("  skipping fig_independent: mtac_sizing_sensitivity.csv missing")
        return
    frame = pd.read_csv(path)
    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.2),
                             gridspec_kw={"width_ratios": [1.5, 1.0]})

    ax = axes[0]
    strata = [("primary_new_target", "19 new targets", BLUE),
              ("robustness_disjoint", "7 structurally disjoint", GREEN),
              ("secondary_shared_target", "6 shared targets\n(a reproduction)", GREY)]
    rules = [r for r in frame.sizing.unique()]
    rules = [r for r in ["nontest_restricted", "cliff_observed", "nontest_published",
                         "fixed_0.2000", "fixed_0.2500", "fixed_0.3333", "fixed_0.5000"]
             if r in rules]
    positions, labels = [], []
    for index, rule in enumerate(rules):
        for offset, (stratum, label, colour) in enumerate(strata):
            block = frame[(frame.sizing == rule) & (frame.stratum == stratum)
                          & (frame.protocol == "official")]
            if block.empty:
                continue
            row = block.iloc[0]
            x = index + (offset - 1) * 0.24
            ax.errorbar([x], [row["mean"]],
                        yerr=[[max(row["mean"] - row.cluster_ci_low, 0)],
                              [max(row.cluster_ci_high - row["mean"], 0)]],
                        fmt="o", markersize=3.4, color=colour, elinewidth=0.8, capsize=1.6,
                        label=label if index == 0 else None)
        positions.append(index)
        leak = frame[(frame.sizing == rule)].sizing_depends_on_test_labels.iloc[0]
        labels.append(rule.replace("fixed_", "fixed ").replace("nontest_", "non-test ")
                      + ("" if leak == "none" else f"\n({leak})"))
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_xticks(positions)
    ax.set_xticklabels(labels, fontsize=5.4, rotation=30, ha="right")
    ax.set_ylabel("label-free ratio minus cliff ratio")
    ax.set_title("primary endpoint under every sizing rule (official)")
    ax.legend(frameon=False, fontsize=6, loc="upper left")

    ax = axes[1]
    if quartiles.exists():
        q = pd.read_csv(quartiles)
        q = q[q.protocol == "official"]
        for stratum, label, colour in strata:
            block = q[q.stratum == stratum]
            if block.empty:
                continue
            values = [float(block[f"q{i+1}_rmse"].iloc[0]) for i in range(4)]
            ax.plot(np.arange(1, 5), values, marker="o", markersize=3.2, color=colour,
                    label=label.split("\n")[0])
        ax.set_xticks([1, 2, 3, 4])
        ax.set_xlabel("quartile of the label-free difficulty axis")
        ax.set_ylabel("macro RMSE (log units)")
        ax.set_title("error across difficulty quartiles")
        ax.legend(frameon=False, fontsize=6, loc="upper left")
    fig.tight_layout(w_pad=1.4)
    save(fig, out, "fig_independent")



# --------------------------------------------------------------------------- #
# 8. graph models
# --------------------------------------------------------------------------- #
def fig_graph(tables: pathlib.Path, out: pathlib.Path) -> None:
    band_path = tables / "graph_ratio_band.csv"
    ndse_path = tables / "graph_ndse_summary.csv"
    paired_path = tables / "graph_paired_cliff_rmse.csv"
    if not (band_path.exists() and ndse_path.exists() and paired_path.exists()):
        print("  skipping fig_graph: a Stage 3 table is missing")
        return
    band = pd.read_csv(band_path)
    ndse = pd.read_csv(ndse_path)
    paired = pd.read_csv(paired_path)

    fig, axes = plt.subplots(1, 3, figsize=(DOUBLE, 2.2))

    ax = axes[0]
    families = (("fingerprint", GREY, "fingerprint"), ("graph", BLUE, "GINE / MPNN"),
                ("graphcliff", RED, "GraphCliff"))
    for position, protocol in enumerate(["official", "scaffold"]):
        for offset, (family, colour, label) in enumerate(families):
            block = band[(band.family == family) & (band.protocol == protocol)]
            if block.empty:
                continue
            x = position + (offset - 1) * 0.3
            ax.scatter([x] * len(block), block.ratio_mean, s=11, color=colour,
                       edgecolor="none", label=label if position == 0 else None, zorder=3)
            ax.plot([x, x], [block.ratio_mean.min(), block.ratio_mean.max()],
                    color=colour, linewidth=1.4, alpha=0.5)
            ax.text(x, block.ratio_mean.max() + 0.012,
                    f"{block.ratio_mean.max() - block.ratio_mean.min():.3f}",
                    ha="center", fontsize=6, color=colour)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["official", "scaffold"])
    ax.set_ylabel("cliff / non-cliff ratio")
    ax.set_title("G1: the band, by model family")
    ax.margins(y=0.14)
    ax.set_xlim(-0.5, 1.5)
    ax.legend(frameon=False, fontsize=6.0, loc="upper center", ncol=3,
              columnspacing=0.8, handletextpad=0.3, bbox_to_anchor=(0.5, -0.22))
    ax.margins(y=0.10)

    ax = axes[1]
    methods = sorted(ndse.method.unique())
    tick_colours = [RED if m.startswith("GraphCliff") else "black" for m in methods]
    for position, protocol in enumerate(["official", "scaffold"]):
        block = ndse[ndse.protocol == protocol].set_index("method").reindex(methods)
        x = np.arange(len(methods)) + (position - 0.5) * 0.34
        colour = BLUE if protocol == "official" else GREEN
        ax.errorbar(x, block["mean"],
                    yerr=[np.clip(block["mean"] - block.cluster_ci_low, 0, None),
                          np.clip(block.cluster_ci_high - block["mean"], 0, None)],
                    fmt="o", markersize=3.0, color=colour, elinewidth=0.7, capsize=1.3,
                    label=protocol)
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_xticks(np.arange(len(methods)))
    ax.set_xticklabels(methods, rotation=55, ha="right", fontsize=4.8)
    for label, colour in zip(ax.get_xticklabels(), tick_colours):
        label.set_color(colour)
    ax.set_ylabel("label-free ratio\nminus cliff ratio")
    ax.set_title("G2: with graph predictions")
    ax.legend(frameon=False, fontsize=6.4, loc="upper right")

    ax = axes[2]
    for position, comparison, colour, label in ((0, "vs_kernel_SVR", RED, "vs kernel SVR"),
                                                (1, "vs_local_mean", BLUE, "vs 16-NN mean")):
        block = paired[(paired.comparison == comparison)
                       & (paired.protocol == "official")].set_index("method").reindex(methods)
        x = np.arange(len(methods)) + (position - 0.5) * 0.34
        ax.errorbar(x, block["mean"],
                    yerr=[np.clip(block["mean"] - block.cluster_ci_low, 0, None),
                          np.clip(block.cluster_ci_high - block["mean"], 0, None)],
                    fmt="o", markersize=3.0, color=colour, elinewidth=0.7, capsize=1.3,
                    label=label)
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_xticks(np.arange(len(methods)))
    ax.set_xticklabels(methods, rotation=55, ha="right", fontsize=4.8)
    for label, colour in zip(ax.get_xticklabels(), tick_colours):
        label.set_color(colour)
    ax.set_ylabel("graph cliff RMSE\nminus the baseline's")
    ax.set_title("G3: equal fitting data (official)")
    ax.legend(frameon=False, fontsize=6.4, loc="upper right")
    fig.tight_layout(w_pad=1.4)
    save(fig, out, "fig_graph")


# --------------------------------------------------------------------------- #
# 9. post-hoc: the correctly specified one-sided conformal lower bound
# --------------------------------------------------------------------------- #
SHORT_SIGNAL = {
    "forest_variance": "RF\nvariance",
    "learned": "learned\ncombination",
    "local_abs_residual": "neighbour\n|residual|",
    "local_dispersion": "neighbour\ndispersion",
    "nn_dissimilarity": "1 - NN\nsimilarity",
}


def fig_conformal_sensitivity(tables: pathlib.Path, out: pathlib.Path) -> None:
    """Two-sided interval edge against a true one-sided 90 % bound. POST HOC.

    Not a pre-registered endpoint. It exists because strategy 4 took its conformal quantile on
    absolute normalised residuals, making it a ~95 % one-sided bound under symmetry; the panels
    show what changes when the bound is specified correctly.
    """
    frames = []
    for tag, label in (("moleculeace", "MoleculeACE"), ("mtac", "independent panel")):
        path = tables / f"signed_conformal_endpoints_{tag}.csv"
        if path.exists():
            frames.append(pd.read_csv(path).assign(panel=label))
    if not frames:
        print("  skipping fig_conformal_sensitivity: no endpoint table")
        return
    frame = pd.concat(frames, ignore_index=True)
    frame = frame[frame.protocol == "official"]

    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.35))
    signals = sorted(frame.signal.unique())
    width = 0.38
    for ax, metric, title, ylabel in (
            (axes[0], "precision_at_k", "hit rate: the loss shrinks but stays",
             "$\\Delta$ Precision@K vs ranking"),
            (axes[1], "novel_scaffold_share", "novel chemistry: nothing is recovered",
             "$\\Delta$ novel-scaffold share")):
        block = frame[frame.metric == metric]
        for position, (strategy, colour, name) in enumerate((
                ("lower_bound_two_sided", RED, "two-sided edge (as used)"),
                ("lower_bound_one_sided", BLUE, "one-sided 90 % (post hoc)"))):
            for panel, marker in (("MoleculeACE", "o"), ("independent panel", "^")):
                arm = block[(block.strategy == strategy) & (block.panel == panel)] \
                    .set_index("signal").reindex(signals)
                if arm.delta.isna().all():
                    continue
                offset = (position - 0.5) * width + (0.09 if panel != "MoleculeACE" else -0.09)
                x = np.arange(len(signals)) + offset
                ax.errorbar(x, arm.delta,
                            yerr=[np.clip(arm.delta - arm.ci_low, 0, None),
                                  np.clip(arm.ci_high - arm.delta, 0, None)],
                            fmt=marker, color=colour, markersize=3.2, elinewidth=0.6,
                            capsize=1.2, linestyle="none",
                            label=f"{name}, {panel}" if metric == "precision_at_k" else None)
        ax.axhline(0, color="black", linewidth=0.8)
        ax.set_xticks(np.arange(len(signals)))
        ax.set_xticklabels([SHORT_SIGNAL.get(name, name) for name in signals], fontsize=6.0)
        ax.set_ylabel(ylabel)
        ax.set_title(title, fontsize=7.4)

    handles, labels = axes[0].get_legend_handles_labels()
    if handles:
        fig.legend(handles, labels, frameon=False, fontsize=6.2, ncol=2,
                   loc="lower center", bbox_to_anchor=(0.5, -0.20))
    fig.tight_layout(w_pad=1.8)
    save(fig, out, "fig_conformal_sensitivity")



# --------------------------------------------------------------------------- #
# 10. reviewer-motivated: potency distributions on both panels
# --------------------------------------------------------------------------- #
def fig_potency(data: pathlib.Path, mtac: pathlib.Path, tables: pathlib.Path,
                out: pathlib.Path) -> None:
    """Where the active threshold sits in each panel's potency distribution.

    Single column. The fixed pKi >= 8 criterion is a property of medicinal chemistry, not of
    these data, so the share of the pool it selects differs between panels; the figure shows by
    how much, which is what makes the two panels' absolute hit rates incomparable.
    """
    eligibility = tables / "mtac_eligibility.csv"
    if not eligibility.exists():
        print("  skipping fig_potency: mtac_eligibility.csv is missing")
        return
    table = pd.read_csv(eligibility)
    primary = sorted(table[table.stratum == "primary_new_target"].target)

    def potencies(folder, names, suffix=""):
        values = []
        for name in names:
            path = folder / f"{name}{suffix}.csv"
            if path.exists():
                frame = pd.read_csv(path)
                column = "exp_mean [nM]"
                if column in frame.columns:
                    values.append(9.0 - np.log10(frame[column].to_numpy()))
        return np.concatenate(values) if values else np.array([])

    benchmark = potencies(data, [p.stem for p in sorted(data.glob("CHEMBL*.csv"))])
    panel = potencies(mtac, primary, "_Ki")
    if not len(benchmark) or not len(panel):
        print("  skipping fig_potency: no potency values found")
        return

    fig, ax = plt.subplots(figsize=(SINGLE, 2.35))
    bins = np.linspace(2, 12, 51)
    for values, colour, label in ((benchmark, BLUE, f"MoleculeACE ({len(benchmark):,})"),
                                  (panel, RED, f"independent panel ({len(panel):,})")):
        ax.hist(values, bins=bins, density=True, histtype="step", linewidth=1.1,
                color=colour, label=label)
    ax.axvline(8.0, color="black", linewidth=0.9, linestyle="--")
    share_b = float((benchmark >= 8).mean())
    share_p = float((panel >= 8).mean())
    ax.text(8.12, ax.get_ylim()[1] * 0.70,
            f"pK$_i$ $\\geq$ 8\n{share_b:.0%} / {share_p:.0%} of records",
            fontsize=6.2, va="top")
    ax.set_xlabel("potency (9 $-$ log$_{10}$ $c$[nM])")
    ax.set_ylabel("density")
    ax.set_xlim(2, 12)
    ax.legend(frameon=False, fontsize=6.4, loc="upper left")
    fig.tight_layout()
    save(fig, out, "fig_potency")



# --------------------------------------------------------------------------- #
# 11. reviewer-motivated: budget curves, native arms, probability calibration
# --------------------------------------------------------------------------- #
def fig_budget(tables: pathlib.Path, out: pathlib.Path, tag: str = "moleculeace") -> None:
    """Cumulative actives found and hit rate against assay budget. Single column.

    The pre-registered Stage 4 arm (SVR point predictions, RF-variance signal), official
    protocol, fixed potency threshold. Per-target curves are interpolated onto a common budget
    fraction before averaging, so a 1 % budget on one target is never averaged with a 10 %
    budget on another.
    """
    path = tables / f"screening_curve_targets_{tag}.csv"
    if not path.exists():
        print(f"  skipping fig_budget: {path.name} is missing")
        return
    frame = pd.read_csv(path)
    frame = frame[(frame.protocol == "official") & (frame.active_definition == "fixed_pki8")
                  & (frame.signal == "forest_variance")]
    grid = np.array([0.01, 0.02, 0.05, 0.10, 0.20, 0.50])
    colours = {"random": GREY, "predicted_activity": "black", "uncertainty_penalised": BLUE,
               "lower_bound": RED, "reliability_filtered": PURPLE, "optimistic": GREEN}
    styles = {"random": ":", "predicted_activity": "-", "uncertainty_penalised": "--",
              "lower_bound": "-.", "reliability_filtered": (0, (3, 1, 1, 1)),
              "optimistic": (0, (5, 1))}
    order = ["predicted_activity", "optimistic", "uncertainty_penalised",
             "reliability_filtered", "lower_bound", "random"]

    fig, axes = plt.subplots(2, 1, figsize=(SINGLE, 3.6), sharex=True)
    for ax, column, label in ((axes[0], "recall", "actives found\n(share of all actives)"),
                              (axes[1], "precision", "hit rate (Precision@K)")):
        for strategy in order:
            block = frame[frame.strategy == strategy]
            if block.empty:
                continue
            curves = []
            for _, cell in block.groupby("target"):
                cell = cell.sort_values("fraction")
                curves.append(np.interp(grid, cell.fraction, cell[column]))
            mean = np.mean(curves, axis=0)
            ax.plot(100 * grid, mean, color=colours[strategy], linestyle=styles[strategy],
                    marker="o", markersize=2.2, linewidth=1.0,
                    label=PRETTY_STRATEGY.get(strategy, strategy))
        ax.set_xscale("log")
        ax.set_xticks([1, 2, 5, 10, 20, 50])
        ax.get_xaxis().set_major_formatter(matplotlib.ticker.ScalarFormatter())
        ax.set_ylabel(label, fontsize=6.8)
    axes[1].set_xlabel("assay budget (% of candidate pool)")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, fontsize=5.8, ncol=2,
               loc="lower center", bbox_to_anchor=(0.5, -0.13))
    fig.tight_layout(h_pad=0.8)
    save(fig, out, "fig_budget")


def fig_native_arms(tables: pathlib.Path, out: pathlib.Path) -> None:
    """Does the screening result depend on pairing the predictor with a foreign uncertainty?

    Reviewer-motivated. Arm A is the pre-registered pair (SVR predictions, RF-variance signal);
    arm B is native (RF predictions, variance from the same forest). Official protocol, fixed
    potency threshold, both panels pooled per strategy as separate markers.
    """
    frames = []
    for tag, label in (("moleculeace", "MoleculeACE"), ("mtac", "independent panel")):
        path = tables / f"native_screening_endpoints_{tag}.csv"
        if path.exists():
            frames.append(pd.read_csv(path).assign(panel=label))
    if not frames:
        print("  skipping fig_native_arms: no endpoint table")
        return
    frame = pd.concat(frames, ignore_index=True)
    frame = frame[(frame.protocol == "official") & (frame.active_definition == "fixed_pki8")
                  & (frame.strategy != "random")]
    order = ["uncertainty_penalised", "reliability_filtered", "optimistic",
             "lower_bound_two_sided", "lower_bound_one_sided",
             "probability_gaussian", "probability_empirical"]
    names = {"uncertainty_penalised": "$-\\kappa\\hat{\\sigma}$",
             "reliability_filtered": "reliability filter",
             "optimistic": "$+\\kappa\\hat{\\sigma}$",
             "lower_bound_two_sided": "two-sided edge",
             "lower_bound_one_sided": "one-sided 90 %",
             "probability_gaussian": "P(Y$\\geq$t) gaussian",
             "probability_empirical": "P(Y$\\geq$t) empirical"}

    fig, axes = plt.subplots(1, 2, figsize=(DOUBLE, 2.5), sharey=True)
    y = np.arange(len(order))
    for ax, metric, title in ((axes[0], "precision_at_k", "hit rate"),
                              (axes[1], "novel_scaffold_share", "unseen-scaffold share")):
        block = frame[frame.metric == metric]
        for offset, (arm, colour, marker) in enumerate((("svr", BLUE, "o"), ("rf", RED, "s"))):
            for panel, alpha in (("MoleculeACE", 1.0), ("independent panel", 0.45)):
                part = block[(block.arm == arm) & (block.panel == panel)] \
                    .set_index("strategy").reindex(order)
                shift = (offset - 0.5) * 0.34 + (0.08 if panel != "MoleculeACE" else -0.08)
                ax.errorbar(part.delta, y + shift,
                            xerr=[np.clip(part.delta - part.ci_low, 0, None),
                                  np.clip(part.ci_high - part.delta, 0, None)],
                            fmt=marker, color=colour, alpha=alpha, markersize=3.0,
                            elinewidth=0.6, capsize=1.2, linestyle="none",
                            label=f"{'SVR' if arm == 'svr' else 'RF'} point predictions, {panel}"
                                  if metric == "precision_at_k" else None)
        ax.axvline(0, color="black", linewidth=0.8)
        ax.set_yticks(y)
        ax.set_yticklabels([names[s] for s in order], fontsize=6.4)
        ax.invert_yaxis()
        ax.set_xlabel(f"$\\Delta$ {title} vs potency-only ranking", fontsize=7)
        ax.set_title(title, fontsize=7.6)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, frameon=False, fontsize=6.0, ncol=2,
               loc="lower center", bbox_to_anchor=(0.5, -0.17))
    fig.tight_layout(w_pad=1.2)
    save(fig, out, "fig_native_arms")


def fig_probability_calibration(tables: pathlib.Path, out: pathlib.Path) -> None:
    """Reliability of P(Y >= t | x) on the test partition. Single column. Reviewer-motivated."""
    frames = []
    for tag, label in (("moleculeace", "MoleculeACE"), ("mtac", "independent panel")):
        path = tables / f"native_probability_curve_{tag}.csv"
        if path.exists():
            frames.append(pd.read_csv(path).assign(panel=label))
    if not frames:
        print("  skipping fig_probability_calibration: no curve table")
        return
    frame = pd.concat(frames, ignore_index=True)
    frame = frame[(frame.protocol == "official") & (frame.active_definition == "fixed_pki8")
                  & (frame.arm == "rf")]

    fig, ax = plt.subplots(figsize=(SINGLE, 2.6))
    ax.plot([0, 1], [0, 1], color=GREY, linewidth=0.8, linestyle="--", label="perfect")
    for (estimator, panel), block in frame.groupby(["estimator", "panel"]):
        curve = block.groupby("bin").apply(
            lambda b: pd.Series({
                "p": float(np.average(b.mean_probability, weights=b.n)),
                "o": float(np.average(b.observed_frequency, weights=b.n)),
                "n": int(b.n.sum())}), include_groups=False)
        colour = BLUE if estimator == "gaussian" else RED
        style = "-" if panel == "MoleculeACE" else "--"
        ax.plot(curve.p, curve.o, color=colour, linestyle=style, marker="o", markersize=2.6,
                linewidth=1.0, label=f"{estimator}, {panel}")
    ax.set_xlabel("predicted P(Y $\\geq$ 8)")
    ax.set_ylabel("observed frequency")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.legend(frameon=False, fontsize=5.8, loc="upper left")
    fig.tight_layout()
    save(fig, out, "fig_probability_calibration")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tables", required=True, type=pathlib.Path)
    ap.add_argument("--data", required=True, type=pathlib.Path)
    ap.add_argument("--mtac", required=True, type=pathlib.Path)
    ap.add_argument("--out", required=True, type=pathlib.Path)
    ap.add_argument("--cliff-pair-target", default="CHEMBL4792_Ki")
    ap.add_argument("--cliff-pair-min-gap", type=float, default=2.0,
                    help="minimum potency difference in log units for the illustrated pair")
    ap.add_argument("--only", nargs="*")
    args = ap.parse_args()

    jobs = {
        "cliff_pair": lambda: fig_cliff_pair(args.data, args.out, args.cliff_pair_target,
                                            args.cliff_pair_min_gap),
        "dataset_overview": lambda: fig_dataset_overview(args.data, args.mtac, args.tables, args.out),
        "methodology": lambda: fig_methodology(args.out),
        "screening": lambda: fig_screening(args.tables, args.out),
        "selection_effect": lambda: fig_selection_effect(args.tables, args.out),
        "signal_comparison": lambda: fig_signal_comparison(args.tables, CODE_ROOT, args.out),
        "independent": lambda: fig_independent(args.tables, args.out),
        "graph": lambda: fig_graph(args.tables, args.out),
        "conformal_sensitivity": lambda: fig_conformal_sensitivity(args.tables, args.out),
        "potency": lambda: fig_potency(args.data, args.mtac, args.tables, args.out),
        "budget": lambda: fig_budget(args.tables, args.out),
        "native_arms": lambda: fig_native_arms(args.tables, args.out),
        "probability_calibration": lambda: fig_probability_calibration(args.tables, args.out),
    }
    for name, job in jobs.items():
        if args.only and name not in args.only:
            continue
        print(f"{name}:", flush=True)
        job()


if __name__ == "__main__":
    main()
