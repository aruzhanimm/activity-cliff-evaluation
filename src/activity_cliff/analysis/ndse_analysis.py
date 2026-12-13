"""Neighbourhood dispersion versus the cliff label, at matched and at prospective subset size.

Three arms, kept apart on purpose.

matched_observed
    For each cell the hard subset by h is given exactly as many molecules as that cell's
    cliff subset holds. This is the fair-comparison arm: it answers which axis separates
    error better when the contrast shape is held fixed. The statistic h never sees the
    evaluated label, but **the subset size is read off the observed cliff fraction**, so
    this arm is a measurement device, not a deployable workflow.

prospective_published
    The hard fraction is the mean of the published ``cliff_mol`` column over that target's
    non-test molecules. **This arm is not free of test information**, and an earlier version
    of this file wrongly described it as such. The upstream rule labels a molecule a cliff
    compound when *any* partner in the whole dataset forms a cliff pair with it, and the
    partner may be a test molecule, so a non-test molecule's published label can be switched
    on by a test activity. Measured over the 180 frozen cells, 2.97% of non-test molecules
    carry a label that only a test partner supports, and the fraction is inflated by 0.0296
    on average (`audit_cliff_label_leakage.py`). The arm is retained for comparability and
    flagged ``indirect``.

prospective_restricted
    The same quantity with the cliff labels recomputed inside the non-test subset alone, so
    no test activity can reach the group size by any route. This is the deployable arm, and
    the one to quote. Fractions come from
    ``audit/final_independent/nontest_cliff_fraction.csv``.

Reporting any of these as if it were another would overstate the result, so all three are
written and the distinction is carried into every table this produces. Sizings fixed a
priori, which depend on no label at all, are in `audit_ndse_signals.py`.
"""
import argparse
import pathlib

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

from activity_cliff.cluster_statistics import build_clusters, cluster_bootstrap, require_cells

RDLogger.DisableLog("rdApp.*")
SIGNAL = "local_dispersion_16"
_CANONICAL: dict[str, pd.Series] = {}


def ratio(error: np.ndarray, hard: np.ndarray) -> float:
    """RMSE over the hard subset divided by RMSE over its complement."""
    if hard.all() or not hard.any():
        return np.nan
    return float(np.sqrt((error[hard] ** 2).mean()) / np.sqrt((error[~hard] ** 2).mean()))


def top_fraction(score: np.ndarray, fraction: float) -> np.ndarray:
    """Boolean mask of the highest-scoring ceil(fraction * n) molecules, ties broken by order."""
    n = len(score)
    k = int(np.ceil(fraction * n))
    k = min(max(k, 1), n - 1) if n > 1 else n
    mask = np.zeros(n, dtype=bool)
    mask[np.argsort(-score, kind="stable")[:k]] = True
    return mask


def canonical_series(data_dir: pathlib.Path, target: str) -> pd.Series:
    """Canonical isomeric SMILES of a benchmark file, in its own row order, cached per target.

    Stereochemistry is retained (``isomericSmiles=True``), which is what ``common.load_target``
    uses, so two stereoisomers never collapse onto one key, and that function rejects a target
    whose canonical structures are not unique. The column is therefore a key.
    """
    if target not in _CANONICAL:
        smiles = pd.read_csv(data_dir / f"{target}.csv").smiles
        mols = [Chem.MolFromSmiles(s) for s in smiles]
        assert all(m is not None for m in mols), f"{target}: unparsable SMILES"
        series = pd.Series([Chem.MolToSmiles(m, isomericSmiles=True) for m in mols])
        assert series.is_unique, f"{target}: canonical structures are not unique"
        _CANONICAL[target] = series
    return _CANONICAL[target]


def non_test_cliff_fraction(data_dir: pathlib.Path, split_path: pathlib.Path,
                            target: str) -> float:
    """Published cliff fraction among the molecules this cell does not hold out.

    The benchmark CSV and the cell's ``split.csv`` are aligned by row position, and the
    alignment is **verified by identity**: every canonical structure must match element for
    element, not merely the table length and the official ``split`` column. A length check
    plus an equal split column would not establish the correspondence, and 1 804 of the
    48 714 raw SMILES strings differ from their canonical form, so the weaker check had real
    room to pass over a permutation.

    The value this returns depends indirectly on test activities; see the module docstring,
    and prefer ``restricted_fractions`` for anything described as prospective.
    """
    canonical = canonical_series(data_dir, target)
    frame = pd.read_csv(data_dir / f"{target}.csv")
    split = pd.read_csv(split_path)
    assert len(frame) == len(split), f"{target}: split and data differ in length"
    assert (frame.split.values == split.split.values).all(), f"{target}: split column differs"
    assert (split.canonical.values == canonical.values).all(), \
        f"{target}: split.csv is not in benchmark row order (identity check failed)"
    kept = frame.cliff_mol.to_numpy()[(split.role != "test").to_numpy()]
    return float(kept.mean())


def restricted_fractions(path: pathlib.Path) -> dict:
    """Leakage-free non-test cliff fractions keyed by (target, protocol, seed).

    Produced by ``audit_cliff_label_leakage.py``, which rebuilds the upstream three-channel
    pair rule, verifies it reproduces the published labels, and then evaluates it with the
    test partition removed from both sides of every pair.
    """
    table = pd.read_csv(path)
    return {(r.target, r.protocol, int(r.seed)): float(r.frac_restricted)
            for r in table.itertuples()}


def per_cell(difficulty_root: pathlib.Path, fingerprint_root: pathlib.Path,
             data_dir: pathlib.Path, restricted: dict) -> pd.DataFrame:
    files = require_cells(str(difficulty_root / "*/*/*/per_molecule.csv"), 180,
                          "difficulty per-molecule frozen cells")
    rows = []
    for path in files:
        frame = pd.read_csv(path)
        target, protocol, seed = frame.target.iloc[0], frame.protocol.iloc[0], int(frame.seed.iloc[0])
        error = frame.abs_error.to_numpy()
        score = frame[SIGNAL].to_numpy()
        cliff = frame.cliff_official.to_numpy().astype(bool)
        observed = float(cliff.mean())
        split = fingerprint_root / target / protocol / str(seed) / "split.csv"
        published = non_test_cliff_fraction(data_dir, split, target)
        clean = restricted[(target, protocol, seed)]
        rows.append({
            "target": target, "protocol": protocol, "seed": seed, "n_test": len(frame),
            "cliff_fraction_observed": observed,
            "cliff_fraction_prospective_published": published,
            "cliff_fraction_prospective_restricted": clean,
            "ratio_cliff": ratio(error, cliff),
            "ratio_h_matched": ratio(error, top_fraction(score, observed)),
            "ratio_h_prospective_published": ratio(error, top_fraction(score, published)),
            "ratio_h_prospective_restricted": ratio(error, top_fraction(score, clean)),
            "overlap_matched": float(cliff[top_fraction(score, observed)].mean()),
            "overlap_prospective_published": float(cliff[top_fraction(score, published)].mean()),
            "overlap_prospective_restricted": float(cliff[top_fraction(score, clean)].mean()),
        })
    return pd.DataFrame(rows)


def summarise(cells: pd.DataFrame, clusters: dict) -> pd.DataFrame:
    """Average seeds within a target, then bootstrap over shared-molecule clusters."""
    rows = []
    for protocol, block in cells.groupby("protocol"):
        per_target = block.groupby("target", as_index=False).mean(numeric_only=True)
        indexed = per_target.set_index("target")
        series = pd.Series(indexed.index.map(clusters), index=indexed.index)
        quantities = {
            "cliff": indexed.ratio_cliff,
            "h_matched": indexed.ratio_h_matched,
            "h_prospective_published": indexed.ratio_h_prospective_published,
            "h_prospective_restricted": indexed.ratio_h_prospective_restricted,
            "paired_matched_minus_cliff": indexed.ratio_h_matched - indexed.ratio_cliff,
            "paired_prospective_published_minus_cliff":
                indexed.ratio_h_prospective_published - indexed.ratio_cliff,
            "paired_prospective_restricted_minus_cliff":
                indexed.ratio_h_prospective_restricted - indexed.ratio_cliff,
            "overlap_matched": indexed.overlap_matched,
            "overlap_prospective_published": indexed.overlap_prospective_published,
            "overlap_prospective_restricted": indexed.overlap_prospective_restricted,
            "cliff_fraction_observed": indexed.cliff_fraction_observed,
            "cliff_fraction_prospective_published": indexed.cliff_fraction_prospective_published,
            "cliff_fraction_prospective_restricted": indexed.cliff_fraction_prospective_restricted,
        }
        # How a quantity's group size depends on the test activities: "direct" when the size
        # is the observed cliff fraction, "indirect" when it is the published non-test
        # fraction, whose labels can be switched on by a test partner, "none" when the labels
        # were recomputed inside the non-test subset.
        leakage = {"direct": {"cliff", "h_matched", "paired_matched_minus_cliff",
                              "overlap_matched", "cliff_fraction_observed"},
                   "indirect": {"h_prospective_published",
                                "paired_prospective_published_minus_cliff",
                                "overlap_prospective_published",
                                "cliff_fraction_prospective_published"}}
        for name, values in quantities.items():
            stats = cluster_bootstrap(values, series)
            kind = next((k for k, members in leakage.items() if name in members), "none")
            rows.append({"protocol": protocol, "quantity": name,
                         "sizing_depends_on_test_labels": kind,
                         "uses_test_labels_for_sizing": kind != "none",
                         **stats})
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", type=pathlib.Path, required=True,
                        help="results_frozen_* directory holding difficulty/ and fingerprint/")
    parser.add_argument("--data", type=pathlib.Path, required=True)
    parser.add_argument("--overlap", type=pathlib.Path,
                        default=pathlib.Path("audit/cross_target_overlap.csv"))
    parser.add_argument("--restricted", type=pathlib.Path,
                        default=pathlib.Path("audit/final_independent/nontest_cliff_fraction.csv"),
                        help="leakage-free non-test cliff fractions from audit_cliff_label_leakage.py")
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("report"))
    args = parser.parse_args()

    cells = per_cell(args.frozen / "difficulty", args.frozen / "fingerprint", args.data,
                     restricted_fractions(args.restricted))
    args.out.mkdir(parents=True, exist_ok=True)
    cells.to_csv(args.out / "table_ndse_per_cell.csv", index=False)

    clusters = build_clusters(args.overlap, sorted(cells.target.unique()))
    summary = summarise(cells, clusters)
    summary.to_csv(args.out / "table_ndse_matched.csv", index=False)

    for protocol in sorted(cells.protocol.unique()):
        block = summary[summary.protocol == protocol].set_index("quantity")
        print(f"\n--- {protocol} ({cells[cells.protocol == protocol].target.nunique()} targets, "
              f"{len(cells[cells.protocol == protocol])} cells) ---")
        for name in ("cliff", "h_matched", "h_prospective_published",
                     "h_prospective_restricted", "paired_matched_minus_cliff",
                     "paired_prospective_published_minus_cliff",
                     "paired_prospective_restricted_minus_cliff",
                     "overlap_matched", "overlap_prospective_restricted"):
            row = block.loc[name]
            flag = {"direct": "  [size from test labels]",
                    "indirect": "  [size indirectly from test labels]",
                    "none": "  [label-free sizing]"}[row.sizing_depends_on_test_labels]
            print(f"  {name:44s} {row['mean']:+.4f} "
                  f"[{row['cluster_ci_low']:+.4f}, {row['cluster_ci_high']:+.4f}]{flag}")


if __name__ == "__main__":
    main()
