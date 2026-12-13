"""Identity-level verification of every molecule correspondence the frozen tables rely on.

Written for the final independent audit. The objection it answers is that equal table
length plus an equal ``split`` column does not prove that row *i* of one table is the same
molecule as row *i* of another. Three correspondences are checked here, each by the
molecule's identity rather than by its position:

1. **benchmark CSV row order against ``split.csv``.** ``ndse_analysis.non_test_cliff_frac``
   aligns ``data/<target>.csv`` to a cell's ``split.csv`` by position. The check
   re-canonicalises every SMILES in the benchmark CSV with the identical RDKit call used by
   ``common.load_target`` and compares it element by element against the ``canonical``
   column the cell stored. Because ``load_target`` refuses duplicate canonical structures,
   that column is a unique key, so element-wise equality establishes the correspondence
   outright.

2. **cross-family split agreement.** The difficulty, fingerprint and baselines families each
   call ``common.split_indices`` separately. Their test partitions are compared as *sets of
   canonical structures*, so any divergence in split construction is caught regardless of
   row order.

3. **per-molecule tables against the split they claim.** ``per_molecule.csv`` and
   ``predictions.csv`` are compared, per method and interval, against the ``role == 'test'``
   structures of the cell's own ``split.csv``.

Stereochemistry is retained throughout: ``Chem.MolToSmiles(m, isomericSmiles=True)`` is the
call used everywhere in this project, so two stereoisomers never collapse onto one key.

Usage: ``python audit_join_integrity.py --frozen <results_frozen dir> --data data``
"""
from __future__ import annotations

import argparse
import json
import pathlib

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

FAMILIES = ("fingerprint", "difficulty", "baselines")


def canonical_from_csv(path: pathlib.Path) -> pd.Series:
    """Canonical isomeric SMILES in benchmark-file row order, exactly as load_target builds them."""
    frame = pd.read_csv(path)
    mols = [Chem.MolFromSmiles(s) for s in frame.smiles]
    assert all(m is not None for m in mols), f"{path}: unparsable SMILES"
    return pd.Series([Chem.MolToSmiles(m, isomericSmiles=True) for m in mols])


def check_target(data_dir: pathlib.Path, frozen: pathlib.Path, target: str) -> list[dict]:
    canonical = canonical_from_csv(data_dir / f"{target}.csv")
    raw = pd.read_csv(data_dir / f"{target}.csv")
    assert canonical.is_unique, f"{target}: canonical structures are not unique"
    rows = []
    for protocol in ("official", "scaffold"):
        for seed in (42, 43, 44):
            record = {"target": target, "protocol": protocol, "seed": seed}
            cell = frozen / "fingerprint" / target / protocol / str(seed)
            split = pd.read_csv(cell / "split.csv")

            # (1) positional alignment of the benchmark CSV to split.csv, by identity
            record["n_rows_match"] = len(split) == len(canonical)
            record["split_column_match"] = bool(
                (split.split.values == raw.split.values).all()) if record["n_rows_match"] else False
            record["canonical_elementwise_match"] = bool(
                (split.canonical.values == canonical.values).all()) if record["n_rows_match"] else False
            record["n_positional_mismatch"] = (
                int((split.canonical.values != canonical.values).sum())
                if record["n_rows_match"] else -1)
            # How many of the raw SMILES strings differ from their canonical form: this is the
            # discrepancy an earlier pass saw, and it is harmless once alignment is proven.
            record["n_raw_vs_canonical_string_diff"] = int((raw.smiles.values != canonical.values).sum())

            test_set = set(split.canonical[split.role == "test"])
            record["n_test_split"] = len(test_set)

            # (3) fingerprint predictions against the cell's own split
            pred = pd.read_csv(cell / "predictions.csv", usecols=["method", "interval", "smiles"])
            per_group = pred.groupby(["method", "interval"]).smiles.apply(set)
            record["predictions_match_split"] = bool(all(s == test_set for s in per_group))
            record["n_prediction_groups"] = int(len(per_group))

            # (2)+(3) difficulty per-molecule table
            mol = pd.read_csv(frozen / "difficulty" / target / protocol / str(seed) /
                              "per_molecule.csv", usecols=["smiles", "partition"])
            record["difficulty_match_split"] = set(mol.smiles) == test_set
            record["difficulty_unique"] = bool(mol.smiles.is_unique)

            # (2) baselines predictions
            base = pd.read_csv(frozen / "baselines" / target / protocol / str(seed) /
                               "predictions.csv.gz", usecols=["method", "interval", "smiles"])
            base_groups = base.groupby(["method", "interval"]).smiles.apply(set)
            record["baselines_match_split"] = bool(all(s == test_set for s in base_groups))
            rows.append(record)
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", type=pathlib.Path, required=True)
    parser.add_argument("--data", type=pathlib.Path, default=pathlib.Path("data"))
    parser.add_argument("--out", type=pathlib.Path,
                        default=pathlib.Path("audit/final_independent"))
    args = parser.parse_args()
    targets = sorted(p.stem for p in args.data.glob("CHEMBL*.csv"))
    assert len(targets) == 30, f"expected 30 targets, found {len(targets)}"
    rows = []
    for target in targets:
        rows.extend(check_target(args.data, args.frozen, target))
        print(f"{target} ok", flush=True)
    table = pd.DataFrame(rows)
    args.out.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out / "join_integrity.csv", index=False)

    flags = ["n_rows_match", "split_column_match", "canonical_elementwise_match",
             "predictions_match_split", "difficulty_match_split", "difficulty_unique",
             "baselines_match_split"]
    summary = {f: int(table[f].sum()) for f in flags}
    summary["cells"] = len(table)
    summary["total_positional_mismatches"] = int(table.n_positional_mismatch.sum())
    summary["cells_with_raw_string_differences"] = int((table.n_raw_vs_canonical_string_diff > 0).sum())
    summary["molecules_whose_raw_string_differs_from_canonical"] = int(
        table.groupby("target").n_raw_vs_canonical_string_diff.first().sum())
    (args.out / "join_integrity_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))
    assert all(summary[f] == len(table) for f in flags), "a correspondence check failed"
    print("\nALL CORRESPONDENCES VERIFIED BY IDENTITY")


if __name__ == "__main__":
    main()
