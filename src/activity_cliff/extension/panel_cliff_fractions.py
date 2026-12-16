"""Leakage-free non-test cliff fractions for a panel, and the size of the leak.

The same measurement `audit_cliff_label_leakage.py` makes for MoleculeACE, computed for an
arbitrary panel and without depending on a completed model run: the partitions come from
`common.split_indices`, which is the function that wrote the `split.csv` files in the first
place, so the two agree by construction.

For every target the upstream pair relation is rebuilt exactly -- similarity of at least
0.90 in any of ECFP4 Tanimoto (1024 bits, no chirality), Tanimoto of the generic graph
framework, or length-normalised Levenshtein similarity of the SMILES, intersected with a
strictly greater than tenfold concentration ratio -- and checked against the deposited
`cliff_mol` column before anything is built on it. Then, per (protocol, seed) cell:

  frac_published_nontest   mean of the deposited label over non-test molecules, which is
                           contaminated because a non-test molecule's label can be switched
                           on by a test partner
  frac_restricted          the label a chemist could have computed from the non-test subset
                           alone -- the leakage-free sizing
  n_label_from_test_only   how many non-test molecules owe their label only to a test partner

Run:
  python -m activity_cliff.extension.panel_cliff_fractions \
      --data $MTAC_PANEL --out results/extension \
      --prefix mtac
"""
from __future__ import annotations

import argparse
import json
import pathlib
import sys
import time

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem.Scaffolds.MurckoScaffold import MakeScaffoldGeneric

CODE_ROOT = pathlib.Path(__file__).resolve().parents[4]

from activity_cliff.common import load_target, split_indices

RDLogger.DisableLog("rdApp.*")
FP_CLIFF = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024, includeChirality=False)
CLIFF_SIMILARITY = 0.9
CLIFF_POTENCY_FOLD = 10.0


def tanimoto_matrix(bits: np.ndarray) -> np.ndarray:
    counts = bits.sum(1)
    inter = bits @ bits.T
    union = counts[:, None] + counts[None, :] - inter
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(union > 0, inter / np.maximum(union, 1), 0.0).astype(np.float32)


def fold_change_exceeds(conc: np.ndarray, fold: float = CLIFF_POTENCY_FOLD,
                        chunk: int = 512) -> np.ndarray:
    conc = np.asarray(conc, dtype=np.float64)
    out = np.zeros((len(conc), len(conc)), dtype=bool)
    for start in range(0, len(conc), chunk):
        block = conc[start:start + chunk, None]
        hi = np.maximum(block, conc[None, :])
        lo = np.minimum(block, conc[None, :])
        with np.errstate(invalid="ignore", divide="ignore"):
            out[start:start + chunk] = (hi / lo) > fold
    return out


def framework(mol):
    try:
        return MakeScaffoldGeneric(mol)
    except Exception:
        return MurckoScaffold.GetScaffoldForMol(mol)


def pair_matrix(frame: pd.DataFrame) -> np.ndarray:
    from rapidfuzz import process
    from rapidfuzz.distance import Levenshtein

    mols = [Chem.MolFromSmiles(s) for s in frame.smiles]
    assert all(m is not None for m in mols)
    bits = np.stack([FP_CLIFF.GetFingerprintAsNumPy(m) for m in mols]).astype(np.float32)
    similar = tanimoto_matrix(bits) >= CLIFF_SIMILARITY
    del bits
    scaf = np.stack([FP_CLIFF.GetFingerprintAsNumPy(framework(m)) for m in mols]).astype(np.float32)
    similar |= tanimoto_matrix(scaf) >= CLIFF_SIMILARITY
    del scaf
    smiles = list(frame.smiles)
    dist = process.cdist(smiles, smiles, scorer=Levenshtein.distance, dtype=np.float32, workers=-1)
    lengths = np.array([len(s) for s in smiles], dtype=np.float32)
    similar |= (1.0 - dist / np.maximum(np.maximum(lengths[:, None], lengths[None, :]), 1.0)) >= CLIFF_SIMILARITY
    del dist
    np.fill_diagonal(similar, False)
    return similar & fold_change_exceeds(pd.to_numeric(frame["exp_mean [nM]"]).to_numpy())


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", required=True, type=pathlib.Path)
    ap.add_argument("--glob", default="*.csv")
    ap.add_argument("--out", required=True, type=pathlib.Path)
    ap.add_argument("--prefix", default="panel")
    ap.add_argument("--protocols", nargs="+", default=["official", "scaffold"])
    ap.add_argument("--seeds", nargs="+", type=int, default=[42, 43, 44])
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    rows, repro, skipped = [], [], []
    for path in sorted(p for p in args.data.glob(args.glob) if not p.name.startswith(".")):
        frame = pd.read_csv(path)
        published = pd.to_numeric(frame.cliff_mol).to_numpy().astype(bool)
        pair = pair_matrix(frame)
        reproduced = pair.any(axis=1)
        agreement = float((reproduced == published).mean())
        repro.append({"target": path.stem, "n": len(frame), "agreement": agreement,
                      "n_mismatch": int((reproduced != published).sum()),
                      "n_published_cliff": int(published.sum()),
                      "n_reproduced_cliff": int(reproduced.sum())})
        if agreement <= 0.99:
            skipped.append({"target": path.stem, "reason": f"cliff rule agreement {agreement:.4f}"})
            print(f"  {path.stem}: SKIPPED, agreement {agreement:.4f}", flush=True)
            continue

        data, _ = load_target(path)
        for protocol in args.protocols:
            for seed in args.seeds:
                try:
                    fit, val, cal, test = split_indices(data, seed, protocol)
                except ValueError as exc:
                    skipped.append({"target": path.stem, "protocol": protocol, "seed": seed,
                                    "reason": str(exc)})
                    continue
                nontest = np.ones(len(frame), dtype=bool)
                nontest[test] = False
                restricted = pair[np.ix_(nontest, nontest)].any(axis=1)
                pub_nontest = published[nontest]
                rep_nontest = reproduced[nontest]
                rows.append({
                    "target": path.stem, "protocol": protocol, "seed": seed,
                    "n_total": len(frame), "n_nontest": int(nontest.sum()),
                    "n_test": int((~nontest).sum()),
                    "frac_published_nontest": float(pub_nontest.mean()),
                    "frac_reproduced_nontest": float(rep_nontest.mean()),
                    "frac_restricted": float(restricted.mean()),
                    "frac_published_test": float(published[~nontest].mean()),
                    "n_label_from_test_only": int((rep_nontest & ~restricted).sum()),
                    "share_label_from_test_only": float((rep_nontest & ~restricted).mean()),
                    "delta_restricted_minus_published": float(restricted.mean() - pub_nontest.mean()),
                })
        print(f"  {path.stem:<28} agreement {agreement:.4f}", flush=True)

    table = pd.DataFrame(rows)
    table.to_csv(args.out / f"{args.prefix}_cliff_label_leakage.csv", index=False)
    pd.DataFrame(repro).to_csv(args.out / f"{args.prefix}_cliff_rule_reproduction.csv", index=False)
    table[["target", "protocol", "seed", "frac_published_nontest", "frac_restricted"]].to_csv(
        args.out / f"{args.prefix}_nontest_cliff_fraction.csv", index=False)
    summary = {
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "cells": int(len(table)), "targets": int(len(repro)),
        "skipped": skipped,
        "mean_agreement_with_published_rule": float(pd.DataFrame(repro).agreement.mean()),
        "mean_frac_published_nontest": float(table.frac_published_nontest.mean()),
        "mean_frac_restricted": float(table.frac_restricted.mean()),
        "mean_delta": float(table.delta_restricted_minus_published.mean()),
        "total_labels_from_test_only": int(table.n_label_from_test_only.sum()),
        "mean_share_label_from_test_only": float(table.share_label_from_test_only.mean()),
    }
    (args.out / f"{args.prefix}_cliff_label_leakage_summary.json").write_text(
        json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
