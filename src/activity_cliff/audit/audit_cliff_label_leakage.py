"""Does a non-test molecule's published cliff label depend on test activities?

The prospective arm of `PROTOCOL_NDSE.md` sizes each target's hard subset from "the cliff
fraction among that target's non-test molecules" and the project documents claim that no
test label then enters at any point. That claim is only true if a non-test molecule's cliff
label is itself free of test information, and it is not: the upstream rule labels molecule
*i* a cliff compound when **any** molecule *j* in the whole dataset forms a cliff pair with
it, and *j* ranges over the test partition too. The published label of a non-test molecule
can therefore be switched on by a test compound's potency.

This script measures the dependency and supplies a leakage-free replacement.

For every target it rebuilds the upstream pair relation exactly -- similarity of at least
0.9 in any of ECFP4 Tanimoto (1024 bits, no chirality), Tanimoto of the generic graph
framework, or length-normalised Levenshtein similarity of the SMILES strings, together with
a strictly greater than tenfold ratio of nM concentrations -- and verifies that
``pair.any(axis=1)`` reproduces the published ``cliff_mol`` column before anything is built
on it. Then, for each (protocol, seed) cell of the frozen evaluation, it computes

* ``frac_published_nontest``  -- mean of the published label over non-test molecules; this
  is what `ndse_analysis.non_test_cliff_fraction` currently returns, and it is contaminated;
* ``frac_restricted``         -- mean over non-test molecules of ``pair[i, nontest].any()``,
  i.e. the cliff label a chemist could have computed from the non-test subset alone;
* the number of non-test molecules whose label is carried **only** by a test partner, which
  is the size of the leak.

Outputs ``audit/final_independent/cliff_label_leakage.csv`` (one row per cell) and
``nontest_cliff_fraction.csv`` (the leakage-free fractions, consumed by the rebuilt NDSE
prospective arm).
"""
from __future__ import annotations

import argparse
import json
import pathlib

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem.Scaffolds.MurckoScaffold import MakeScaffoldGeneric

RDLogger.DisableLog("rdApp.*")

FP_CLIFF = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024, includeChirality=False)
CLIFF_SIMILARITY = 0.9
CLIFF_POTENCY_FOLD = 10.0


def tanimoto_matrix(bits: np.ndarray) -> np.ndarray:
    counts = bits.sum(1)
    inter = bits @ bits.T
    union = counts[:, None] + counts[None, :] - inter
    with np.errstate(invalid="ignore", divide="ignore"):
        sim = np.where(union > 0, inter / np.maximum(union, 1), 0.0)
    return sim.astype(np.float32)


def fold_change_exceeds(conc: np.ndarray, fold: float = CLIFF_POTENCY_FOLD,
                        chunk: int = 512) -> np.ndarray:
    conc = np.asarray(conc, dtype=np.float64)
    n = len(conc)
    out = np.zeros((n, n), dtype=bool)
    for start in range(0, n, chunk):
        block = conc[start:start + chunk, None]
        hi = np.maximum(block, conc[None, :])
        lo = np.minimum(block, conc[None, :])
        with np.errstate(invalid="ignore", divide="ignore"):
            out[start:start + chunk] = (hi / lo) > fold
    return out


def generic_framework(mol):
    try:
        return MakeScaffoldGeneric(mol)
    except Exception:
        return MurckoScaffold.GetScaffoldForMol(mol)


def levenshtein_similarity(smiles: list[str]) -> np.ndarray:
    from rapidfuzz import process
    from rapidfuzz.distance import Levenshtein
    dist = process.cdist(smiles, smiles, scorer=Levenshtein.distance, dtype=np.float32, workers=-1)
    lengths = np.array([len(s) for s in smiles], dtype=np.float32)
    denom = np.maximum(lengths[:, None], lengths[None, :])
    return 1.0 - dist / np.maximum(denom, 1.0)


def pair_matrix(frame: pd.DataFrame) -> np.ndarray:
    """The upstream cliff-pair relation: similar in any channel AND more than tenfold apart."""
    mols = [Chem.MolFromSmiles(s) for s in frame.smiles]
    assert all(m is not None for m in mols)
    bits = np.stack([FP_CLIFF.GetFingerprintAsNumPy(m) for m in mols]).astype(np.float32)
    similar = tanimoto_matrix(bits) >= CLIFF_SIMILARITY
    del bits
    scaf = np.stack([FP_CLIFF.GetFingerprintAsNumPy(generic_framework(m))
                     for m in mols]).astype(np.float32)
    similar |= tanimoto_matrix(scaf) >= CLIFF_SIMILARITY
    del scaf
    similar |= levenshtein_similarity(list(frame.smiles)) >= CLIFF_SIMILARITY
    np.fill_diagonal(similar, False)
    gap = fold_change_exceeds(pd.to_numeric(frame["exp_mean [nM]"]).to_numpy())
    return similar & gap


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", type=pathlib.Path, required=True)
    parser.add_argument("--data", type=pathlib.Path, default=pathlib.Path("data"))
    parser.add_argument("--out", type=pathlib.Path,
                        default=pathlib.Path("audit/final_independent"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    rows, repro = [], []
    for path in sorted(args.data.glob("CHEMBL*.csv")):
        target = path.stem
        frame = pd.read_csv(path)
        published = pd.to_numeric(frame.cliff_mol).to_numpy().astype(bool)
        pair = pair_matrix(frame)
        reproduced = pair.any(axis=1)
        agreement = float((reproduced == published).mean())
        repro.append({"target": target, "n": len(frame), "agreement": agreement,
                      "n_mismatch": int((reproduced != published).sum()),
                      "n_published_cliff": int(published.sum()),
                      "n_reproduced_cliff": int(reproduced.sum())})
        assert agreement > 0.99, f"{target}: cliff rule not reproduced ({agreement:.4f})"

        for protocol in ("official", "scaffold"):
            for seed in (42, 43, 44):
                split = pd.read_csv(args.frozen / "fingerprint" / target / protocol /
                                    str(seed) / "split.csv")
                assert len(split) == len(frame)
                nontest = (split.role != "test").to_numpy()
                # The leakage-free label: only non-test partners may switch a label on.
                restricted = pair[np.ix_(nontest, nontest)].any(axis=1)
                pub_nontest = published[nontest]
                rep_nontest = reproduced[nontest]
                rows.append({
                    "target": target, "protocol": protocol, "seed": seed,
                    "n_total": len(frame), "n_nontest": int(nontest.sum()),
                    "n_test": int((~nontest).sum()),
                    "frac_published_nontest": float(pub_nontest.mean()),
                    "frac_reproduced_nontest": float(rep_nontest.mean()),
                    "frac_restricted": float(restricted.mean()),
                    "frac_published_test": float(published[~nontest].mean()),
                    # molecules whose cliff status exists only because of a test partner
                    "n_label_from_test_only": int((rep_nontest & ~restricted).sum()),
                    "share_label_from_test_only": float((rep_nontest & ~restricted).mean()),
                    "delta_restricted_minus_published": float(restricted.mean() - pub_nontest.mean()),
                })
        print(f"{target}: agreement {agreement:.4f}", flush=True)

    table = pd.DataFrame(rows)
    table.to_csv(args.out / "cliff_label_leakage.csv", index=False)
    pd.DataFrame(repro).to_csv(args.out / "cliff_rule_reproduction.csv", index=False)
    table[["target", "protocol", "seed", "frac_published_nontest", "frac_restricted"]].to_csv(
        args.out / "nontest_cliff_fraction.csv", index=False)

    summary = {
        "cells": len(table),
        "mean_agreement_with_published_rule": float(pd.DataFrame(repro).agreement.mean()),
        "mean_frac_published_nontest": float(table.frac_published_nontest.mean()),
        "mean_frac_restricted": float(table.frac_restricted.mean()),
        "mean_delta": float(table.delta_restricted_minus_published.mean()),
        "max_abs_delta": float(table.delta_restricted_minus_published.abs().max()),
        "mean_share_of_nontest_labels_carried_only_by_a_test_partner":
            float(table.share_label_from_test_only.mean()),
        "max_share_of_nontest_labels_carried_only_by_a_test_partner":
            float(table.share_label_from_test_only.max()),
        "total_nontest_labels_carried_only_by_a_test_partner":
            int(table.n_label_from_test_only.sum()),
    }
    (args.out / "cliff_label_leakage_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
