"""Consensus-graph degree of every molecule in a panel, measured from the structures.

The closed-form selection account integrates over how many similar neighbours a molecule
has, and that distribution is measured, not assumed. The neighbour relation is the
benchmark's own: similarity of at least 0.90 in any of ECFP4 Tanimoto (1024 bits, no
chirality), Tanimoto of the generic graph framework, or length-normalised Levenshtein
similarity of the canonical SMILES.

Writes `<out>` with columns target, smiles, degree, where `smiles` is the canonical
isomeric SMILES the result tables use as a key.

Run:
  python -m activity_cliff.extension.compute_degrees \
      --data $MTAC_PANEL --out results/extension/mtac_degrees.csv.gz
"""
from __future__ import annotations

import argparse
import pathlib
import sys

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem.Scaffolds.MurckoScaffold import MakeScaffoldGeneric

CODE_ROOT = pathlib.Path(__file__).resolve().parents[4]

RDLogger.DisableLog("rdApp.*")
FP = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024, includeChirality=False)
THRESHOLD = 0.9


def tanimoto(bits: np.ndarray) -> np.ndarray:
    counts = bits.sum(1)
    inter = bits @ bits.T
    union = counts[:, None] + counts[None, :] - inter
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(union > 0, inter / np.maximum(union, 1), 0.0).astype(np.float32)


def framework(mol):
    try:
        return MakeScaffoldGeneric(mol)
    except Exception:
        return MurckoScaffold.GetScaffoldForMol(mol)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True, type=pathlib.Path)
    ap.add_argument("--glob", default="*.csv")
    ap.add_argument("--out", required=True, type=pathlib.Path)
    args = ap.parse_args()

    from rapidfuzz import process
    from rapidfuzz.distance import Levenshtein

    frames = []
    for path in sorted(p for p in args.data.glob(args.glob) if not p.name.startswith(".")):
        d = pd.read_csv(path)
        mols = [Chem.MolFromSmiles(s) for s in d.smiles]
        assert all(m is not None for m in mols), path
        canonical = [Chem.MolToSmiles(m, isomericSmiles=True) for m in mols]
        bits = np.stack([FP.GetFingerprintAsNumPy(m) for m in mols]).astype(np.float32)
        adjacency = tanimoto(bits) >= THRESHOLD
        del bits
        scaf = np.stack([FP.GetFingerprintAsNumPy(framework(m)) for m in mols]).astype(np.float32)
        adjacency |= tanimoto(scaf) >= THRESHOLD
        del scaf
        smiles = list(d.smiles)
        dist = process.cdist(smiles, smiles, scorer=Levenshtein.distance,
                             dtype=np.float32, workers=-1)
        lengths = np.array([len(s) for s in smiles], dtype=np.float32)
        lev = 1.0 - dist / np.maximum(np.maximum(lengths[:, None], lengths[None, :]), 1.0)
        adjacency |= lev >= THRESHOLD
        del lev, dist
        np.fill_diagonal(adjacency, False)
        degree = adjacency.sum(1)
        frames.append(pd.DataFrame({"target": path.stem, "smiles": canonical, "degree": degree}))
        print(f"  {path.stem:<28} n={len(d):>5} mean degree {degree.mean():.2f} "
              f"isolated {np.mean(degree == 0):.1%}", flush=True)

    out = pd.concat(frames, ignore_index=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.out, index=False)
    print(f"\n{len(out)} molecules, mean degree {out.degree.mean():.2f}, "
          f"median {out.degree.median():.0f}, isolated {np.mean(out.degree == 0):.1%}")


if __name__ == "__main__":
    main()
