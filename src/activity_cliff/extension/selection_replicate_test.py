"""Stage 2: does the activity-cliff error excess survive being measured against an
independent repeat of the same assay?

Cliff membership is computed from the measured potency. If the excess error on the cliff
subset is produced by conditioning on that measurement's noise, then membership assigned
from measurement A should inflate error measured against A and not error measured against
an independent measurement B of the same quantity. If the excess reflects genuine local
difficulty, it survives the swap.

Four arms, one shared set of predictions:

    arm   membership from   error against
    A     y_A               y_A
    B     y_A               y_B
    A'    y_B               y_B
    B'    y_B               y_A

M1 = ratio(A) - ratio(B) and M2 = ratio(A') - ratio(B'), where ratio is cliff RMSE over
non-cliff RMSE inside the replicate set.

Design points that decide whether this means anything
-----------------------------------------------------
* **The two measurements are split on provenance, never on values.** Each molecule's
  ChEMBL documents are partitioned at random into two halves and each half is reduced to
  its median. Conditioning on the two halves disagreeing would select on the very
  difference being measured; `docs/DATA_AUDIT_EXTENSION.md` §2 settles this before the fact. Exact ties
  are kept, which attenuates M1 toward zero and makes a positive finding conservative.
* **Only the focal molecule's label varies between arms.** Cliff membership is computed
  against every panel molecule, and partners always carry their benchmark consensus
  potency, so the arms differ in one thing only.
* **No replicate molecule is in the training set**, in either version, so the predictions
  are fixed and shared.
* The document split is repeated `--resplits` times and averaged, because a molecule with
  two documents admits one split and a molecule with eight admits many.

Outputs (results/extension/):
  replicate_selection_per_target.csv   the four arms per target, per resplit mean
  replicate_selection_molecules.csv    per molecule: both labels, membership, errors
  replicate_selection_summary.json     aggregates, cluster-bootstrapped
  replicate_selection_mapping.csv      the ChEMBL -> benchmark structure match, audited

Run:
  python -m activity_cliff.extension.selection_replicate_test \
      --data data --cache analysis/chembl_cache --replicates $REPLICATES \
      --out results/extension --overlap audit/cross_target_overlap.csv
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import platform
import sys
import time

import numpy as np
import pandas as pd
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem.Scaffolds.MurckoScaffold import MakeScaffoldGeneric

CODE_ROOT = pathlib.Path(__file__).resolve().parents[4]

from activity_cliff.cluster_statistics import build_clusters, cluster_bootstrap
from activity_cliff.common import fit_predict, load_target, rmse, split_indices

RDLogger.DisableLog("rdApp.*")

FP_CLIFF = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024, includeChirality=False)
CLIFF_SIMILARITY = 0.9
CLIFF_LOG_GAP = 1.0          # a tenfold potency difference is one log unit
SVR_GRID = (0.3, 1.0, 3.0, 10.0, 30.0)
MIN_EVAL = 20                # molecules needed before a target's ratio is reported
MIN_PER_SUBSET = 5           # cliff and non-cliff molecules needed inside the replicate set


def fragment_parent_key(mol) -> str:
    try:
        frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
        parent = max(frags, key=lambda m: m.GetNumHeavyAtoms()) if frags else mol
        flat = Chem.MolFromSmiles(Chem.MolToSmiles(parent, isomericSmiles=False))
        return Chem.MolToSmiles(flat if flat is not None else parent, isomericSmiles=False)
    except Exception:
        return ""


def tanimoto_matrix(bits: np.ndarray) -> np.ndarray:
    counts = bits.sum(1)
    inter = bits @ bits.T
    union = counts[:, None] + counts[None, :] - inter
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(union > 0, inter / np.maximum(union, 1), 0.0).astype(np.float32)


def generic_framework(mol):
    try:
        return MakeScaffoldGeneric(mol)
    except Exception:
        return MurckoScaffold.GetScaffoldForMol(mol)


def levenshtein_similarity(smiles: list[str]) -> np.ndarray | None:
    try:
        from rapidfuzz import process
        from rapidfuzz.distance import Levenshtein
    except ImportError:
        return None
    dist = process.cdist(smiles, smiles, scorer=Levenshtein.distance, dtype=np.float32, workers=-1)
    lengths = np.array([len(s) for s in smiles], dtype=np.float32)
    return 1.0 - dist / np.maximum(np.maximum(lengths[:, None], lengths[None, :]), 1.0)


def similarity_graph(data: pd.DataFrame) -> np.ndarray:
    """The benchmark's own three-channel similarity, as a boolean adjacency."""
    mols = [Chem.MolFromSmiles(s) for s in data.canonical]
    bits = np.stack([FP_CLIFF.GetFingerprintAsNumPy(m) for m in mols]).astype(np.float32)
    adjacency = tanimoto_matrix(bits) >= CLIFF_SIMILARITY
    del bits
    scaf = np.stack([FP_CLIFF.GetFingerprintAsNumPy(generic_framework(m)) for m in mols]).astype(np.float32)
    adjacency |= tanimoto_matrix(scaf) >= CLIFF_SIMILARITY
    del scaf
    lev = levenshtein_similarity(list(data.canonical))
    if lev is None:
        raise SystemExit("rapidfuzz is required to reproduce the benchmark's similarity rule")
    adjacency |= lev >= CLIFF_SIMILARITY
    del lev
    np.fill_diagonal(adjacency, False)
    return adjacency


def membership(adjacency: np.ndarray, potency: np.ndarray, focal: np.ndarray,
               focal_potency: np.ndarray) -> np.ndarray:
    """Cliff membership of the focal molecules under one assignment of their own labels.

    `potency` holds the consensus label of every molecule, used for partners. The focal
    molecules' own labels are replaced by `focal_potency`, so membership differs between
    arms in exactly one quantity.
    """
    out = np.zeros(len(focal), dtype=bool)
    for position, index in enumerate(focal):
        partners = np.flatnonzero(adjacency[index])
        if partners.size == 0:
            continue
        out[position] = bool(np.any(np.abs(focal_potency[position] - potency[partners]) > CLIFF_LOG_GAP))
    return out


def ratio(error: np.ndarray, is_cliff: np.ndarray) -> tuple[float, float, float]:
    cliff_rmse = float(np.sqrt(np.mean(error[is_cliff] ** 2))) if is_cliff.any() else np.nan
    other_rmse = float(np.sqrt(np.mean(error[~is_cliff] ** 2))) if (~is_cliff).any() else np.nan
    return cliff_rmse, other_rmse, (cliff_rmse / other_rmse if other_rmse else np.nan)


def measurement_halves(records: pd.DataFrame, rng: np.random.Generator) -> pd.DataFrame:
    """Split each molecule's documents into two halves and take the median of each."""
    rows = []
    for molecule, group in records.groupby("molecule"):
        per_doc = group.groupby("document").pchembl.median()
        docs = per_doc.index.to_numpy()
        if len(docs) < 2:
            continue
        order = rng.permutation(len(docs))
        half = len(docs) // 2
        a, b = docs[order[:half]], docs[order[half:]]
        rows.append({"molecule": molecule, "y_a": float(per_doc[a].median()),
                     "y_b": float(per_doc[b].median()), "n_documents": len(docs),
                     "n_assays": int(group.assay.nunique()),
                     "tied": abs(float(per_doc[a].median()) - float(per_doc[b].median())) < 1e-9})
    return pd.DataFrame(rows)


def run_target(path: pathlib.Path, cache: pathlib.Path, structures: pd.DataFrame,
               resplits: int, seed: int, protocol: str, jobs: int):
    data, bits = load_target(path)
    y = data.y_p.to_numpy()
    data = data.assign(parent=[fragment_parent_key(Chem.MolFromSmiles(s)) for s in data.canonical])
    fit, val, cal, test = split_indices(data, seed, protocol)

    activity = pd.read_csv(cache / f"{path.stem}.csv")
    activity = activity[activity.relation.isin(["=", None, ""]) | activity.relation.isna()]
    activity["pchembl"] = pd.to_numeric(activity.pchembl, errors="coerce")
    activity = activity.dropna(subset=["pchembl", "molecule", "document", "assay"])
    counts = activity.groupby("molecule").agg(n_doc=("document", "nunique"),
                                             n_assay=("assay", "nunique"))
    eligible = counts[(counts.n_doc >= 2) & (counts.n_assay >= 2)].index
    activity = activity[activity.molecule.isin(eligible)]

    # map ChEMBL identifiers onto benchmark rows by fragment-parent connectivity
    structures = structures.dropna(subset=["canonical_smiles"])
    smiles_by_id = dict(zip(structures.molecule, structures.canonical_smiles))
    parents = {}
    for identifier in eligible:
        smiles = smiles_by_id.get(identifier)
        if not smiles:
            continue
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            continue
        parents[identifier] = fragment_parent_key(mol)
    bench_by_parent = data.reset_index().groupby("parent")["index"].apply(list)
    mapping_rows, index_of = [], {}
    for identifier, parent in parents.items():
        hits = bench_by_parent.get(parent, [])
        mapping_rows.append({"target": path.stem, "molecule": identifier, "parent": parent,
                             "n_benchmark_matches": len(hits)})
        if len(hits) == 1:
            index_of[identifier] = hits[0]
    mapping = pd.DataFrame(mapping_rows)

    activity = activity[activity.molecule.isin(index_of)]
    if activity.empty:
        return None, mapping, None

    focal_ids = sorted(activity.molecule.unique())
    focal_index = np.array([index_of[m] for m in focal_ids])
    # Two distinct ChEMBL identifiers can map to one benchmark molecule; keep the first
    # by identifier so the evaluation set holds each benchmark row once.
    _, keep = np.unique(focal_index, return_index=True)
    keep = np.sort(keep)
    focal_ids = [focal_ids[i] for i in keep]
    focal_index = focal_index[keep]
    activity = activity[activity.molecule.isin(focal_ids)]

    if len(focal_index) < MIN_EVAL:
        return None, mapping, None

    # ---- predictions: no replicate molecule is in the training set -------
    excluded = set(focal_index.tolist())
    fit_clean = np.array([i for i in fit if i not in excluded])
    val_clean = np.array([i for i in val if i not in excluded])
    if len(fit_clean) < 50 or len(val_clean) < 20:
        return None, mapping, None
    trials = [(rmse(y[val_clean], fit_predict("SVR", {"C": c}, bits, y, fit_clean,
                                              [val_clean], seed, jobs)[0]), c) for c in SVR_GRID]
    _, best_c = min(trials, key=lambda z: z[0])
    prediction, = fit_predict("SVR", {"C": best_c}, bits, y, fit_clean, [focal_index], seed, jobs)

    adjacency = similarity_graph(data)
    degree = adjacency[focal_index].sum(1)

    per_split, molecule_rows = [], []
    for repeat in range(resplits):
        rng = np.random.default_rng(
            int.from_bytes(hashlib.sha256(f"{path.stem}|{protocol}|{seed}|{repeat}".encode()
                                          ).digest()[:8], "big"))
        halves = measurement_halves(activity, rng).set_index("molecule")
        halves = halves.reindex(focal_ids).dropna(subset=["y_a", "y_b"])
        if len(halves) < MIN_EVAL:
            continue
        positions = np.array([focal_ids.index(m) for m in halves.index])
        idx = focal_index[positions]
        pred = prediction[positions]
        y_a = halves.y_a.to_numpy()
        y_b = halves.y_b.to_numpy()

        cliff_a = membership(adjacency, y, idx, y_a)
        cliff_b = membership(adjacency, y, idx, y_b)
        arms = {}
        for label, member, truth in (("A", cliff_a, y_a), ("B", cliff_a, y_b),
                                     ("Aprime", cliff_b, y_b), ("Bprime", cliff_b, y_a)):
            if member.sum() < MIN_PER_SUBSET or (~member).sum() < MIN_PER_SUBSET:
                arms[label] = (np.nan, np.nan, np.nan)
            else:
                arms[label] = ratio(truth - pred, member)
        per_split.append({
            "target": path.stem, "protocol": protocol, "seed": seed, "resplit": repeat,
            "n_eval": len(halves), "n_cliff_a": int(cliff_a.sum()), "n_cliff_b": int(cliff_b.sum()),
            "membership_agreement": float((cliff_a == cliff_b).mean()),
            "tie_share": float(halves.tied.mean()),
            "measurement_sd": float(np.std(y_a - y_b, ddof=1) / np.sqrt(2)),
            "mean_degree": float(degree[positions].mean()),
            **{f"{stat}_{label}": value
               for label, triple in arms.items()
               for stat, value in zip(("cliff_rmse", "noncliff_rmse", "ratio"), triple)},
        })
        if repeat == 0:
            molecule_rows.append(pd.DataFrame({
                "target": path.stem, "protocol": protocol, "seed": seed,
                "molecule": halves.index, "smiles": data.canonical.to_numpy()[idx],
                "benchmark_potency": y[idx], "y_a": y_a, "y_b": y_b,
                "prediction": pred, "cliff_a": cliff_a, "cliff_b": cliff_b,
                "benchmark_cliff": data.cliff.to_numpy()[idx],
                "n_documents": halves.n_documents.to_numpy(),
                "n_assays": halves.n_assays.to_numpy(),
                "degree": degree[positions],
                "official_split": data.split.to_numpy()[idx],
            }))
    if not per_split:
        return None, mapping, None
    return (pd.DataFrame(per_split), mapping,
            pd.concat(molecule_rows, ignore_index=True) if molecule_rows else None)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", required=True, type=pathlib.Path)
    ap.add_argument("--cache", required=True, type=pathlib.Path)
    ap.add_argument("--replicates", required=True, type=pathlib.Path)
    ap.add_argument("--out", required=True, type=pathlib.Path)
    ap.add_argument("--overlap", type=pathlib.Path)
    ap.add_argument("--protocol", default="official")
    ap.add_argument("--seeds", nargs="+", type=int, default=[42, 43, 44])
    ap.add_argument("--resplits", type=int, default=25)
    ap.add_argument("--jobs", type=int, default=2)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    structures = pd.read_csv(args.replicates / "replicate_structures.csv")
    frames, mappings, molecules = [], [], []
    for path in sorted(p for p in args.data.glob("CHEMBL*.csv") if not p.name.startswith(".")):
        if not (args.cache / f"{path.stem}.csv").exists():
            continue
        for seed in args.seeds:
            frame, mapping, mols = run_target(path, args.cache, structures, args.resplits,
                                              seed, args.protocol, args.jobs)
            if mapping is not None and seed == args.seeds[0]:
                mappings.append(mapping)
            if frame is not None:
                frames.append(frame)
            if mols is not None:
                molecules.append(mols)
        status = "ok" if frames and frames[-1].target.iloc[0] == path.stem else "skipped"
        print(f"  {path.stem:<18} {status}", flush=True)

    if mappings:
        pd.concat(mappings, ignore_index=True).to_csv(
            args.out / "replicate_selection_mapping.csv", index=False)
    if not frames:
        (args.out / "replicate_selection_summary.json").write_text(json.dumps(
            {"usable_targets": 0,
             "conclusion": "no target reached the pre-declared minimum replicate set"}, indent=2))
        print("no usable target")
        return

    per_split = pd.concat(frames, ignore_index=True)
    per_split.to_csv(args.out / "replicate_selection_per_target.csv", index=False)
    if molecules:
        pd.concat(molecules, ignore_index=True).to_csv(
            args.out / "replicate_selection_molecules.csv", index=False)

    # average over resplits, then over seeds, then across targets
    per_target = per_split.groupby(["target", "seed"]).mean(numeric_only=True).reset_index()
    per_target = per_target.groupby("target").mean(numeric_only=True)
    per_target["m1"] = per_target.ratio_A - per_target.ratio_B
    per_target["m2"] = per_target.ratio_Aprime - per_target.ratio_Bprime
    per_target["m1_cliff_rmse"] = per_target.cliff_rmse_A - per_target.cliff_rmse_B
    per_target.reset_index().to_csv(args.out / "replicate_selection_aggregated.csv", index=False)

    targets = sorted(per_target.index)
    clusters = build_clusters(args.overlap, targets) if args.overlap else {t: t for t in targets}
    summary = {
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "python": sys.version.split()[0], "platform": platform.platform(),
        "rdkit": rdkit.__version__, "numpy": np.__version__, "pandas": pd.__version__,
        "resplits": args.resplits, "protocol": args.protocol, "seeds": args.seeds,
        "usable_targets": len(targets),
        "total_eval_molecules": float(per_target.n_eval.sum()),
        "median_tie_share": float(per_target.tie_share.median()),
        "median_measurement_sd": float(per_target.measurement_sd.median()),
        "median_membership_agreement": float(per_target.membership_agreement.median()),
    }
    for name in ("ratio_A", "ratio_B", "ratio_Aprime", "ratio_Bprime", "m1", "m2",
                 "m1_cliff_rmse"):
        series = per_target[name].dropna()
        summary[name] = cluster_bootstrap(
            series, pd.Series(series.index.map(clusters), index=series.index))
    (args.out / "replicate_selection_summary.json").write_text(json.dumps(summary, indent=2))

    print()
    print(f"usable targets: {len(targets)}   evaluation molecules: {summary['total_eval_molecules']:.0f}")
    for name in ("ratio_A", "ratio_B", "m1", "m2"):
        s = summary[name]
        print(f"  {name:<14} {s.get('mean', float('nan')):+.4f} "
              f"[{s.get('cluster_ci_low', float('nan')):+.4f}, "
              f"{s.get('cluster_ci_high', float('nan')):+.4f}]  "
              f"n={s.get('n_targets')} clusters={s.get('n_clusters')}")


if __name__ == "__main__":
    main()
