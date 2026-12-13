"""Representation-induced error floors on the MoleculeACE activity-cliff benchmark.

Motivation
----------
Two distinct molecules that receive an identical representation cannot be told
apart by any model that reads only that representation. If their measured
potencies differ, part of the error is unavoidable. Because the benchmark's
primary metric is restricted to activity-cliff compounds, and because cliff
compounds are by definition pairs of similar molecules with large potency
differences, these collisions concentrate precisely inside the metric of
interest. This module measures that effect exactly.

The attainable lower bound
--------------------------
Let phi be a representation and let the predictor be any deterministic function
f of it, so f = g . phi. Partition the evaluated molecules into equivalence
classes (groups) G where phi is constant. On a group g, f necessarily emits a
single value c_g. The contribution of g to the sum of squared errors over an
evaluated set T is therefore

    SSE(g) = sum_{i in g and T} (y_i - c_g)^2,

which is minimised by c_g = mean of y over (g and T), giving

    SSE_min(g) = sum_{i in g and T} (y_i - ybar_{g and T})^2 = |g and T| * Var(y over g and T).

Hence for every deterministic f = g . phi,

    MSE_T(f) >= (1 / |T|) * sum_{g in G} |g and T| * Var(y over g and T),              (*)

and the bound is attained by the oracle that emits each group's mean. Singleton
groups contribute zero, so the bound is driven entirely by collisions. The same
derivation applies verbatim to any subset of T, in particular to the cliff
subset, which is how the primary metric is reported.

Scope of the claim
------------------
Equation (*) is a statement about one representation, not about fingerprint
methods in general. It holds for every deterministic model whose input is
exactly phi(x) -- kernel machines, trees, boosted ensembles and neural networks
alike -- and it does not hold for a model that reads any further information,
such as counts instead of presence, a larger radius, molecular descriptors or
the molecular graph. The bound is also an oracle quantity: it is a lower bound
on what any such model can achieve, not an estimate of what a model fitted on
training data will achieve. Reported floors are therefore optimistic.

Collision taxonomy
------------------
A collision under a folded fingerprint has two possible causes, which this
module separates:

  * hashing: the underlying substructure keys differ, but folding by modulo
    into a fixed-width vector maps them onto the same bits. Widening the
    fingerprint can remove it.
  * representation: the underlying substructure keys are genuinely identical,
    so no width removes it. Only a richer representation can.

The distinction is made by recomputing the same fingerprint without folding.
"""
from __future__ import annotations

import argparse
import json
import os
import pathlib
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import Descriptors, MACCSkeys, rdFingerprintGenerator

RDLogger.DisableLog("rdApp.*")


# --------------------------------------------------------------------------- #
# Representations. Each maps an RDKit molecule to a hashable, exact key.
# --------------------------------------------------------------------------- #

def _morgan(radius: int, size: int, chirality: bool = True, features: bool = False):
    kw = {"radius": radius, "fpSize": size, "includeChirality": chirality}
    if features:
        kw["atomInvariantsGenerator"] = rdFingerprintGenerator.GetMorganFeatureAtomInvGen()
    return rdFingerprintGenerator.GetMorganGenerator(**kw)


def _sparse_key(fp) -> tuple:
    """Exact (unfolded) key: sorted non-zero substructure identifiers."""
    d = fp.GetNonzeroElements()
    return tuple(sorted(d.items()))


def _sparse_binary_key(fp) -> tuple:
    """Exact (unfolded) key ignoring multiplicity: the set of identifiers."""
    return tuple(sorted(fp.GetNonzeroElements().keys()))


def build_representations() -> dict:
    """Return name -> (callable producing a hashable key, metadata dict)."""
    reps: dict = {}

    # Folded binary Morgan over radius and width. r=2, 2048 bits with chirality
    # is the configuration used by experiment.py; r=2, 1024 bits without
    # chirality is the one used by the benchmark's own cliff definition.
    for radius in (1, 2, 3):
        for size in (1024, 2048, 4096, 8192):
            gen = _morgan(radius, size)
            reps[f"ecfp_binary_r{radius}_b{size}"] = (
                (lambda g: (lambda m: g.GetFingerprintAsNumPy(m).astype(np.uint8).tobytes()))(gen),
                {"family": "ECFP", "radius": radius, "bits": size, "counts": False, "folded": True},
            )

    # Folded count Morgan: multiplicity retained, folding still possible.
    for radius in (2, 3):
        for size in (2048, 4096):
            gen = _morgan(radius, size)
            reps[f"ecfp_count_r{radius}_b{size}"] = (
                (lambda g: (lambda m: g.GetCountFingerprintAsNumPy(m).astype(np.int32).tobytes()))(gen),
                {"family": "ECFP", "radius": radius, "bits": size, "counts": True, "folded": True},
            )

    # Unfolded Morgan: no hashing loss. Binary variant drops multiplicity only.
    for radius in (1, 2, 3):
        gen = _morgan(radius, 2048)
        reps[f"ecfp_unfolded_binary_r{radius}"] = (
            (lambda g: (lambda m: _sparse_binary_key(g.GetSparseCountFingerprint(m))))(gen),
            {"family": "ECFP", "radius": radius, "bits": None, "counts": False, "folded": False},
        )
        reps[f"ecfp_unfolded_count_r{radius}"] = (
            (lambda g: (lambda m: _sparse_key(g.GetSparseCountFingerprint(m))))(gen),
            {"family": "ECFP", "radius": radius, "bits": None, "counts": True, "folded": False},
        )

    # Feature-based Morgan (FCFP), atom pairs, topological torsions, MACCS keys.
    gen = _morgan(2, 2048, features=True)
    reps["fcfp_binary_r2_b2048"] = (
        (lambda g: (lambda m: g.GetFingerprintAsNumPy(m).astype(np.uint8).tobytes()))(gen),
        {"family": "FCFP", "radius": 2, "bits": 2048, "counts": False, "folded": True},
    )
    ap = rdFingerprintGenerator.GetAtomPairGenerator(fpSize=2048, includeChirality=True)
    reps["atompair_count_b2048"] = (
        (lambda g: (lambda m: g.GetCountFingerprintAsNumPy(m).astype(np.int32).tobytes()))(ap),
        {"family": "AtomPair", "radius": None, "bits": 2048, "counts": True, "folded": True},
    )
    tt = rdFingerprintGenerator.GetTopologicalTorsionGenerator(fpSize=2048, includeChirality=True)
    reps["torsion_count_b2048"] = (
        (lambda g: (lambda m: g.GetCountFingerprintAsNumPy(m).astype(np.int32).tobytes()))(tt),
        {"family": "Torsion", "radius": None, "bits": 2048, "counts": True, "folded": True},
    )
    reps["maccs_166"] = (
        lambda m: MACCSkeys.GenMACCSKeys(m).ToBitString(),
        {"family": "MACCS", "radius": None, "bits": 166, "counts": False, "folded": False},
    )

    # Physicochemical descriptor vector: continuous, so collisions are rare.
    def descriptor_key(mol):
        values = Descriptors.CalcMolDescriptors(mol)
        return tuple(round(float(v), 6) if isinstance(v, (int, float)) and np.isfinite(float(v)) else None
                     for _, v in sorted(values.items()))

    reps["rdkit_descriptors"] = (descriptor_key,
                                 {"family": "Descriptors", "radius": None, "bits": None, "counts": None, "folded": False})

    # The molecular graph itself, as an injective reference point: a canonical
    # SMILES distinguishes every distinct molecule, so its floor is exactly zero.
    # Any graph network therefore has no representation-induced floor, though it
    # may still be unable to fit the signal.
    reps["graph_canonical_smiles"] = (
        lambda m: Chem.MolToSmiles(m, isomericSmiles=True),
        {"family": "Graph", "radius": None, "bits": None, "counts": None, "folded": False},
    )
    return reps


# --------------------------------------------------------------------------- #
# The bound of equation (*)
# --------------------------------------------------------------------------- #

def intern_keys(key_list) -> np.ndarray:
    """Map exact keys to integer group ids. Uses dict equality, so unlike hashing
    this cannot merge two distinct keys, and unlike a NumPy object array of
    tuples it cannot silently broadcast equal-length keys into a matrix."""
    lookup: dict = {}
    ids = np.empty(len(key_list), dtype=np.int64)
    for i, key in enumerate(key_list):
        ids[i] = lookup.setdefault(key, len(lookup))
    return ids


def oracle_floor(keys: np.ndarray, y: np.ndarray, mask: np.ndarray) -> tuple[float, int, int]:
    """Attainable RMSE floor over the evaluated subset `mask`.

    Returns (rmse_floor, n_evaluated, n_evaluated_in_collision).
    Groups are equivalence classes of `keys`; only members inside `mask` are
    evaluated, and the minimising constant is their mean, per equation (*).
    """
    n = int(mask.sum())
    if n == 0:
        return float("nan"), 0, 0
    frame = pd.DataFrame({"key": keys[mask], "y": y[mask]})
    grouped = frame.groupby("key", sort=False)["y"]
    sse = float(((frame.y.to_numpy() - grouped.transform("mean").to_numpy()) ** 2).sum())
    sizes = grouped.transform("size").to_numpy()
    return float(np.sqrt(sse / n)), n, int((sizes > 1).sum())


def analyse_target(path: pathlib.Path, reps: dict) -> tuple[list[dict], list[dict]]:
    data = pd.read_csv(path)
    mols = [Chem.MolFromSmiles(s) for s in data.smiles]
    if any(m is None for m in mols):
        raise ValueError(f"{path}: unparsable SMILES")
    y = data["y [pEC50/pKi]"].to_numpy(float)
    cliff = data.cliff_mol.to_numpy().astype(bool)
    is_test = data.split.astype(str).str.strip().str.lower().to_numpy() == "test"

    rows, key_cache = [], {}
    for name, (fn, meta) in reps.items():
        t0 = time.perf_counter()
        keys = intern_keys([fn(m) for m in mols])
        key_cache[name] = keys
        groups = pd.Series(keys).value_counts()
        colliding = groups[groups > 1]

        rmse_all, n_all, n_coll_all = oracle_floor(keys, y, np.ones(len(y), bool))
        rmse_test, n_test, n_coll_test = oracle_floor(keys, y, is_test)
        rmse_cliff, n_cliff, n_coll_cliff = oracle_floor(keys, y, is_test & cliff)
        rows.append({
            "target": path.stem, "representation": name, **meta,
            "n_molecules": len(y),
            "n_collision_groups": int(len(colliding)),
            "n_molecules_colliding": int(colliding.sum()),
            "rmse_floor_full": rmse_all, "n_full": n_all, "n_colliding_full": n_coll_all,
            "rmse_floor_test": rmse_test, "n_test": n_test, "n_colliding_test": n_coll_test,
            "rmse_floor_test_cliff": rmse_cliff, "n_test_cliff": n_cliff, "n_colliding_test_cliff": n_coll_cliff,
            "seconds": round(time.perf_counter() - t0, 2),
        })

    # Cause of each collision under the configuration used by experiment.py.
    taxonomy = []
    reference = "ecfp_binary_r2_b2048"
    folded = key_cache[reference]
    unfolded_binary = key_cache["ecfp_unfolded_binary_r2"]
    unfolded_count = key_cache["ecfp_unfolded_count_r2"]
    frame = pd.DataFrame({"folded": folded, "ub": unfolded_binary, "uc": unfolded_count,
                          "y": y, "cliff": cliff, "test": is_test, "smiles": data.smiles.to_numpy()})
    for key, members in frame.groupby("folded", sort=False).groups.items():
        members = np.asarray(members)
        if len(members) < 2:
            continue
        block = frame.loc[members]
        same_unfolded_binary = block.ub.nunique() == 1
        same_unfolded_count = block.uc.nunique() == 1
        if not same_unfolded_binary:
            cause = "hashing"            # distinct substructure sets folded together
        elif same_unfolded_count:
            cause = "representation"     # identical substructure multisets
        else:
            cause = "binarisation"       # same set, different multiplicities, lost by binary encoding
        taxonomy.append({
            "target": path.stem, "cause": cause, "group_size": int(len(members)),
            "potency_range_log": float(block.y.max() - block.y.min()),
            "n_cliff_labelled": int(block.cliff.sum()),
            "n_test": int(block.test.sum()),
            "spans_train_test": bool(block.test.any() and (~block.test).any()),
            "smiles": " | ".join(block.smiles.tolist()),
        })
    return rows, taxonomy


def _worker(path: pathlib.Path):
    """Top-level worker so it is picklable; representations are built per process."""
    return analyse_target(path, build_representations())


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=pathlib.Path, default=pathlib.Path("data"))
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("audit"))
    parser.add_argument("--targets", nargs="*")
    parser.add_argument("--jobs", type=int, default=1, help="Parallel worker processes over targets.")
    args = parser.parse_args()

    files = sorted(args.data.glob("CHEMBL*.csv"))
    if args.targets:
        files = [f for f in files if f.stem in args.targets]
    if not files:
        raise SystemExit(f"No benchmark CSVs in {args.data}")
    args.out.mkdir(parents=True, exist_ok=True)

    reps = build_representations()
    print(f"{len(reps)} representations x {len(files)} targets, jobs={args.jobs}", flush=True)
    all_rows, all_tax = [], []
    if args.jobs > 1:
        # Generators are rebuilt inside each worker; RDKit objects are not picklable.
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            for path, (rows, tax) in zip(files, pool.map(_worker, files)):
                all_rows += rows
                all_tax += tax
                print(f"  {path.stem:17s} done", flush=True)
    else:
        for path in files:
            t0 = time.perf_counter()
            rows, tax = analyse_target(path, reps)
            all_rows += rows
            all_tax += tax
            print(f"  {path.stem:17s} ({time.perf_counter()-t0:.1f}s)", flush=True)

    table = pd.DataFrame(all_rows)
    table.to_csv(args.out / "representation_floors_per_target.csv", index=False)
    taxonomy = pd.DataFrame(all_tax)
    taxonomy.sort_values("potency_range_log", ascending=False).to_csv(args.out / "collision_taxonomy.csv", index=False)

    # Macro summary: equal weight per target, as in the primary metric.
    summary = table.groupby("representation", sort=False).agg(
        n_collision_groups=("n_collision_groups", "sum"),
        n_molecules_colliding=("n_molecules_colliding", "sum"),
        macro_rmse_floor_test=("rmse_floor_test", "mean"),
        macro_rmse_floor_test_cliff=("rmse_floor_test_cliff", "mean"),
        n_colliding_test=("n_colliding_test", "sum"),
        n_colliding_test_cliff=("n_colliding_test_cliff", "sum"),
        seconds=("seconds", "sum"),
    ).reset_index()
    meta = table.drop_duplicates("representation").set_index("representation")[["family", "radius", "bits", "counts", "folded"]]
    summary = summary.join(meta, on="representation").sort_values("macro_rmse_floor_test_cliff", ascending=False)
    summary.to_csv(args.out / "representation_floors_summary.csv", index=False)

    env = {"rdkit": rdBase.rdkitVersion, "numpy": np.__version__, "pandas": pd.__version__}
    (args.out / "representation_analysis_environment.json").write_text(json.dumps(env, indent=2, sort_keys=True))

    pd.set_option("display.width", 220)
    print("\n=== Attainable RMSE floors, macro-averaged over targets (official test partition) ===")
    print(summary[["representation", "n_collision_groups", "n_colliding_test", "macro_rmse_floor_test",
                   "n_colliding_test_cliff", "macro_rmse_floor_test_cliff"]].to_string(index=False))
    if len(taxonomy):
        print("\n=== Cause of collisions under ECFP binary r=2, 2048 bits ===")
        agg = taxonomy.groupby("cause").agg(groups=("cause", "size"), molecules=("group_size", "sum"),
                                            groups_over_1log=("potency_range_log", lambda s: int((s > 1).sum())),
                                            cliff_labelled=("n_cliff_labelled", "sum"),
                                            max_range_log=("potency_range_log", "max"))
        print(agg.to_string())


if __name__ == "__main__":
    main()
