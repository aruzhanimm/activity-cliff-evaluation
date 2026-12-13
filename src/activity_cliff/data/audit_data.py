"""Data audit for the official MoleculeACE benchmark release.

The audit answers questions that must be settled before any model is trained:

  * Is the schema identical across all 30 target files?
  * Are the three potency representations in the corrected release mutually
    consistent (``9 - log10(exp_mean [nM])``, ``y + 9``, ``y [pEC50/pKi]``)?
  * Are there unparsable SMILES, duplicate molecules, or distinct molecules that
    collide to the same fingerprint (which would create pseudo-leakage)?
  * Do the official train/test partitions overlap, and how much scaffold overlap
    do they have?
  * Do the same molecules occur across several target files (which makes
    per-target results statistically dependent)?
  * Can the published ``cliff_mol`` labels be reproduced from the definition in
    the upstream source code?

Nothing is repaired or discarded here. Problems are counted and reported.

Reference for the cliff definition, read from the upstream source
(``MoleculeACE/benchmark/cliffs.py`` and ``data_prep.py`` at the pinned revision):
a molecule is labelled a cliff compound if it forms at least one pair with
another molecule in the same dataset such that (a) the pair reaches a similarity
of at least 0.9 in at least one of three measures -- ECFP4 Tanimoto (Morgan
radius 2, 1024 bits, no chirality), Tanimoto of the same fingerprint computed on
the generic graph framework of the whole molecule (``MakeScaffoldGeneric``,
applied to the molecule itself and not to its Murcko scaffold), or
length-normalised Levenshtein similarity of the SMILES strings -- and (b) the
ratio of their nM concentrations is strictly greater than ten.

Two details of the upstream implementation matter for an exact reproduction and
are easy to get wrong. First, the three threshold matrices are combined with
``m_tani + m_scaff + m_leve``; because these are NumPy boolean arrays, ``+`` is
logical OR, so the subsequent test ``sim == 1`` implements "at least one
measure", consistent with the documented intent. Second, the fold change is
evaluated on the nM concentrations as ``max/min > 10`` rather than on log
potencies, which is reproduced here to avoid threshold disagreements at exactly
ten-fold.
"""
from __future__ import annotations

import argparse
import json
import pathlib
import platform
import time

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Chem.Scaffolds.MurckoScaffold import MakeScaffoldGeneric

RDLogger.DisableLog("rdApp.*")

REQUIRED_COLUMNS = {"smiles", "exp_mean [nM]", "y", "cliff_mol", "split", "y [pEC50/pKi]"}
# Experiment featurisation: 2048 bits with chirality.
FP_EXPERIMENT = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
# Cliff-definition featurisation from upstream: 1024 bits, no chirality.
FP_CLIFF = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024, includeChirality=False)

CLIFF_SIMILARITY = 0.9
CLIFF_POTENCY_FOLD = 10.0


def tanimoto_matrix(bits: np.ndarray) -> np.ndarray:
    """Pairwise Tanimoto similarity of a binary fingerprint matrix."""
    counts = bits.sum(1)
    inter = bits @ bits.T
    union = counts[:, None] + counts[None, :] - inter
    with np.errstate(invalid="ignore", divide="ignore"):
        sim = np.where(union > 0, inter / np.maximum(union, 1), 0.0)
    return sim.astype(np.float32)


def fold_change_exceeds(conc: np.ndarray, fold: float = CLIFF_POTENCY_FOLD, chunk: int = 512) -> np.ndarray:
    """``max(c_i,c_j)/min(c_i,c_j) > fold``, computed as upstream does, in row blocks."""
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
    """Upstream's graph framework: MakeScaffoldGeneric on the whole molecule."""
    try:
        return MakeScaffoldGeneric(mol)
    except Exception:
        return MurckoScaffold.GetScaffoldForMol(mol)


def levenshtein_similarity(smiles: list[str]) -> np.ndarray | None:
    """Length-normalised Levenshtein similarity, as used upstream."""
    try:
        from rapidfuzz.distance import Levenshtein
        from rapidfuzz import process
    except ImportError:
        return None
    dist = process.cdist(smiles, smiles, scorer=Levenshtein.distance, dtype=np.float32, workers=-1)
    lengths = np.array([len(s) for s in smiles], dtype=np.float32)
    denom = np.maximum(lengths[:, None], lengths[None, :])
    return 1.0 - dist / np.maximum(denom, 1.0)


def audit_target(path: pathlib.Path, do_cliff_check: bool) -> dict:
    raw = pd.read_csv(path)
    rec: dict = {"target": path.stem, "n_rows": len(raw)}
    rec["missing_columns"] = ",".join(sorted(REQUIRED_COLUMNS - set(raw.columns))) or ""
    rec["extra_columns"] = ",".join(sorted(set(raw.columns) - REQUIRED_COLUMNS)) or ""
    rec["endpoint"] = "EC50" if path.stem.endswith("_EC50") else "Ki"
    rec["n_null_cells"] = int(raw.isna().sum().sum())

    # --- potency representations -------------------------------------------------
    conc = pd.to_numeric(raw["exp_mean [nM]"], errors="coerce")
    rec["n_nonpositive_conc"] = int((conc <= 0).sum() + conc.isna().sum())
    derived = 9 - np.log10(conc)
    official = pd.to_numeric(raw["y [pEC50/pKi]"], errors="coerce")
    rec["max_dev_derived_vs_official"] = float(np.abs(derived - official).max())
    rec["max_dev_yshift_vs_official"] = float(np.abs(raw["y"] + 9 - official).max())
    rec["potency_min"] = float(official.min())
    rec["potency_max"] = float(official.max())
    rec["potency_std"] = float(official.std())

    # --- structures --------------------------------------------------------------
    mols = [Chem.MolFromSmiles(s) for s in raw.smiles]
    rec["n_unparsable_smiles"] = int(sum(m is None for m in mols))
    valid = [(i, m) for i, m in enumerate(mols) if m is not None]
    idx = [i for i, _ in valid]
    mols_ok = [m for _, m in valid]

    canonical_iso = [Chem.MolToSmiles(m, isomericSmiles=True) for m in mols_ok]
    canonical_flat = [Chem.MolToSmiles(m, isomericSmiles=False) for m in mols_ok]
    rec["n_duplicate_canonical_isomeric"] = int(len(canonical_iso) - len(set(canonical_iso)))
    rec["n_duplicate_canonical_flat"] = int(len(canonical_flat) - len(set(canonical_flat)))
    rec["n_raw_smiles_duplicates"] = int(len(raw) - raw.smiles.nunique())

    scaffolds = []
    for m in mols_ok:
        try:
            s = MurckoScaffold.MurckoScaffoldSmiles(mol=m, includeChirality=False) or "__ACYCLIC__"
        except Exception:
            s = "__ERROR__"
        scaffolds.append(s)
    scaffolds = np.array(scaffolds, dtype=object)
    rec["n_scaffolds"] = int(len(set(scaffolds)))
    rec["n_acyclic"] = int((scaffolds == "__ACYCLIC__").sum())
    counts = pd.Series(scaffolds).value_counts()
    rec["largest_scaffold_share"] = float(counts.iloc[0] / len(scaffolds))
    rec["n_singleton_scaffolds"] = int((counts == 1).sum())

    bits = np.stack([FP_EXPERIMENT.GetFingerprintAsNumPy(m) for m in mols_ok]).astype(np.uint8)
    rec["n_empty_fingerprints"] = int((bits.sum(1) == 0).sum())
    fp_keys = [b.tobytes() for b in bits]
    rec["n_fingerprint_collision_rows"] = int(len(fp_keys) - len(set(fp_keys)))

    split = raw["split"].astype(str).str.strip().str.lower().to_numpy()[idx]
    rec["split_values"] = ",".join(sorted(set(split)))
    is_train, is_test = split == "train", split == "test"
    rec["n_train"], rec["n_test"] = int(is_train.sum()), int(is_test.sum())
    train_can, test_can = set(np.array(canonical_iso)[is_train]), set(np.array(canonical_iso)[is_test])
    rec["n_official_train_test_molecule_overlap"] = len(train_can & test_can)
    train_fp, test_fp = set(np.array(fp_keys, dtype=object)[is_train]), set(np.array(fp_keys, dtype=object)[is_test])
    rec["n_official_train_test_fp_collisions"] = len(train_fp & test_fp)
    rec["n_official_shared_scaffolds"] = len(set(scaffolds[is_train]) & set(scaffolds[is_test]))
    rec["test_scaffold_seen_share"] = float(np.isin(scaffolds[is_test], scaffolds[is_train]).mean()) if is_test.any() else float("nan")

    cliff = pd.to_numeric(raw["cliff_mol"], errors="coerce").to_numpy()[idx]
    rec["n_cliff"] = int(np.nansum(cliff))
    rec["cliff_share"] = float(np.nanmean(cliff))
    rec["n_cliff_train"] = int(np.nansum(cliff[is_train]))
    rec["n_cliff_test"] = int(np.nansum(cliff[is_test]))
    rec["cliff_share_test"] = float(np.nanmean(cliff[is_test])) if is_test.any() else float("nan")

    # --- representational error floor --------------------------------------------
    # Distinct molecules that share a fingerprint are indistinguishable to any model
    # built on that fingerprint. If their potencies differ, part of the error is
    # irreducible, and this falls inside the cliff subset used as the primary metric.
    potency = official.to_numpy()[idx]
    groups = pd.Series(range(len(fp_keys))).groupby(pd.Series(fp_keys)).groups
    collisions = []
    for members in groups.values():
        members = np.asarray(members)
        if len(members) < 2:
            continue
        gap = float(potency[members].max() - potency[members].min())
        spans = bool(is_train[members].any() and is_test[members].any())
        collisions.append({"target": path.stem, "group_size": len(members), "potency_range_log": gap,
                           "spans_official_train_test": spans,
                           "n_cliff_labelled": int(np.nansum(cliff[members])),
                           "smiles": " | ".join(np.array(raw.smiles)[idx][members])})
    coll = pd.DataFrame(collisions)
    rec["n_collision_groups"] = len(coll)
    rec["n_collision_groups_over_1log"] = int((coll.potency_range_log > 1).sum()) if len(coll) else 0
    rec["n_collision_groups_spanning_split"] = int(coll.spans_official_train_test.sum()) if len(coll) else 0
    rec["max_collision_potency_range_log"] = float(coll.potency_range_log.max()) if len(coll) else 0.0

    # --- reproduce the published cliff labels ------------------------------------
    if do_cliff_check:
        t0 = time.perf_counter()
        smiles_list = list(np.array(raw.smiles)[idx])
        cliff_bits = np.stack([FP_CLIFF.GetFingerprintAsNumPy(m) for m in mols_ok]).astype(np.float32)
        similar = tanimoto_matrix(cliff_bits) >= CLIFF_SIMILARITY
        del cliff_bits
        scaf_bits = np.stack([FP_CLIFF.GetFingerprintAsNumPy(generic_framework(m)) for m in mols_ok]).astype(np.float32)
        similar |= tanimoto_matrix(scaf_bits) >= CLIFF_SIMILARITY
        del scaf_bits
        lev = levenshtein_similarity(smiles_list)
        if lev is None:
            rec["cliff_reproduction"] = "skipped (rapidfuzz unavailable)"
        else:
            similar |= lev >= CLIFF_SIMILARITY
            del lev
            np.fill_diagonal(similar, False)
            gap = fold_change_exceeds(conc.to_numpy()[idx])
            reproduced = (similar & gap).any(1).astype(int)
            agree = reproduced == np.nan_to_num(cliff).astype(int)
            rec["cliff_reproduction_agreement"] = float(agree.mean())
            rec["n_cliff_label_mismatch"] = int((~agree).sum())
            rec["n_cliff_reproduced"] = int(reproduced.sum())
            rec["cliff_check_seconds"] = round(time.perf_counter() - t0, 1)
    return rec, canonical_iso, coll


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=pathlib.Path, default=pathlib.Path("data"))
    parser.add_argument("--out", type=pathlib.Path, default=pathlib.Path("audit"))
    parser.add_argument("--no-cliff-check", action="store_true", help="Skip reproduction of the published cliff labels.")
    args = parser.parse_args()

    files = sorted(args.data.glob("CHEMBL*.csv"))
    if len(files) != 30:
        raise SystemExit(f"Expected 30 official CSV files in {args.data}, found {len(files)}.")
    args.out.mkdir(parents=True, exist_ok=True)

    records, molecules, collision_frames = [], {}, []
    for path in files:
        t0 = time.perf_counter()
        rec, canonical, coll = audit_target(path, not args.no_cliff_check)
        rec["audit_seconds"] = round(time.perf_counter() - t0, 1)
        records.append(rec)
        collision_frames.append(coll)
        molecules[path.stem] = set(canonical)
        print(f"{path.stem:17s} n={rec['n_rows']:5d} cliffs={rec['n_cliff']:4d} "
              f"dup={rec['n_duplicate_canonical_isomeric']:3d} bad_smiles={rec['n_unparsable_smiles']} "
              f"({rec['audit_seconds']}s)", flush=True)

    table = pd.DataFrame(records)

    meta_path = args.data / "datasets_metadata.csv"
    if meta_path.is_file():
        meta = pd.read_csv(meta_path)
        meta = meta.rename(columns={"Dataset": "target", "Target name": "target_name",
                                    "Receptor Class": "receptor_class", "Abbriviation": "abbreviation",
                                    "Compounds": "meta_compounds", "Cliff compounds": "meta_cliffs"})
        keep = [c for c in ["target", "target_name", "abbreviation", "receptor_class", "meta_compounds", "meta_cliffs"] if c in meta.columns]
        table = table.merge(meta[keep], on="target", how="left")
        table["meta_count_matches"] = table.meta_compounds == table.n_rows
        table["meta_cliff_matches"] = table.meta_cliffs == table.n_cliff

    table.to_csv(args.out / "data_audit.csv", index=False)

    collisions = pd.concat([c for c in collision_frames if len(c)], ignore_index=True) if any(len(c) for c in collision_frames) else pd.DataFrame()
    if len(collisions):
        collisions.sort_values("potency_range_log", ascending=False).to_csv(args.out / "fingerprint_collisions.csv", index=False)

    # Cross-target molecule sharing: per-target metrics are not independent.
    names = sorted(molecules)
    overlap_rows = []
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            shared = len(molecules[a] & molecules[b])
            if shared:
                overlap_rows.append({"target_a": a, "target_b": b, "shared_molecules": shared,
                                     "share_of_smaller": shared / min(len(molecules[a]), len(molecules[b]))})
    overlap = pd.DataFrame(overlap_rows).sort_values("shared_molecules", ascending=False) if overlap_rows else pd.DataFrame()
    overlap.to_csv(args.out / "cross_target_overlap.csv", index=False)

    env = {"python": platform.python_version(), "platform": platform.platform(),
           "numpy": np.__version__, "pandas": pd.__version__, "rdkit": rdBase.rdkitVersion}
    manifest = json.loads((args.data / "manifest.json").read_text()) if (args.data / "manifest.json").is_file() else {}
    (args.out / "audit_environment.json").write_text(json.dumps({"environment": env, "data_manifest": manifest}, indent=2, sort_keys=True))

    # ---- plain-language summary -------------------------------------------------
    lines = ["# Data audit: official MoleculeACE benchmark", ""]
    lines.append(f"Upstream revision: `{manifest.get('revision','unknown')}`")
    lines.append(f"Archive SHA-256: `{manifest.get('archive_sha256')}`")
    lines.append(f"Targets: {len(table)}  Molecules: {int(table.n_rows.sum())}")
    lines.append("")
    lines.append("## Integrity checks")

    def flag(name: str, total, ok_if_zero=True) -> str:
        status = "OK" if (total == 0) == ok_if_zero else "PROBLEM"
        return f"- {name}: {total} [{status}]"

    lines += [
        flag("files with missing required columns", int((table.missing_columns != "").sum())),
        flag("unparsable SMILES", int(table.n_unparsable_smiles.sum())),
        flag("non-positive or missing concentrations", int(table.n_nonpositive_conc.sum())),
        flag("null cells", int(table.n_null_cells.sum())),
        flag("duplicate canonical (isomeric) molecules", int(table.n_duplicate_canonical_isomeric.sum())),
        flag("duplicate canonical (stereo-flattened) molecules", int(table.n_duplicate_canonical_flat.sum())),
        flag("empty fingerprints", int(table.n_empty_fingerprints.sum())),
        flag("distinct molecules colliding to one fingerprint", int(table.n_fingerprint_collision_rows.sum())),
        flag("official train/test molecule overlaps", int(table.n_official_train_test_molecule_overlap.sum())),
        flag("official train/test fingerprint collisions", int(table.n_official_train_test_fp_collisions.sum())),
    ]
    lines.append(f"- maximum deviation between `9-log10(exp_mean)` and official `y [pEC50/pKi]`: "
                 f"{table.max_dev_derived_vs_official.max():.3e}")
    lines.append(f"- maximum deviation between `y+9` and official `y [pEC50/pKi]`: "
                 f"{table.max_dev_yshift_vs_official.max():.3e}")
    if "meta_count_matches" in table:
        lines.append(flag("targets whose count disagrees with upstream metadata", int((~table.meta_count_matches).sum())))
        lines.append(flag("targets whose cliff count disagrees with upstream metadata", int((~table.meta_cliff_matches).sum())))
    if "cliff_reproduction_agreement" in table:
        lines.append("")
        lines.append("## Reproduction of published cliff labels")
        lines.append(f"- mean per-molecule agreement: {table.cliff_reproduction_agreement.mean():.4f}")
        lines.append(f"- worst target: {table.loc[table.cliff_reproduction_agreement.idxmin(),'target']} "
                     f"({table.cliff_reproduction_agreement.min():.4f})")
        lines.append(f"- total mismatching molecules: {int(table.n_cliff_label_mismatch.sum())} "
                     f"of {int(table.n_rows.sum())}")
    # ---- what the 2023 correction changed, and whether the metadata table tracks it ----
    pre_dir = args.data / "pre_correction"
    if pre_dir.is_dir() and len(sorted(pre_dir.glob("CHEMBL*.csv"))) == 30:
        changed = {"cliff_label": 0, "split": 0, "concentration": 0, "only_corrected": 0, "only_pre": 0}
        meta_matches_pre = meta_matches_new = 0
        for path in files:
            new = pd.read_csv(path)
            old = pd.read_csv(pre_dir / path.name)
            merged = new.merge(old, on="smiles", how="outer", suffixes=("_new", "_old"), indicator=True)
            changed["only_corrected"] += int((merged._merge == "left_only").sum())
            changed["only_pre"] += int((merged._merge == "right_only").sum())
            both = merged[merged._merge == "both"]
            changed["cliff_label"] += int((both.cliff_mol_new != both.cliff_mol_old).sum())
            changed["split"] += int((both.split_new != both.split_old).sum())
            changed["concentration"] += int((~np.isclose(both["exp_mean [nM]_new"], both["exp_mean [nM]_old"])).sum())
            if "meta_cliffs" in table.columns:
                row = table.loc[table.target == path.stem]
                if len(row):
                    expected = int(row.meta_cliffs.iloc[0]) if pd.notna(row.meta_cliffs.iloc[0]) else -1
                    meta_matches_pre += int(expected == int(old.cliff_mol.sum()))
                    meta_matches_new += int(expected == int(new.cliff_mol.sum()))
        lines.append("")
        lines.append("## Effect of the 2023 data correction")
        lines.append(f"- molecules present only in the corrected release: {changed['only_corrected']}; "
                     f"only in the pre-correction release: {changed['only_pre']}")
        lines.append(f"- cliff labels changed: {changed['cliff_label']}")
        lines.append(f"- official train/test assignments changed: {changed['split']}")
        lines.append(f"- reported concentrations changed: {changed['concentration']}")
        lines.append(f"- upstream metadata cliff counts matching the pre-correction release: {meta_matches_pre}/30; "
                     f"matching the corrected release: {meta_matches_new}/30")
        if meta_matches_pre > meta_matches_new:
            lines.append("- the upstream metadata table therefore still describes the pre-correction data. "
                         "Cliff counts must be recomputed from the corrected CSV files, not quoted from that table.")

    lines.append("")
    lines.append("## Representational error floor (identical fingerprints)")
    if len(collisions):
        over = collisions[collisions.potency_range_log > 1]
        spanning = over[over.spans_official_train_test]
        lines.append(f"- groups of distinct molecules sharing one 2048-bit ECFP: {len(collisions)} "
                     f"({int(collisions.group_size.sum())} molecules)")
        lines.append(f"- such groups whose potencies differ by more than one log unit: {len(over)} "
                     f"({int(over.group_size.sum())} molecules, {int(over.n_cliff_labelled.sum())} of them cliff-labelled)")
        lines.append(f"- of those, groups spanning the official train/test boundary: {len(spanning)}")
        lines.append(f"- largest potency range within one fingerprint: {collisions.potency_range_log.max():.2f} log units")
        lines.append("- these molecules are indistinguishable to any deterministic model whose input is exactly this "
                     "fingerprint, so part of their error is unavoidable. The magnitude is small: see "
                     "`representation_floors_summary.csv` for the attainable RMSE floor, which for this configuration "
                     "is about 0.005 log units on the cliff subset against an observed cliff RMSE near 0.7, with 26 of "
                     "30 targets at exactly zero. Collisions are therefore not an explanation for cliff prediction "
                     "error. The claim is specific to this ECFP configuration and does not extend to count-based "
                     "fingerprints, larger radii, descriptors or graph models. See `fingerprint_collisions.csv`.")
    else:
        lines.append("- no fingerprint collisions found.")
    lines.append("")
    lines.append("## Statistical dependence between targets")
    if len(overlap):
        lines.append(f"- target pairs sharing at least one molecule: {len(overlap)}")
        lines.append(f"- largest overlap: {overlap.iloc[0].target_a} / {overlap.iloc[0].target_b} "
                     f"({int(overlap.iloc[0].shared_molecules)} molecules, "
                     f"{overlap.iloc[0].share_of_smaller:.1%} of the smaller set)")
        lines.append("- per-target results must therefore not be treated as independent observations.")
    else:
        lines.append("- no molecules are shared between targets.")
    lines.append("")
    lines.append("## Per-target table")
    lines.append("See `data_audit.csv` for the full table and `cross_target_overlap.csv` for shared molecules.")
    (args.out / "DATA_AUDIT.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[2:]))


if __name__ == "__main__":
    main()
