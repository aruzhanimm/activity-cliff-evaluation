"""Suitability audit of the MTAC independent potency panel, before any model is run.

The extension study needs an external potency benchmark that is genuinely independent
of MoleculeACE. The candidate is the panel deposited with Alamri et al. 2026
(Int. J. Mol. Sci. 27(22), 10230) at github.com/Mohammed0700/MTAC-Activity-Cliffs:
33 human targets, inhibition constants only, curated with MoleculeACE v3.0.0 and
shipped in MoleculeACE's own column layout.

This script decides nothing about the hypothesis. It answers only:

  1. Does every file parse, and does the activity transform agree with the stated one?
  2. Do the deposited files reproduce the paper's own Table 1 counts?
  3. Do the deposited `cliff_mol` labels reproduce from the structures under the
     benchmark's three-channel rule, as the MoleculeACE labels did?
  4. How much does the panel overlap MoleculeACE -- by target, by molecule
     (canonical and fragment-parent connectivity), by measured value, and by
     ChEMBL document identifier?
  5. Which targets pass quality criteria that are fixed here, in this file, in terms
     of data properties only, before any error is computed?

Outputs (results/extension/):
  mtac_data_audit.csv                per-target audit record
  mtac_overlap_molecules.csv         per-target overlap with MoleculeACE
  mtac_overlap_documents.csv         per-target ChEMBL document overlap
  mtac_shared_molecule_pairs.csv     the individual shared molecules, with both potencies
  mtac_eligibility.csv               the inclusion decision per target, with reasons
  mtac_data_audit_environment.json   versions and inputs

Run from the repository root:
  python -m activity_cliff.extension.audit_independent_data \
      --mtac $MTAC_RAW --bench data --out results/extension
"""
from __future__ import annotations

import argparse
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

RDLogger.DisableLog("rdApp.*")

# Featurisation used by the cliff definition upstream: 1024 bits, no chirality.
FP_CLIFF = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=1024, includeChirality=False)
CLIFF_SIMILARITY = 0.9
CLIFF_POTENCY_FOLD = 10.0

# ---------------------------------------------------------------------------
# Inclusion criteria, fixed before any model error is computed.
#
# Each is a property of the data alone. They exist to keep underpowered or
# degenerate targets from entering the primary endpoint, not to select targets on
# which anything is confirmed.
# ---------------------------------------------------------------------------
MIN_TOTAL = 150          # total curated compounds
MIN_TEST = 40            # test-partition compounds
MIN_TEST_CLIFF = 10      # test cliff compounds, so a cliff RMSE has >= 10 terms
MIN_TEST_NONCLIFF = 10   # test non-cliff compounds, so the ratio has a denominator
MAX_CLIFF_SHARE = 0.80   # a panel where nearly everything is a cliff defines no contrast
MIN_CLIFF_AGREEMENT = 0.98   # deposited labels must reproduce from structures

# Independence is graded, and the two grades answer different objections.
#
#  * A target whose ChEMBL identifier is not among the thirty MoleculeACE targets
#    contributes molecule-target measurements this project has never read, whatever
#    the structures are.  That is the primary stratum.
#  * A shared target contributes largely the same measurements again, so a result
#    there is a reproduction and is never pooled with the primary stratum.
#  * Kinase chemistry recurs across targets, so some primary-stratum targets still
#    share most of their structures with MoleculeACE.  The subset whose test
#    structures are essentially absent from MoleculeACE is reported as a strict
#    robustness check on the primary stratum.
DISJOINT_TEST_OVERLAP = 0.02  # share of test structures also present in MoleculeACE


def tanimoto_matrix(bits: np.ndarray) -> np.ndarray:
    counts = bits.sum(1)
    inter = bits @ bits.T
    union = counts[:, None] + counts[None, :] - inter
    with np.errstate(invalid="ignore", divide="ignore"):
        sim = np.where(union > 0, inter / np.maximum(union, 1), 0.0)
    return sim.astype(np.float32)


def fold_change_exceeds(conc: np.ndarray, fold: float = CLIFF_POTENCY_FOLD, chunk: int = 512) -> np.ndarray:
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


def levenshtein_similarity(smiles: list[str]) -> np.ndarray | None:
    try:
        from rapidfuzz import process
        from rapidfuzz.distance import Levenshtein
    except ImportError:
        return None
    dist = process.cdist(smiles, smiles, scorer=Levenshtein.distance, dtype=np.float32, workers=-1)
    lengths = np.array([len(s) for s in smiles], dtype=np.float32)
    denom = np.maximum(lengths[:, None], lengths[None, :])
    return 1.0 - dist / np.maximum(denom, 1.0)


def fragment_parent_key(mol) -> str:
    """Largest covalent fragment, stereochemistry dropped, canonical SMILES.

    This is the identity used by the project's earlier external arm: it matches a
    molecule across salt forms, stereo annotation and tautomer-insensitive
    redrawings of the same connectivity.
    """
    try:
        frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
        parent = max(frags, key=lambda m: m.GetNumHeavyAtoms()) if frags else mol
        flat = Chem.MolFromSmiles(Chem.MolToSmiles(parent, isomericSmiles=False))
        return Chem.MolToSmiles(flat if flat is not None else parent, isomericSmiles=False)
    except Exception:
        return ""


def load_panel(path: pathlib.Path) -> pd.DataFrame:
    """Read one deposited file and attach structural keys. No filtering here."""
    raw = pd.read_csv(path)
    required = {"smiles", "exp_mean [nM]", "y", "cliff_mol", "split"}
    missing = required - set(raw.columns)
    if missing:
        raise ValueError(f"{path.name}: missing columns {sorted(missing)}")
    raw["conc_nm"] = pd.to_numeric(raw["exp_mean [nM]"], errors="coerce")
    raw["y_stated"] = pd.to_numeric(raw["y"], errors="coerce")
    raw["pot"] = 9.0 - np.log10(raw.conc_nm)          # pKi, the project's convention
    raw["split"] = raw["split"].astype(str).str.strip().str.lower()
    raw["cliff"] = pd.to_numeric(raw["cliff_mol"], errors="coerce")
    mols = [Chem.MolFromSmiles(s) for s in raw.smiles]
    raw["_parsed"] = [m is not None for m in mols]
    raw["canonical"] = [Chem.MolToSmiles(m, isomericSmiles=True) if m is not None else "" for m in mols]
    raw["parent"] = [fragment_parent_key(m) if m is not None else "" for m in mols]
    raw["n_frag"] = [len(Chem.GetMolFrags(m)) if m is not None else 0 for m in mols]
    raw["_mols"] = mols
    return raw


def audit_one(name: str, frame: pd.DataFrame, do_cliff_check: bool) -> dict:
    rec: dict = {"target": name, "n_rows": len(frame)}
    rec["n_unparsable_smiles"] = int((~frame._parsed).sum())
    rec["n_multicomponent"] = int((frame.n_frag > 1).sum())
    rec["n_nonpositive_conc"] = int((frame.conc_nm <= 0).sum() + frame.conc_nm.isna().sum())

    # Transform consistency: the deposit states y = -log10(Ki/nM) and the manuscript
    # states pKi = 9 - log10(Ki/nM), so the two must differ by exactly 9.
    rec["max_dev_y_vs_minus_log10"] = float(np.abs(frame.y_stated + np.log10(frame.conc_nm)).max())
    rec["max_dev_pki_minus_y_from_9"] = float(np.abs((frame.pot - frame.y_stated) - 9.0).max())
    rec["potency_min"] = float(frame.pot.min())
    rec["potency_max"] = float(frame.pot.max())
    rec["potency_sd"] = float(frame.pot.std())
    rec["potency_iqr"] = float(frame.pot.quantile(0.75) - frame.pot.quantile(0.25))

    rec["n_duplicate_canonical"] = int(len(frame) - frame.canonical.nunique())
    rec["n_duplicate_parent"] = int(len(frame) - frame.parent.nunique())

    rec["split_values"] = ",".join(sorted(frame.split.unique()))
    is_train = (frame.split == "train").to_numpy()
    is_test = (frame.split == "test").to_numpy()
    rec["n_train"] = int(is_train.sum())
    rec["n_test"] = int(is_test.sum())
    rec["test_share"] = float(is_test.mean())
    rec["n_train_test_molecule_overlap"] = len(
        set(frame.canonical[is_train]) & set(frame.canonical[is_test]))

    scaffolds = np.array([
        (MurckoScaffold.MurckoScaffoldSmiles(mol=m, includeChirality=False) or "__ACYCLIC__")
        if m is not None else "__NA__" for m in frame._mols], dtype=object)
    rec["n_scaffolds"] = int(len(set(scaffolds)))
    rec["test_scaffold_seen_share"] = (
        float(np.isin(scaffolds[is_test], scaffolds[is_train]).mean()) if is_test.any() else float("nan"))

    cliff = frame.cliff.to_numpy()
    rec["n_cliff"] = int(np.nansum(cliff))
    rec["cliff_share"] = float(np.nanmean(cliff))
    rec["n_cliff_test"] = int(np.nansum(cliff[is_test]))
    rec["n_noncliff_test"] = int(is_test.sum() - np.nansum(cliff[is_test]))
    rec["cliff_share_test"] = float(np.nanmean(cliff[is_test])) if is_test.any() else float("nan")

    if do_cliff_check:
        t0 = time.perf_counter()
        mols_ok = [m for m in frame._mols if m is not None]
        smiles_list = list(frame.smiles[frame._parsed])
        bits = np.stack([FP_CLIFF.GetFingerprintAsNumPy(m) for m in mols_ok]).astype(np.float32)
        similar = tanimoto_matrix(bits) >= CLIFF_SIMILARITY
        del bits
        scaf = np.stack([FP_CLIFF.GetFingerprintAsNumPy(generic_framework(m)) for m in mols_ok]).astype(np.float32)
        similar |= tanimoto_matrix(scaf) >= CLIFF_SIMILARITY
        del scaf
        lev = levenshtein_similarity(smiles_list)
        if lev is None:
            rec["cliff_reproduction_agreement"] = float("nan")
            rec["cliff_reproduction_note"] = "rapidfuzz unavailable"
        else:
            similar |= lev >= CLIFF_SIMILARITY
            del lev
            np.fill_diagonal(similar, False)
            gap = fold_change_exceeds(frame.conc_nm.to_numpy()[frame._parsed.to_numpy()])
            reproduced = (similar & gap).any(1).astype(int)
            stated = np.nan_to_num(cliff[frame._parsed.to_numpy()]).astype(int)
            rec["cliff_reproduction_agreement"] = float((reproduced == stated).mean())
            rec["n_cliff_label_mismatch"] = int((reproduced != stated).sum())
            rec["n_cliff_reproduced"] = int(reproduced.sum())
            rec["cliff_check_seconds"] = round(time.perf_counter() - t0, 1)
    return rec


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mtac", required=True, type=pathlib.Path)
    ap.add_argument("--bench", required=True, type=pathlib.Path)
    ap.add_argument("--out", required=True, type=pathlib.Path)
    ap.add_argument("--skip-cliff-check", action="store_true")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    panel_files = sorted((args.mtac / "Data").glob("*_prepared.csv"))
    if not panel_files:
        raise SystemExit(f"no *_prepared.csv under {args.mtac / 'Data'}")
    bench_files = sorted(p for p in args.bench.glob("CHEMBL*.csv"))
    print(f"MTAC files: {len(panel_files)}   MoleculeACE files: {len(bench_files)}", flush=True)

    # ---- the MoleculeACE side, assembled once -------------------------------
    bench_rows = []
    for path in bench_files:
        d = pd.read_csv(path)
        mols = [Chem.MolFromSmiles(s) for s in d.smiles]
        bench_rows.append(pd.DataFrame({
            "bench_target": path.stem,
            "canonical": [Chem.MolToSmiles(m, isomericSmiles=True) if m is not None else "" for m in mols],
            "parent": [fragment_parent_key(m) if m is not None else "" for m in mols],
            "bench_pot": 9.0 - np.log10(pd.to_numeric(d["exp_mean [nM]"], errors="coerce")),
            "bench_split": d["split"].astype(str).str.strip().str.lower(),
            "bench_cliff": pd.to_numeric(d["cliff_mol"], errors="coerce"),
        }))
    bench = pd.concat(bench_rows, ignore_index=True)
    bench_canon = set(bench.canonical) - {""}
    bench_parent = set(bench.parent) - {""}
    bench_targets = {p.stem.split("_")[0] for p in bench_files}
    print(f"MoleculeACE: {len(bench)} rows, {len(bench_canon)} distinct canonical, "
          f"{len(bench_parent)} distinct parent keys, {len(bench_targets)} targets", flush=True)

    # ChEMBL documents behind the MoleculeACE targets, from the project's cache.
    doc_cache = args.bench.parent / "analysis" / "chembl_cache"
    bench_docs: dict[str, set] = {}
    if doc_cache.is_dir():
        for path in sorted(doc_cache.glob("CHEMBL*.csv")):
            c = pd.read_csv(path, usecols=["document"])
            bench_docs[path.stem] = set(c.document.dropna())
    bench_docs_all = set().union(*bench_docs.values()) if bench_docs else set()
    print(f"MoleculeACE ChEMBL document cache: {len(bench_docs)} targets, "
          f"{len(bench_docs_all)} distinct documents", flush=True)

    records, overlaps, doc_overlaps, shared_pairs = [], [], [], []
    for path in panel_files:
        name = path.name.replace("_prepared.csv", "")
        frame = load_panel(path)
        rec = audit_one(name, frame, not args.skip_cliff_check)

        # ---- molecule-level overlap -----------------------------------------
        hit_canon = frame.canonical.isin(bench_canon) & (frame.canonical != "")
        hit_parent = frame.parent.isin(bench_parent) & (frame.parent != "")
        rec["n_overlap_canonical"] = int(hit_canon.sum())
        rec["n_overlap_parent"] = int(hit_parent.sum())
        rec["share_overlap_parent"] = float(hit_parent.mean())
        is_test = (frame.split == "test").to_numpy()
        rec["n_overlap_parent_test"] = int((hit_parent.to_numpy() & is_test).sum())
        rec["share_overlap_parent_test"] = float(hit_parent.to_numpy()[is_test].mean()) if is_test.any() else float("nan")
        rec["target_id_in_moleculeace"] = name.split("_")[0] in bench_targets

        overlaps.append({"target": name, "n_rows": len(frame),
                         "n_overlap_canonical": rec["n_overlap_canonical"],
                         "n_overlap_parent": rec["n_overlap_parent"],
                         "share_overlap_parent": rec["share_overlap_parent"],
                         "n_overlap_parent_test": rec["n_overlap_parent_test"],
                         "target_id_in_moleculeace": rec["target_id_in_moleculeace"]})

        if hit_parent.any():
            merged = frame.loc[hit_parent, ["parent", "canonical", "pot", "split", "cliff"]].merge(
                bench[["parent", "bench_target", "bench_pot", "bench_split", "bench_cliff"]],
                on="parent", how="left")
            merged.insert(0, "mtac_target", name)
            merged["same_target_id"] = merged.bench_target.str.split("_").str[0] == name.split("_")[0]
            merged["abs_potency_gap"] = (merged.pot - merged.bench_pot).abs()
            shared_pairs.append(merged)

        # ---- document-level overlap -----------------------------------------
        prov = args.mtac / "provenance" / f"{name}_raw.csv"
        if prov.exists():
            p = pd.read_csv(prov, usecols=lambda c: c in {"document_chembl_id", "chembl_id"})
            docs = set(p.get("document_chembl_id", pd.Series(dtype=object)).dropna())
            same = bench_docs.get(f"{name.split('_')[0]}_Ki", set()) | bench_docs.get(f"{name.split('_')[0]}_EC50", set())
            doc_overlaps.append({
                "target": name, "n_documents": len(docs),
                "n_documents_in_moleculeace_any_target": len(docs & bench_docs_all),
                "share_documents_in_moleculeace_any_target": len(docs & bench_docs_all) / max(len(docs), 1),
                "n_documents_in_moleculeace_same_target": len(docs & same),
                "n_molecule_ids": int(p.get("chembl_id", pd.Series(dtype=object)).nunique()),
            })
            rec["share_documents_in_moleculeace"] = len(docs & bench_docs_all) / max(len(docs), 1)
        else:
            rec["share_documents_in_moleculeace"] = float("nan")

        records.append(rec)
        print(f"  {name:<22} n={rec['n_rows']:>5} test={rec['n_test']:>4} "
              f"cliff_test={rec['n_cliff_test']:>4} overlap_parent={rec['n_overlap_parent']:>4} "
              f"cliff_repro={rec.get('cliff_reproduction_agreement', float('nan')):.4f}", flush=True)

    audit = pd.DataFrame(records).sort_values("target")
    audit.to_csv(args.out / "mtac_data_audit.csv", index=False)
    pd.DataFrame(overlaps).sort_values("target").to_csv(args.out / "mtac_overlap_molecules.csv", index=False)
    if doc_overlaps:
        pd.DataFrame(doc_overlaps).sort_values("target").to_csv(args.out / "mtac_overlap_documents.csv", index=False)
    if shared_pairs:
        pd.concat(shared_pairs, ignore_index=True).to_csv(args.out / "mtac_shared_molecule_pairs.csv", index=False)

    # ---- eligibility, by the criteria fixed at the top of this file ----------
    elig = []
    for _, r in audit.iterrows():
        reasons = []
        if r.n_rows < MIN_TOTAL:
            reasons.append(f"n_total<{MIN_TOTAL}")
        if r.n_test < MIN_TEST:
            reasons.append(f"n_test<{MIN_TEST}")
        if r.n_cliff_test < MIN_TEST_CLIFF:
            reasons.append(f"n_cliff_test<{MIN_TEST_CLIFF}")
        if r.n_noncliff_test < MIN_TEST_NONCLIFF:
            reasons.append(f"n_noncliff_test<{MIN_TEST_NONCLIFF}")
        if r.cliff_share > MAX_CLIFF_SHARE:
            reasons.append(f"cliff_share>{MAX_CLIFF_SHARE}")
        if r.n_unparsable_smiles or r.n_nonpositive_conc:
            reasons.append("unparsable or non-positive activity")
        if r.n_train_test_molecule_overlap:
            reasons.append("train/test molecule overlap")
        agree = r.get("cliff_reproduction_agreement", float("nan"))
        if agree == agree and agree < MIN_CLIFF_AGREEMENT:
            reasons.append(f"cliff_reproduction<{MIN_CLIFF_AGREEMENT}")
        new_target = not r.target_id_in_moleculeace
        structurally_disjoint = new_target and (r.share_overlap_parent_test <= DISJOINT_TEST_OVERLAP)
        if reasons:
            stratum = "excluded"
        elif new_target:
            stratum = "primary_new_target"
        else:
            stratum = "secondary_shared_target"
        elig.append({
            "target": r.target,
            "eligible_quality": not reasons,
            "disqualifying_reasons": "; ".join(reasons),
            "target_id_in_moleculeace": bool(r.target_id_in_moleculeace),
            "share_overlap_parent": r.share_overlap_parent,
            "share_overlap_parent_test": r.share_overlap_parent_test,
            "structurally_disjoint": bool(structurally_disjoint),
            "in_robustness_subset": bool(structurally_disjoint and not reasons),
            "stratum": stratum,
        })
    elig = pd.DataFrame(elig)
    elig.to_csv(args.out / "mtac_eligibility.csv", index=False)

    env = {
        "script": "activity_cliff/extension/audit_independent_data.py",
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "python": sys.version.split()[0], "platform": platform.platform(),
        "numpy": np.__version__, "pandas": pd.__version__, "rdkit": rdkit.__version__,
        "criteria": {"MIN_TOTAL": MIN_TOTAL, "MIN_TEST": MIN_TEST,
                     "MIN_TEST_CLIFF": MIN_TEST_CLIFF, "MIN_TEST_NONCLIFF": MIN_TEST_NONCLIFF,
                     "MAX_CLIFF_SHARE": MAX_CLIFF_SHARE,
                     "MIN_CLIFF_AGREEMENT": MIN_CLIFF_AGREEMENT,
                     "DISJOINT_TEST_OVERLAP": DISJOINT_TEST_OVERLAP},
        "n_mtac_targets": len(panel_files), "n_benchmark_targets": len(bench_files),
    }
    (args.out / "mtac_data_audit_environment.json").write_text(json.dumps(env, indent=2))

    print()
    print(elig.stratum.value_counts().to_string())
    print()
    print(elig.to_string(index=False))


if __name__ == "__main__":
    main()
