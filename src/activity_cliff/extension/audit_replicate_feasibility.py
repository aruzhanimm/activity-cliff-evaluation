"""Is there enough genuinely independent repeated measurement to test the selection
mechanism directly?  Sizing only -- no hypothesis is evaluated here.

The selection account says the activity-cliff subset is inflated because membership
is conditioned on the same noisy label the error is measured against.  The decisive
test needs two *independent* measurements of the same compound-target potency: define
membership from one, measure error against the other.  Whether that test can be run at
all is a property of the data, so it is settled before the protocol is frozen.

The project's earlier noise work (`external_noise_validation.py`) found that roughly
nine in ten cross-document pairs in ChEMBL carry bit-identical values -- one
measurement deposited repeatedly, not a replicate.  This script quantifies what
survives a stricter independence filter, at several strictness levels, and reports the
resulting sample sizes per target.  It writes no estimate of any effect.

Independence levels, from weakest to strongest:
  L0  two or more measurements of the compound, any provenance
  L1  ... from two or more distinct ChEMBL documents
  L2  ... from two or more distinct documents AND two or more distinct assays
  L3  ... L2 and at least one pair that is not bit-identical
  L4  ... L2, with every within-document group collapsed to its median first, and
          the surviving pair set stripped of exact ties

Outputs (results/extension/):
  replicate_feasibility_per_target.csv
  replicate_feasibility_summary.json

Run:
  python -m activity_cliff.extension.audit_replicate_feasibility \
      --cache analysis/chembl_cache --bench data --out results/extension
"""
from __future__ import annotations

import argparse
import json
import pathlib
import time

import numpy as np
import pandas as pd

TIE = 1e-9


def per_target(path: pathlib.Path) -> dict:
    d = pd.read_csv(path)
    rec = {"target": path.stem, "n_activity_rows": len(d)}
    d = d[d.relation.isin(["=", None, ""]) | d.relation.isna()]
    d["pchembl"] = pd.to_numeric(d.pchembl, errors="coerce")
    d = d.dropna(subset=["pchembl", "molecule", "document"])
    rec["n_rows_usable"] = len(d)
    rec["n_molecules"] = int(d.molecule.nunique())
    if d.empty:
        return rec

    grp = d.groupby("molecule")
    n_meas = grp.pchembl.size()
    n_doc = grp.document.nunique()
    n_assay = grp.assay.nunique()

    rec["L0_molecules_2plus_measurements"] = int((n_meas >= 2).sum())
    rec["L1_molecules_2plus_documents"] = int((n_doc >= 2).sum())
    rec["L2_molecules_2plus_docs_and_assays"] = int(((n_doc >= 2) & (n_assay >= 2)).sum())

    l2 = n_doc[(n_doc >= 2) & (n_assay >= 2)].index
    sub = d[d.molecule.isin(l2)]

    # L3: at least one non-identical pair among the raw measurements.
    spread = sub.groupby("molecule").pchembl.agg(lambda x: float(np.ptp(x)))
    rec["L3_molecules_with_non_identical_pair"] = int((spread > TIE).sum())

    # L4: collapse each (molecule, document) to its median, then require two or more
    # surviving distinct-document values that are not all tied.
    med = sub.groupby(["molecule", "document"], as_index=False).pchembl.median()
    counts = med.groupby("molecule").pchembl.size()
    keep = counts[counts >= 2].index
    med = med[med.molecule.isin(keep)]
    diffs, kept = [], []
    for mol, g in med.groupby("molecule"):
        v = g.pchembl.to_numpy()
        pairs = [v[i] - v[j] for i in range(len(v)) for j in range(i + 1, len(v))]
        if any(abs(p) > TIE for p in pairs):
            kept.append(mol)
            diffs.extend(pairs)
    rec["L4_molecules_independent_after_collapse"] = len(kept)
    diffs = np.asarray(diffs, dtype=float)
    rec["L4_n_pairs"] = int(len(diffs))
    rec["L4_exact_tie_share_of_pairs"] = float(np.mean(np.abs(diffs) < TIE)) if len(diffs) else float("nan")
    # Reported for sizing only: the spread a two-measurement design would see.
    rec["L4_pair_difference_sd"] = float(np.std(diffs, ddof=1)) if len(diffs) > 1 else float("nan")
    rec["L4_molecule_ids"] = ";".join(sorted(kept)) if len(kept) <= 20000 else ""
    return rec


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True, type=pathlib.Path)
    ap.add_argument("--bench", required=True, type=pathlib.Path)
    ap.add_argument("--out", required=True, type=pathlib.Path)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    rows = []
    for path in sorted(args.cache.glob("CHEMBL*.csv")):
        rec = per_target(path)
        rows.append(rec)
        print(f"  {rec['target']:<18} mols={rec.get('n_molecules',0):>6} "
              f"L1={rec.get('L1_molecules_2plus_documents',0):>5} "
              f"L2={rec.get('L2_molecules_2plus_docs_and_assays',0):>5} "
              f"L3={rec.get('L3_molecules_with_non_identical_pair',0):>5} "
              f"L4={rec.get('L4_molecules_independent_after_collapse',0):>5}", flush=True)
    frame = pd.DataFrame(rows)
    ids = frame.pop("L4_molecule_ids")
    frame.to_csv(args.out / "replicate_feasibility_per_target.csv", index=False)
    pd.DataFrame({"target": frame.target, "L4_molecule_ids": ids}).to_csv(
        args.out / "replicate_feasibility_molecule_ids.csv", index=False)

    summary = {
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "n_targets": len(frame),
        "totals": {c: (int(frame[c].sum()) if frame[c].dtype.kind in "if" else None)
                   for c in ["n_molecules", "L0_molecules_2plus_measurements",
                             "L1_molecules_2plus_documents",
                             "L2_molecules_2plus_docs_and_assays",
                             "L3_molecules_with_non_identical_pair",
                             "L4_molecules_independent_after_collapse", "L4_n_pairs"]},
        "targets_with_L4_at_least_30": int((frame.L4_molecules_independent_after_collapse >= 30).sum()),
        "targets_with_L4_at_least_100": int((frame.L4_molecules_independent_after_collapse >= 100).sum()),
    }
    (args.out / "replicate_feasibility_summary.json").write_text(json.dumps(summary, indent=2))
    print()
    print(json.dumps(summary["totals"], indent=2))
    print("targets with >=30 independent replicate molecules:",
          summary["targets_with_L4_at_least_30"], "of", len(frame))
    print("targets with >=100:", summary["targets_with_L4_at_least_100"])


if __name__ == "__main__":
    main()
