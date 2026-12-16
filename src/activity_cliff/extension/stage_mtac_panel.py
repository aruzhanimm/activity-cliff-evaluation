"""Stage the MTAC panel so the project's existing entry points can read it unchanged,
and measure the target dependence the across-target intervals have to respect.

The deposited files already carry MoleculeACE's column layout, so no values are
altered here. Two things are produced:

  $MTAC_PANEL/<target>_Ki.csv
      a byte-faithful copy under a name `common.load_target` and the result-directory
      conventions accept, with the `y [pEC50/pKi]` column the audit scripts expect
      added as 9 - log10(Ki/nM).  Nothing else changes; the check below asserts that
      every pre-existing column round-trips identically.

  results/extension/mtac_cross_target_overlap.csv
      shared molecules between every pair of panel targets, as a share of the smaller
      compound set, in the format `cluster_statistics.build_clusters` consumes.  The
      MoleculeACE panel needed twelve clusters for thirty targets; the panel used here
      is kinase-heavy and has to be measured, not assumed.

  results/extension/mtac_target_clusters.csv
      the resulting clusters at the project's 0.10 threshold.

Run:
  python -m activity_cliff.extension.stage_mtac_panel \
      --mtac $MTAC_RAW --out $MTAC_PANEL \
      --tables results/extension
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import sys
import time

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

from activity_cliff.cluster_statistics import build_clusters

RDLogger.DisableLog("rdApp.*")

# Every MTAC target is an inhibition constant, so the endpoint suffix is Ki throughout.
ENDPOINT = "Ki"


def sha256(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mtac", required=True, type=pathlib.Path)
    ap.add_argument("--out", required=True, type=pathlib.Path)
    ap.add_argument("--tables", required=True, type=pathlib.Path)
    ap.add_argument("--threshold", type=float, default=0.10)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    args.tables.mkdir(parents=True, exist_ok=True)

    manifest, molecules = [], {}
    for path in sorted((args.mtac / "Data").glob("*_prepared.csv")):
        name = path.name.replace("_prepared.csv", "")
        target = f"{name}_{ENDPOINT}"
        raw = pd.read_csv(path)
        conc = pd.to_numeric(raw["exp_mean [nM]"], errors="raise")
        if not (conc > 0).all():
            raise SystemExit(f"{path}: non-positive activity")
        out = raw.copy()
        out["y [pEC50/pKi]"] = 9.0 - np.log10(conc)
        dest = args.out / f"{target}.csv"
        out.to_csv(dest, index=False)

        # The copy must not have perturbed anything that was already there.
        back = pd.read_csv(dest)
        for col in raw.columns:
            if raw[col].dtype.kind in "if":
                assert np.allclose(back[col], raw[col], rtol=0, atol=0, equal_nan=True), col
            else:
                assert (back[col].astype(str) == raw[col].astype(str)).all(), col

        mols = [Chem.MolFromSmiles(s) for s in raw.smiles]
        assert all(m is not None for m in mols), f"{path}: unparsable SMILES"
        molecules[target] = {Chem.MolToSmiles(m, isomericSmiles=True) for m in mols}
        manifest.append({
            "target": target, "source_file": path.name,
            "n_rows": len(raw), "n_train": int((raw.split == "train").sum()),
            "n_test": int((raw.split == "test").sum()),
            "n_cliff": int(pd.to_numeric(raw.cliff_mol).sum()),
            "source_sha256": sha256(path), "staged_sha256": sha256(dest),
        })
        print(f"  staged {target:<28} n={len(raw):>5}", flush=True)

    pd.DataFrame(manifest).to_csv(args.tables / "mtac_panel_manifest.csv", index=False)

    targets = sorted(molecules)
    rows = []
    for i, a in enumerate(targets):
        for b in targets[i + 1:]:
            shared = len(molecules[a] & molecules[b])
            if shared:
                rows.append({"target_a": a, "target_b": b, "shared_molecules": shared,
                             "share_of_smaller": shared / min(len(molecules[a]), len(molecules[b]))})
    overlap = pd.DataFrame(rows).sort_values("shared_molecules", ascending=False)
    overlap_path = args.tables / "mtac_cross_target_overlap.csv"
    overlap.to_csv(overlap_path, index=False)

    clusters = build_clusters(overlap_path, targets, threshold=args.threshold)
    pd.DataFrame({"target": list(clusters), "cluster": [clusters[t] for t in clusters]}).to_csv(
        args.tables / "mtac_target_clusters.csv", index=False)

    n_clusters = len(set(clusters.values()))
    sizes = pd.Series(list(clusters.values())).value_counts()
    print()
    print(f"pairs sharing at least one molecule: {len(overlap)} of {len(targets)*(len(targets)-1)//2}")
    if len(overlap):
        top = overlap.iloc[0]
        print(f"largest overlap: {top.target_a} / {top.target_b} "
              f"{int(top.shared_molecules)} molecules ({top.share_of_smaller:.1%} of the smaller set)")
    print(f"clusters at threshold {args.threshold}: {n_clusters} for {len(targets)} targets")
    print(sizes.to_string())
    (args.tables / "mtac_panel_environment.json").write_text(json.dumps({
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "n_targets": len(targets), "n_clusters": n_clusters,
        "cluster_threshold": args.threshold,
        "cluster_sizes": sizes.to_dict(),
    }, indent=2, default=str))


if __name__ == "__main__":
    main()
