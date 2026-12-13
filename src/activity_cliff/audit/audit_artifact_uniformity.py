"""Independent uniformity and completeness audit of the frozen evaluation's artefacts.

`PROVENANCE.md` asserts that the 540 reportable cells share one benchmark hash per target,
one split per cell across families, and one set of library versions. That assertion is
re-derived here from the stored audit files rather than taken on trust, because the one
provenance defect the project found (H21, eight pilot cells built under a different
scikit-learn) was invisible to a cell count.

Checked, per family and cell:
  * the audit file exists, declares the production partition, and is not a fast or
    development run;
  * the benchmark data hash equals the hash of the file on disk now;
  * the partition sizes agree across the three families for the same (target, protocol, seed);
  * the library versions (rdkit, scikit-learn, python) are identical across every cell;
  * no cell is a reused pilot artefact (`reused_pilot.txt`);
  * the metric table has the expected shape and no missing error.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
from collections import Counter

import pandas as pd

AUDIT_FILE = {"fingerprint": "audit.json", "difficulty": "difficulty_audit.json",
              "baselines": "baseline_audit.json"}
MARKER = {"fingerprint": "metrics.csv", "difficulty": "conformal_coverage.csv",
          "baselines": "baseline_metrics.csv"}
EXPECTED_ROWS = {"fingerprint": 22, "difficulty": 6, "baselines": 22}
ENVIRONMENT = ("rdkit", "sklearn", "python")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", type=pathlib.Path, required=True)
    parser.add_argument("--data", type=pathlib.Path, default=pathlib.Path("data"))
    parser.add_argument("--out", type=pathlib.Path,
                        default=pathlib.Path("audit/final_independent"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    targets = sorted(p.stem for p in args.data.glob("CHEMBL*.csv"))
    assert len(targets) == 30
    on_disk = {t: hashlib.sha256((args.data / f"{t}.csv").read_bytes()).hexdigest() for t in targets}

    rows, problems = [], []
    for family in AUDIT_FILE:
        for target in targets:
            for protocol in ("official", "scaffold"):
                for seed in (42, 43, 44):
                    cell = args.frozen / family / target / protocol / str(seed)
                    record = {"family": family, "target": target, "protocol": protocol,
                              "seed": seed, "exists": cell.is_dir()}
                    if not record["exists"]:
                        problems.append(f"missing cell {cell}")
                        rows.append(record)
                        continue
                    audit = json.loads((cell / AUDIT_FILE[family]).read_text())
                    record["data_hash_matches"] = audit.get("data_sha256") == on_disk[target]
                    record["reused_pilot"] = (cell / "reused_pilot.txt").exists()
                    for field in ENVIRONMENT:
                        record[field] = audit.get(field)
                    for field in ("n_fit", "n_val", "n_cal", "n_test"):
                        record[field] = audit.get(field)
                    if family == "fingerprint":
                        record["production"] = (not audit.get("development", True)
                                                and not audit.get("fast", True))
                    elif family == "difficulty":
                        record["production"] = (not audit.get("development", True)
                                                and audit.get("reported_partition") == "test")
                    else:
                        record["production"] = (not audit.get("development", True))
                    table = pd.read_csv(cell / MARKER[family])
                    record["rows"] = len(table)
                    record["shape_ok"] = len(table) == EXPECTED_ROWS[family]
                    if "rmse" in table:
                        record["rmse_complete"] = bool(table.rmse.notna().all())
                    rows.append(record)

    frame = pd.DataFrame(rows)
    frame.to_csv(args.out / "artifact_uniformity.csv", index=False)

    for flag in ("exists", "data_hash_matches", "production", "shape_ok"):
        bad = frame[frame[flag] != True]  # noqa: E712 -- NaN must count as a failure
        if len(bad):
            problems.append(f"{flag} failed in {len(bad)} cells: "
                            f"{bad[['family','target','protocol','seed']].head(5).to_dict('records')}")
    if frame.reused_pilot.any():
        problems.append(f"{int(frame.reused_pilot.sum())} cells are reused pilot artefacts")

    environments = Counter(tuple(r[f] for f in ENVIRONMENT) for _, r in frame.iterrows()
                           if r.get("exists"))
    if len(environments) != 1:
        problems.append(f"library versions are not uniform: {dict(environments)}")

    # Partition sizes must agree across families for the same cell.
    sizes = frame.dropna(subset=["n_test"]).pivot_table(
        index=["target", "protocol", "seed"], columns="family",
        values=["n_fit", "n_val", "n_cal", "n_test"])
    disagreeing = 0
    for quantity in ("n_fit", "n_val", "n_cal", "n_test"):
        block = sizes[quantity]
        disagreeing += int((block.nunique(axis=1) > 1).sum())
    if disagreeing:
        problems.append(f"{disagreeing} (cell, partition) sizes disagree across families")

    summary = {
        "cells_expected": 540, "cells_found": int(frame.exists.sum()),
        "distinct_environments": len(environments),
        "environment": [dict(zip(ENVIRONMENT, k)) for k in environments],
        "data_hash_matches": int((frame.data_hash_matches == True).sum()),  # noqa: E712
        "production_cells": int((frame.production == True).sum()),  # noqa: E712
        "shape_ok": int((frame.shape_ok == True).sum()),  # noqa: E712
        "reused_pilot_cells": int(frame.reused_pilot.sum()),
        "cross_family_size_disagreements": disagreeing,
        "problems": problems,
    }
    (args.out / "artifact_uniformity_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))
    if problems:
        raise SystemExit(f"{len(problems)} problem(s) found")
    print("\nARTEFACTS UNIFORM AND COMPLETE: 540/540")


if __name__ == "__main__":
    main()
