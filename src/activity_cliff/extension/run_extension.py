"""Restartable evaluation runner for the extension study.

A parameterised sibling of `run_frozen.py`: same locking, same write-then-validate,
same refusal to reuse a cell whose provenance does not match, but with the data
directory, target list and output root supplied on the command line so the
independent panel can be run with the project's own code unchanged.

Two phases, in order, because `experiment.run_target` selects its hyperparameters on
the validation partition and the reporting run then consumes that audit:

  development   writes validation_metrics.csv and audit.json; the test partition is
                never featurised, so no test prediction exists to be looked at
  report        writes metrics.csv, predictions.csv (per molecule, per method) and,
                for the difficulty family, per_molecule.csv with the label-free signals

Usage:
  python -I run_extension.py FAMILY PHASE SHARD SHARDS \
      --data DIR --out DIR [--dev-out DIR] [--targets T ...] [--jobs N]

FAMILY is fingerprint, difficulty or baselines. Graph cells go through
run_extension_graph.py because they need a GPU and a different sharding rule.
"""
from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
import platform
import sys
import tempfile
import time
import traceback
from pathlib import Path

import pandas as pd
import sklearn
from rdkit import rdBase

# The analysis modules live in the project root, two levels above this script. The
# runner is started with -I so that nothing is imported from a data directory, which
# means the root has to be put on the path deliberately rather than inherited from cwd.

MARKERS = {
    "fingerprint": {"development": "validation_metrics.csv", "report": "metrics.csv"},
    "baselines": {"development": "baseline_validation_metrics.csv", "report": "baseline_metrics.csv"},
    "difficulty": {"development": "conformal_coverage_dev.csv", "report": "conformal_coverage.csv"},
}
ENVIRONMENT_FIELDS = ("sklearn", "rdkit", "python")


def current_environment() -> dict:
    return {"sklearn": sklearn.__version__, "rdkit": rdBase.rdkitVersion,
            "python": platform.python_version()}


def validate(folder: Path, family: str, phase: str, target: str, protocol: str, seed: int) -> None:
    """Refuse to accept a cell that is not exactly what was asked for."""
    marker = folder / MARKERS[family][phase]
    table = pd.read_csv(marker)
    assert len(table), f"{marker} is empty"
    for column, expected in (("target", target), ("protocol", protocol), ("seed", seed)):
        if column in table.columns:
            assert set(table[column]) == {expected}, f"{marker}: {column} != {expected}"
    audit_name = {"fingerprint": "audit.json", "baselines": "baseline_audit.json",
                  "difficulty": "difficulty_audit.json"}[family]
    audit = json.loads((folder / audit_name).read_text())
    assert audit["target"] == target and audit["protocol"] == protocol and audit["seed"] == seed
    assert bool(audit.get("development")) == (phase == "development"), "development flag mismatch"
    for key, value in current_environment().items():
        assert audit.get(key) == value, f"{audit_name}: {key} = {audit.get(key)!r}, running {value!r}"
    if phase == "report":
        if family == "fingerprint":
            pred = pd.read_csv(folder / "predictions.csv", usecols=["method", "interval", "smiles", "pred"])
            assert pred.pred.notna().all()
            assert not pred.duplicated(["method", "interval", "smiles"]).any()
            assert len(pred) == audit["n_test"] * pred.method.nunique() * pred.interval.nunique()
        if family == "difficulty":
            mol = pd.read_csv(folder / "per_molecule.csv")
            assert mol.smiles.is_unique and set(mol.partition) == {"test"}
            assert mol.prediction.notna().all()


def run(family: str, phase: str, path: Path, protocol: str, seed: int, stage: Path,
        jobs: int, dev_out: Path | None) -> None:
    development = phase == "development"
    if family == "fingerprint":
        from experiment import run_target
        audit = None
        if not development:
            audit = dev_out / path.stem / protocol / str(seed) / "audit.json"
            if not audit.exists():
                raise FileNotFoundError(f"missing development audit {audit}; run the "
                                        f"development phase first")
        run_target(path, stage, seed, protocol, jobs, development=development,
                   validation_audit=audit)
    elif family == "baselines":
        from baselines import run_target_baselines
        run_target_baselines(path, stage, seed, protocol, jobs, development=development)
    elif family == "difficulty":
        from difficulty_analysis import run_target
        run_target(path, stage, seed, protocol, jobs, development=development)
    else:
        raise ValueError(family)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("family", choices=list(MARKERS))
    ap.add_argument("phase", choices=["development", "report"])
    ap.add_argument("shard", type=int)
    ap.add_argument("shards", type=int)
    ap.add_argument("--data", required=True, type=Path)
    ap.add_argument("--glob", default="*.csv", help="which files under --data are targets")
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--dev-out", type=Path)
    ap.add_argument("--targets", nargs="*")
    ap.add_argument("--protocols", nargs="+", default=["official", "scaffold"])
    ap.add_argument("--seeds", nargs="+", type=int, default=[42, 43, 44])
    ap.add_argument("--jobs", type=int, default=1)
    args = ap.parse_args()

    if args.phase == "report" and args.family == "fingerprint" and args.dev_out is None:
        raise SystemExit("--dev-out is required for the fingerprint report phase")

    # Hidden siblings such as macOS AppleDouble files (`._X.csv`) are not targets; an
    # earlier run picked them up, created result directories for them and failed on the
    # first read.  Only real, readable data files qualify.
    targets = sorted(p for p in args.data.glob(args.glob) if not p.name.startswith("."))
    if args.targets:
        wanted = set(args.targets)
        targets = [p for p in targets if p.stem in wanted]
        missing = wanted - {p.stem for p in targets}
        if missing:
            raise SystemExit(f"targets not found under {args.data}: {sorted(missing)}")
    if not targets:
        raise SystemExit(f"no targets under {args.data}")

    root = args.out / args.family
    root.mkdir(parents=True, exist_ok=True)
    cells = [(p, protocol, seed) for protocol in args.protocols
             for seed in args.seeds for p in targets]
    mine = cells[args.shard::args.shards]
    print(f"[{args.family}/{args.phase}] shard {args.shard}/{args.shards}: "
          f"{len(mine)} of {len(cells)} cells, data={args.data}", flush=True)

    failures, done, skipped = [], 0, 0
    for p, protocol, seed in mine:
        dest = root / p.stem / protocol / str(seed)
        dest.parent.mkdir(parents=True, exist_ok=True)
        with (dest.parent / f".{seed}.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            try:
                if dest.exists():
                    validate(dest, args.family, args.phase, p.stem, protocol, seed)
                    skipped += 1
                    continue
                t0 = time.perf_counter()
                with tempfile.TemporaryDirectory(dir=root, prefix=".stage-") as tmp:
                    stage = Path(tmp)
                    run(args.family, args.phase, p, protocol, seed, stage, args.jobs, args.dev_out)
                    folder = stage / p.stem / protocol / str(seed)
                    validate(folder, args.family, args.phase, p.stem, protocol, seed)
                    os.rename(folder, dest)
                done += 1
                print(f"  OK {p.stem} {protocol} {seed} ({time.perf_counter()-t0:.0f}s)", flush=True)
            except Exception:
                failures.append([p.stem, protocol, seed, traceback.format_exc()])
                print("FAILED", p.stem, protocol, seed, flush=True)
                print(failures[-1][3], flush=True)

    (root / f"failures_{args.phase}_{args.shard}.json").write_text(json.dumps(failures, indent=2))
    print(f"[{args.family}/{args.phase}] shard {args.shard}: {done} computed, "
          f"{skipped} already present, {len(failures)} failed", flush=True)
    if failures:
        sys.exit(1)


if __name__ == "__main__":
    main()
