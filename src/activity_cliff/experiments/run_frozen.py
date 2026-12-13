"""Run verified, restartable frozen evaluations from the existing project root."""
import argparse
import fcntl
import hashlib
import json
import os
import platform
import shutil
import tempfile
import traceback
from pathlib import Path

import pandas as pd
import sklearn
from rdkit import rdBase

ROOT = Path("results_frozen_20261213")
MARKERS = {"fingerprint": "metrics.csv", "graph": "graph_metrics.csv",
           "baselines": "baseline_metrics.csv", "difficulty": "conformal_coverage.csv"}

# Provenance fields of a stored cell that must agree with the environment now running, so a
# cell computed earlier can only be reused when it was produced by the same software.
# H21: an earlier version checked the data hash and the split but not these, and eight pilot
# cells computed under scikit-learn 1.10.0 were silently reused inside a run pinned to 1.9.0.
ENVIRONMENT_FIELDS = ("sklearn", "rdkit", "python")


def current_environment() -> dict:
    return {"sklearn": sklearn.__version__, "rdkit": rdBase.rdkitVersion,
            "python": platform.python_version()}


def check_reuse_provenance(audit: dict, data_path: Path, target: str, protocol: str,
                           seed: int) -> None:
    """Refuse to reuse a stored cell unless its full provenance matches this run.

    Checked: the cell is a production (not development, not fast) run of the requested
    target, protocol and seed; it was computed from byte-identical benchmark data; and it was
    computed by the same library versions as the interpreter now running. Anything missing
    from the stored audit is itself a mismatch, so an older artefact without the field cannot
    pass by omission.
    """
    expected = {"target": target, "protocol": protocol, "seed": seed,
                "data_sha256": hashlib.sha256(data_path.read_bytes()).hexdigest(),
                "development": False, "fast": False, **current_environment()}
    missing = [k for k in expected if k not in audit]
    if missing:
        raise ValueError(f"stored cell lacks provenance fields {missing}; refusing to reuse")
    bad = {k: (audit[k], v) for k, v in expected.items() if audit[k] != v}
    if bad:
        raise ValueError(f"stored cell provenance mismatch (stored, expected): {bad}")


def validate(folder, family, target, protocol, seed):
    table = pd.read_csv(folder / MARKERS[family])
    assert len(table) == {"fingerprint": 22, "graph": 24, "baselines": 22, "difficulty": 6}[family]
    assert set(table.target) == {target} and set(table.protocol) == {protocol} and set(table.seed) == {seed}
    if family == "difficulty":
        assert table.scale.nunique() == 6
        mol = pd.read_csv(folder / "per_molecule.csv")
        assert len(mol) == table.n_report.iloc[0] and mol.smiles.is_unique
        assert set(mol.partition) == {"test"}
    else:
        assert set(table.partition) == {"test"} and not table.duplicated(["method","interval"]).any()
        assert table.rmse.notna().all()
    if family == "fingerprint":
        audit = json.loads((folder / "audit.json").read_text())
        assert not audit["development"] and not audit["fast"]
        pred = pd.read_csv(folder / "predictions.csv", usecols=["method", "interval", "smiles", "pred"])
        assert len(pred) == audit["n_test"] * 22 and pred.pred.notna().all()
        assert not pred.duplicated(["method", "interval", "smiles"]).any()


def run(family, path, protocol, seed, stage):
    if family == "fingerprint":
        from activity_cliff.experiments.experiment import run_target
        dev = Path("results_dev") / path.stem / protocol / str(seed)
        pilot = Path("results_pilot") / path.stem / protocol / str(seed)
        if pilot.exists():
            validate(pilot, family, path.stem, protocol, seed)
            audit = json.loads((pilot / "audit.json").read_text())
            check_reuse_provenance(audit, path, path.stem, protocol, seed)
            pilot_split = pd.read_csv(pilot / "split.csv")
            assert pd.read_csv(dev / "split.csv").equals(pilot_split)
            # The hyperparameters a fresh cell would load must be the ones the pilot used,
            # otherwise the reused cell is a different experiment wearing the same name.
            dev_audit = json.loads((dev / "audit.json").read_text())
            if dev_audit["selected_params"] != audit["selected_params"]:
                raise ValueError("pilot cell used different selected hyperparameters than the "
                                 "development audit the frozen run would load")
            dest = stage / path.stem / protocol / str(seed)
            shutil.copytree(pilot, dest)
            (dest / "reused_pilot.txt").write_text(str(pilot))
        else:
            run_target(path, stage, seed, protocol, 1, validation_audit=dev / "audit.json")
    elif family == "baselines":
        from activity_cliff.experiments.baselines import run_target_baselines
        run_target_baselines(path, stage, seed, protocol, 1)
    elif family == "difficulty":
        from activity_cliff.experiments.difficulty_analysis import run_target
        run_target(path, stage, seed, protocol, 1)
    else:
        import torch
        from activity_cliff.experiments.graph_models import run_target_graph
        torch.set_num_threads(1)
        run_target_graph(path, stage, seed, protocol, ["GIN","GINE","MPNN"], torch.device("cuda"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("family", choices=list(MARKERS))
    parser.add_argument("shard", type=int)
    parser.add_argument("shards", type=int)
    args = parser.parse_args()
    family = args.family
    targets = sorted(Path("data").glob("CHEMBL*.csv"))
    manifest = json.loads(Path("data/manifest.json").read_text())["files"]
    assert len(targets) == 30
    assert all(hashlib.sha256(p.read_bytes()).hexdigest() == manifest[p.name] for p in targets)
    root = ROOT / family
    root.mkdir(exist_ok=True, parents=True)
    failures = []
    cells = [(p, protocol, seed) for protocol in ("official", "scaffold")
             for seed in (42, 43, 44) for p in targets]
    for p, protocol, seed in cells[args.shard::args.shards]:
        dest = root / p.stem / protocol / str(seed)
        dest.parent.mkdir(exist_ok=True, parents=True)
        with (dest.parent / f".{seed}.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            try:
                if dest.exists():
                    validate(dest, family, p.stem, protocol, seed)
                    continue
                with tempfile.TemporaryDirectory(dir=root, prefix=".stage-") as tmp:
                    stage = Path(tmp)
                    run(family, p, protocol, seed, stage)
                    folder = stage / p.stem / protocol / str(seed)
                    validate(folder, family, p.stem, protocol, seed)
                    os.rename(folder, dest)
            except Exception:
                failures.append([p.stem, protocol, seed, traceback.format_exc()])
                print("FAILED", failures[-1], flush=True)
    (root / f"failures_{args.shard}.json").write_text(json.dumps(failures, indent=2))
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
