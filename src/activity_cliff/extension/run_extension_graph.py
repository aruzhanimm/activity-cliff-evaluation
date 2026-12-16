"""Graph-model cells for Stage 3, on the GPU, restartable.

Completes the model family the closed phase withdrew for compute reasons
(`../PROTOCOL.md` D1, limitation 13): GINE and MPNN on the MoleculeACE frozen test
partitions, through `graph_models.run_target_graph` unchanged, so the partitions, the
fitting data, the hyperparameter selection and the metric code are byte-for-byte the
ones the fingerprint families used.

GIN is not run. GINE supersedes it and the development read-out already covers all
thirty targets for all three architectures; dropping it buys a third of the budget for
the activity-cliff-aware arm.

Each cell is flock-protected, written to a staging directory, validated and only then
moved into place, so the run can be stopped and resumed. One worker per GPU.

Usage:
  python -I run_extension_graph.py SHARD SHARDS --data DIR --out DIR --device cuda:0 \
      [--targets T ...] [--kinds GINE MPNN]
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



def validate(folder: Path, target: str, protocol: str, seed: int, kinds: list[str]) -> None:
    table = pd.read_csv(folder / "graph_metrics.csv")
    assert set(table.target) == {target} and set(table.protocol) == {protocol}
    assert set(table.seed) == {seed} and set(table.partition) == {"test"}
    # four methods per kind (three seeds plus the ensemble) x two interval rules
    assert len(table) == 8 * len(kinds), f"{folder}: {len(table)} rows for {len(kinds)} kinds"
    assert table.rmse.notna().all()
    audit = json.loads((folder / "graph_audit.json").read_text())
    assert not audit["development"] and set(audit["models"]) == set(kinds)
    pred = pd.read_csv(folder / "predictions.csv.gz")
    assert pred.pred.notna().all()
    assert not pred.duplicated(["method", "interval", "smiles"]).any()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("shard", type=int)
    ap.add_argument("shards", type=int)
    ap.add_argument("--data", required=True, type=Path)
    ap.add_argument("--glob", default="*.csv", help="which files under --data are targets")
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--kinds", nargs="+", default=["GINE", "MPNN"])
    ap.add_argument("--arch", choices=["message_passing", "graphcliff"],
                    default="message_passing",
                    help="message_passing drives graph_models (GIN/GINE/MPNN); graphcliff "
                         "drives the vendored GraphCliff architecture on the same partitions")
    ap.add_argument("--targets", nargs="*")
    ap.add_argument("--protocols", nargs="+", default=["official", "scaffold"])
    ap.add_argument("--seeds", nargs="+", type=int, default=[42, 43, 44])
    ap.add_argument("--max-epochs", type=int, default=300)
    ap.add_argument("--patience", type=int, default=40)
    args = ap.parse_args()

    import torch
    torch.set_num_threads(1)
    if args.arch == "graphcliff":
        from graphcliff_bridge import KIND, run_target_graphcliff as run_cell
        if args.kinds == ["GINE", "MPNN"]:
            args.kinds = [KIND]
        # the authors' own schedule, unless the caller overrides it
        if args.max_epochs == 300:
            args.max_epochs = 100
        if args.patience == 40:
            args.patience = 15
    else:
        from graph_models import run_target_graph as run_cell
    device = torch.device(args.device)

    targets = sorted(p for p in args.data.glob(args.glob) if not p.name.startswith("."))
    if args.targets:
        wanted = set(args.targets)
        targets = [p for p in targets if p.stem in wanted]
        missing = wanted - {p.stem for p in targets}
        if missing:
            raise SystemExit(f"targets not found: {sorted(missing)}")
    root = args.out
    root.mkdir(parents=True, exist_ok=True)

    cells = [(p, protocol, seed) for protocol in args.protocols
             for seed in args.seeds for p in targets]
    mine = cells[args.shard::args.shards]
    print(f"[graph] shard {args.shard}/{args.shards}: {len(mine)} of {len(cells)} cells "
          f"on {device}, kinds={args.kinds}", flush=True)

    failures, done, skipped = [], 0, 0
    for p, protocol, seed in mine:
        dest = root / p.stem / protocol / str(seed)
        dest.parent.mkdir(parents=True, exist_ok=True)
        with (dest.parent / f".{seed}.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            try:
                if dest.exists():
                    validate(dest, p.stem, protocol, seed, args.kinds)
                    skipped += 1
                    continue
                t0 = time.perf_counter()
                with tempfile.TemporaryDirectory(dir=root, prefix=".stage-") as tmp:
                    stage = Path(tmp)
                    run_cell(p, stage, seed, protocol, args.kinds, device,
                             max_epochs=args.max_epochs, patience=args.patience)
                    folder = stage / p.stem / protocol / str(seed)
                    (folder / "cell_provenance.json").write_text(json.dumps({
                        "data_sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
                        "torch": torch.__version__, "python": platform.python_version(),
                        "device_name": torch.cuda.get_device_name(device) if device.type == "cuda" else "cpu",
                        "kinds": args.kinds, "architecture": args.arch,
                        "max_epochs": args.max_epochs, "patience": args.patience,
                    }, indent=2))
                    validate(folder, p.stem, protocol, seed, args.kinds)
                    os.rename(folder, dest)
                done += 1
                print(f"  OK {p.stem} {protocol} {seed} ({time.perf_counter()-t0:.0f}s)", flush=True)
            except Exception:
                failures.append([p.stem, protocol, seed, traceback.format_exc()])
                print("FAILED", p.stem, protocol, seed, flush=True)
                print(failures[-1][3], flush=True)

    (root / f"failures_graph_{args.shard}.json").write_text(json.dumps(failures, indent=2))
    print(f"[graph] shard {args.shard}: {done} computed, {skipped} present, "
          f"{len(failures)} failed", flush=True)
    if failures:
        sys.exit(1)


if __name__ == "__main__":
    main()
