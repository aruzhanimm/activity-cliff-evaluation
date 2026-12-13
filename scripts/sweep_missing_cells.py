#!/usr/bin/env python3
"""Wait for the frozen-evaluation workers to exit, then fill in any cell that is still missing.

``run_frozen`` validates and skips a cell that is already complete, so a sweep only recomputes
what is genuinely absent. This is the restart mechanism used to close the evaluation at 540 of
540 cells after an interrupted shard.

Run from the repository root:

    python scripts/sweep_missing_cells.py --frozen results_frozen_20261213
"""
from __future__ import annotations

import argparse
import glob
import subprocess
import sys
import time
from pathlib import Path

MARKER = {"fingerprint": "metrics.csv",
          "baselines": "baseline_metrics.csv",
          "difficulty": "conformal_coverage.csv"}
SHARDS = {"fingerprint": 3, "difficulty": 2, "baselines": 3}
CELLS_PER_FAMILY = 180


def running_workers() -> int:
    """Count live workers without a pattern that could match this process itself."""
    out = subprocess.run(["ps", "-eo", "pid,args"], capture_output=True, text=True).stdout
    return sum(1 for line in out.splitlines()
               if (parts := line.split()) and len(parts) >= 3
               and any(p.endswith("run_frozen.py") or p.endswith("run_frozen") for p in parts[1:]))


def completed(frozen: Path, family: str) -> int:
    return len(glob.glob(str(frozen / family / "*" / "*" / "*" / MARKER[family])))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", required=True, type=Path,
                        help="root of the frozen result cells")
    parser.add_argument("--wait-minutes", type=int, default=2000,
                        help="how long to wait for running workers before sweeping")
    args = parser.parse_args()

    for _ in range(args.wait_minutes):
        if running_workers() == 0:
            break
        time.sleep(60)
    else:
        sys.exit("workers still running after the wait limit; not sweeping")

    print("workers idle; sweeping missing cells", flush=True)
    for family, shards in SHARDS.items():
        before = completed(args.frozen, family)
        print(f"{family}: {before}/{CELLS_PER_FAMILY} before sweep", flush=True)
        procs = [subprocess.Popen([sys.executable, "-m", "activity_cliff.experiments.run_frozen",
                                   family, str(shard), str(shards)])
                 for shard in range(shards)]
        for proc in procs:
            proc.wait()
        after = completed(args.frozen, family)
        print(f"{family}: {after}/{CELLS_PER_FAMILY} after sweep", flush=True)
    print("sweep complete")


if __name__ == "__main__":
    main()
