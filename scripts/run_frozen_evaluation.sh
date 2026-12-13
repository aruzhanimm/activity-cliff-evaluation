#!/usr/bin/env bash
# Stage 3: the frozen test evaluation, 540 cells (3 families x 30 targets x 2 protocols x 3 seeds).
#
# Each cell is flock-protected, built in a staging directory, validated on write and renamed
# into place atomically, so a partial cell can never be read and the run is restartable. A cell
# that already exists is re-validated and skipped. Requires the development runs (stage 2),
# whose validation-selected hyperparameters the frozen run loads and whose provenance it checks.
#
# The graph family is deliberately excluded: it was withdrawn before any frozen result was
# inspected (docs/protocols/PROTOCOL.md, deviation D1).
#
# Runtime: roughly a day on 10 cores. Use scripts/sweep_missing_cells.py to close any gap.
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="src${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1

run() { python -m activity_cliff.experiments.run_frozen "$@"; }

for shard in 0 1; do run fingerprint "$shard" 2 & done
for shard in 0 1; do run difficulty  "$shard" 2 & done
for shard in 0 1 2 3; do run baselines "$shard" 4 & done
wait

echo "frozen evaluation complete; verify with scripts/make_results.sh"
