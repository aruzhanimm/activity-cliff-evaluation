#!/usr/bin/env bash
# Stage 1-2: the whole-dataset audit and the development runs.
#
# Nothing here reads the test partition. The development runs select every hyperparameter,
# every correction knob and every signal orientation on the validation partition, and
# experiment.py refuses to featurise test molecules in development mode.
#
# Runtime: several hours on 10 cores. Requires data/ (see fetch_benchmark.sh).
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="src${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1

echo "== stage 1: data audit, collision taxonomy, representation floors =="
python -m activity_cliff.data.audit_data --data data --out audit
python -m activity_cliff.analysis.representation_analysis

echo "== stage 2: development runs =="
python -m activity_cliff.experiments.experiment          --development --out results_dev
python -m activity_cliff.experiments.baselines           --development --out results_baselines_dev
python -m activity_cliff.experiments.difficulty_analysis --development --out results_difficulty_dev_v2

echo "development stage complete"
