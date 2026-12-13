#!/usr/bin/env bash
# Stage 4-6: read-outs, the independent audit, and the figures.
#
# Usage: scripts/make_results.sh <frozen-results-root> [output-dir]
#
# Every table under results/ comes from this stage. The order matters in one place:
# audit_cliff_label_leakage.py writes the leakage-free non-test cliff fractions that
# ndse_analysis.py and audit_ndse_predictors.py read. Everything else is order-free.
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="src${PYTHONPATH:+:$PYTHONPATH}"

FROZEN="${1:?usage: scripts/make_results.sh <frozen-results-root> [output-dir]}"
OUT="${2:-report}"
AUDIT="audit/final_independent"
mkdir -p "$OUT" "$AUDIT"

echo "== stage 5a: cliff-label leakage (writes the leakage-free sizing the read-outs need) =="
python -m activity_cliff.audit.audit_cliff_label_leakage --frozen "$FROZEN" --data data

echo "== stage 4: read-outs =="
python -m activity_cliff.analysis.frozen_summary --frozen "$FROZEN" --out "$OUT"
python -m activity_cliff.analysis.ndse_analysis  --frozen "$FROZEN" --data data --out "$OUT"
for protocol in official scaffold; do
    python -m activity_cliff.analysis.frontier_analysis \
        --predictions "$FROZEN/fingerprint/*/*/*/predictions.csv" \
        --protocol "$protocol" --out "$OUT"
done
python -m activity_cliff.analysis.external_ndse_readout \
    --results results_external_admet --data external/admet

echo "== stage 5b: independent audit of the stored artefacts =="
python -m activity_cliff.audit.audit_join_integrity        --frozen "$FROZEN" --data data
python -m activity_cliff.audit.audit_artifact_uniformity   --frozen "$FROZEN" --data data
python -m activity_cliff.audit.audit_ndse_signals          --frozen "$FROZEN"
python -m activity_cliff.audit.audit_ndse_predictors       --frozen "$FROZEN"
python -m activity_cliff.audit.audit_ndse_monotonicity     --frozen "$FROZEN" --out "$AUDIT"

echo "== stage 6: figures =="
python -m activity_cliff.figures.frozen_figures --tables "$OUT" --out "$OUT"
python -m activity_cliff.figures.paper_figures  --audit "$AUDIT" --out "$OUT"
# Descriptive and development panels. analyze_results reads the tables already in $OUT;
# uncertainty_report reads the difficulty-family development cells.
python -m activity_cliff.analysis.analyze_results --out "$OUT"
python -m activity_cliff.analysis.uncertainty_report \
    --results results_difficulty_dev_v2 --protocol official --out "$OUT"

echo "results written to $OUT and $AUDIT"
