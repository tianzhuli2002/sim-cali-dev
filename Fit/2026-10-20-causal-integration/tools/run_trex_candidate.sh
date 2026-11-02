#!/usr/bin/env bash
# h -> pseudo-data rounding -> optional histogram audit -> w -> workspace validation -> f
# Mirrors 2026-10-16-corrected-sherpa-closure/tools/run_split_model.sh; the audit command
# (third argument, optional) must exit non-zero to stop the fit.
set -o pipefail
if [ "$#" -lt 2 ]; then
  echo "Usage: run_trex_candidate.sh <config> <log> [audit command]" >&2
  exit 2
fi
CONFIG="$(readlink -f "$1")"
LOG="$2"
AUDIT="${3:-}"
FIT_DIR="/home/leet/FF/sim_cali_test/Fit"
JOB_NAME="$(sed -n 's/^Job: //p' "$CONFIG")"
TREX_ROOT="$(sed -n 's/^  OutputDir: //p' "$CONFIG")"
JOB_DIR="$TREX_ROOT/$JOB_NAME"
if [ -e "$JOB_DIR" ]; then
  echo "Refusing to reuse existing output: $JOB_DIR" >&2
  exit 2
fi
mkdir -p "$(dirname "$LOG")"
exec >"$LOG" 2>&1
cd "$FIT_DIR"
source setup.sh
set -e
cd "$TREX_ROOT"
echo "Config: $CONFIG"; echo "Job: $JOB_NAME"; echo "Start: $(date -Is)"
"$FIT_DIR/trex-fit.sh" "$CONFIG" h
python -m root_tools.trex_pseudodata --histograms-dir "$JOB_DIR/Histograms" --config "$CONFIG" --mode round
if [ -n "$AUDIT" ]; then
  echo "Audit: $AUDIT"
  eval "$AUDIT"
fi
"$FIT_DIR/trex-fit.sh" "$CONFIG" w
python -m root_tools.trex_pseudodata --validate-only --validate-xml "$JOB_DIR/RooStats" --xml-base-dir "$FIT_DIR" \
  --workspace "$JOB_DIR/RooStats/${JOB_NAME}_combined_${JOB_NAME}_model.root"
"$FIT_DIR/trex-fit.sh" "$CONFIG" f
echo "Finish: $(date -Is)"
