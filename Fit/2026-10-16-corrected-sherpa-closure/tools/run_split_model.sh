#!/usr/bin/env bash
set -o pipefail

if [ "$#" -ne 5 ]; then
  echo "Usage: run_split_model.sh <config> <job-name> <trex-root> <workspace> <log>" >&2
  exit 2
fi

CONFIG="$(readlink -f "$1")"
JOB_NAME="$2"
TREX_ROOT="$(readlink -f "$3")"
WORKSPACE="$4"
LOG="$5"
FIT_DIR="/home/leet/FF/sim_cali_test/Fit"
JOB_DIR="$TREX_ROOT/$JOB_NAME"

if [ ! -f "$CONFIG" ]; then
  echo "Missing split config: $CONFIG" >&2
  exit 2
fi
if [ -e "$JOB_DIR" ]; then
  echo "Refusing to reuse existing split-model output: $JOB_DIR" >&2
  exit 2
fi

mkdir -p "$(dirname "$LOG")"
exec >"$LOG" 2>&1

cd "$FIT_DIR"
source setup.sh
set -e
cd "$TREX_ROOT"

echo "Config: $CONFIG"
echo "Job: $JOB_NAME"
echo "Output root: $TREX_ROOT"
echo "Start: $(date -Is)"

"$FIT_DIR/trex-fit.sh" "$CONFIG" h
python -m root_tools.trex_pseudodata \
  --histograms-dir "$JOB_DIR/Histograms" \
  --config "$CONFIG" \
  --mode round
"$FIT_DIR/trex-fit.sh" "$CONFIG" w
python -m root_tools.trex_pseudodata \
  --validate-only \
  --validate-xml "$JOB_DIR/RooStats" \
  --xml-base-dir "$FIT_DIR" \
  --workspace "$WORKSPACE"
"$FIT_DIR/trex-fit.sh" "$CONFIG" f

echo "Finish: $(date -Is)"
