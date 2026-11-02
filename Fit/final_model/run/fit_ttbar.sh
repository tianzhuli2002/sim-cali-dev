#!/usr/bin/env bash
set -euo pipefail
[[ $# -ge 1 ]] || { echo "Usage: $0 K1_REFERENCE|TTBAR_REFERENCE [--output-root NEW_EMPTY_PATH]" >&2; exit 2; }
model="$1"; shift
exec /home/leet/FF/sim_cali_test/Fit/final_model/run/run_fit_model.sh ttbar "$model" "$@"
