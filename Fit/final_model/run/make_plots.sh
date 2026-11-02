#!/usr/bin/env bash
set -euo pipefail
FIT_DIR="/home/leet/FF/sim_cali_test/Fit"
cd "$FIT_DIR"
[[ -n "${VIRTUAL_ENV:-}" ]] || { echo "Run 'cd $FIT_DIR && source setup.sh' first." >&2; exit 2; }
python final_model/run/plot_reference_sfs.py
