#!/usr/bin/env bash
set -euo pipefail
FIT_DIR="/home/leet/FF/sim_cali_test/Fit"
cd "$FIT_DIR"
[[ -n "${VIRTUAL_ENV:-}" ]] || { echo "Run 'cd $FIT_DIR && source setup.sh' first." >&2; exit 2; }
./final_model/run/generate_configs.sh
python final_model/run/build_reference_manifests.py
python -m py_compile \
    final_model/run/build_reference_manifests.py \
    final_model/run/build_reference_records.py \
    final_model/run/plot_reference_sfs.py \
    2026-10-04-c65-resolution-campaign/execution/run_source_diagnostics.py \
    2026-10-04-c65-resolution-campaign/execution/run_tag_shell_diagnostics.py
bash -n final_model/run/*.sh
git diff --check
echo "PASS final_model config, manifest, import, shell, and whitespace checks"
