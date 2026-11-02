#!/usr/bin/env bash
set -euo pipefail

STATUS="/home/leet/FF/sim_cali_test/Fit/final_model/PHYSICS_STATUS.md"
if ! grep -q '^COMBINED_COMMON_SF_STATUS=PASSED$' "$STATUS"; then
    echo "Combined fit is gated until topology models are frozen and the common-SF injection is authorized by the recorded status." >&2
    exit 3
fi
SETTINGS="/home/leet/FF/sim_cali_test/Fit/final_model/settings/combined/COMBINED_REFERENCE.ini"
[[ -s "$SETTINGS" ]] || { echo "Missing combined settings: $SETTINGS" >&2; exit 2; }
echo "Combined model status is PASSED; combined fit runner is not configured in this campaign." >&2
exit 3
