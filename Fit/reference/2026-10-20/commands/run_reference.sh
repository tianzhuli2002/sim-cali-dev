#!/usr/bin/env bash
set -euo pipefail

usage() {
  echo "Usage: $0 {tt_sh_bnf3|tt_hw_bnf2|tt_hw_bnf3|z_mg_base|z_pw_base}"
}

if [[ $# -ne 1 ]]; then
  usage >&2
  exit 2
fi

COMMAND_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
FIT_DIR="$(cd -- "$COMMAND_DIR/../../.." && pwd -P)"
FIT_ID="$1"

case "$FIT_ID" in
  tt_sh_bnf3)
    exec "$COMMAND_DIR/run_corrected_sherpa.sh"
    ;;
  tt_hw_bnf2|tt_hw_bnf3|z_mg_base|z_pw_base)
    if ! command -v genconfigalt >/dev/null 2>&1; then
      echo "ERROR: genconfigalt is unavailable; run 'source setup.sh' from Fit/ first." >&2
      exit 127
    fi
    exec genconfigalt --fit-plot --settings "$FIT_DIR/reference/current/settings/${FIT_ID}.ini"
    ;;
  *)
    echo "ERROR: unknown or non-reference fit ID: $FIT_ID" >&2
    usage >&2
    exit 2
    ;;
esac
