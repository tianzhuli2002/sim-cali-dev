#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "Usage: $0 {tt_sh_bnf3|tt_hw_bnf2|tt_hw_bnf3|z_mg_base|z_pw_base}" >&2
  exit 2
fi

COMMAND_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
FIT_DIR="$(cd -- "$COMMAND_DIR/../../.." && pwd -P)"
FIT_ID="$1"
case "$FIT_ID" in
  tt_sh_bnf3|tt_hw_bnf2|tt_hw_bnf3|z_mg_base|z_pw_base) ;;
  *) echo "ERROR: unknown or non-reference fit ID: $FIT_ID" >&2; exit 2 ;;
esac

if ! command -v plotsf >/dev/null 2>&1; then
  echo "ERROR: plotsf is unavailable; run 'source setup.sh' from Fit/ first." >&2
  exit 127
fi
exec plotsf --settings_file "$FIT_DIR/reference/current/settings/${FIT_ID}.ini"
