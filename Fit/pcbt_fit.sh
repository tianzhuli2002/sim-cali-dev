#!/bin/bash
set -euo pipefail

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
cd "$SCRIPT_DIR"

CONFIG_PATH=${1:-""}
if [[ -z "$CONFIG_PATH" ]]; then
	echo "Usage: $(basename "$0") path/to/trex.config" >&2
	exit 2
fi

source "$SCRIPT_DIR/condor_setup.sh"

# Ensure the Fit python utilities are importable for any helper scripts.
pip install -e .

trex-fitter hwf "$CONFIG_PATH"