#!/usr/bin/env bash

usage() {
  echo "Usage: trex-fit.sh /path/to/config.config [trex-fitter options]"
  echo
  echo "Examples:"
  echo "  trex-fit.sh config.config"
  echo "  trex-fit.sh config.config cli"
  echo "  trex-fit.sh config.config w"
  echo "  trex-fit.sh config.config hwf"
}

if [ $# -lt 1 ]; then
  usage
  exit 1
fi


CONFIG="$1"
shift

if [ ! -f "$CONFIG" ]; then
  echo "ERROR: config file does not exist: $CONFIG" >&2
  exit 2
fi

CONFIG="$(readlink -f "$CONFIG")"
TREX_STEPS="${*:-hwf}"

TREX_BIN="$(command -v trex-fitter || true)"

echo "Host: $(hostname)"
echo "Start: $(date)"
echo "Config: $CONFIG"
echo "TRExFitter steps: $TREX_STEPS"
echo "PWD: $PWD"

if [ -z "$TREX_BIN" ]; then
  echo "ERROR: trex-fitter is not on PATH; source Fit/setup.sh first" >&2
  exit 3
fi

if ! command -v root-config >/dev/null 2>&1; then
  echo "ERROR: root-config is not on PATH; source Fit/setup.sh first" >&2
  exit 4
fi

echo "ROOTSYS=${ROOTSYS:-<unset>}"

root-config --version

echo "Linked ROOT/RooFit/HistFactory libraries:"
ldd "$TREX_BIN" | grep -E "ROOT|RooFit|HistFactory" || true

echo
echo "Running:"
echo "  $TREX_BIN $TREX_STEPS $CONFIG"
echo

"$TREX_BIN" $TREX_STEPS "$CONFIG"
status=$?

echo
echo "End: $(date)"
echo "Exit status: $status"

exit "$status"
