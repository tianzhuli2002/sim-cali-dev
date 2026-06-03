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

# Default TRExFitter command sequence if none is given.
# Your original script used: hwf
TREX_STEPS="${*:-hwf}"

echo "Host: $(hostname)"
echo "Start: $(date)"
echo "Config: $CONFIG"
echo "TRExFitter steps: $TREX_STEPS"
echo "PWD: $PWD"

SETUP_SCRIPT="/home/leet/FF/myanalysis-fastframes/Fit/condor_setup.sh"
ROOT_SETUP="/data/leet/build/root_build/bin/thisroot.sh"
TREX_BIN="/data/leet/build/TRExFitter_build_cb/bin/trex-fitter"

if [ ! -f "$SETUP_SCRIPT" ]; then
  echo "ERROR: setup script not found: $SETUP_SCRIPT" >&2
  exit 3
fi

if [ ! -f "$ROOT_SETUP" ]; then
  echo "ERROR: ROOT setup script not found: $ROOT_SETUP" >&2
  exit 4
fi

if [ ! -x "$TREX_BIN" ]; then
  echo "ERROR: trex-fitter binary not executable or not found: $TREX_BIN" >&2
  exit 5
fi

source "$SETUP_SCRIPT"
source "$ROOT_SETUP"

echo "ROOTSYS=${ROOTSYS:-<unset>}"

if command -v root-config >/dev/null 2>&1; then
  root-config --version
else
  echo "WARNING: root-config not found after setup"
fi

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