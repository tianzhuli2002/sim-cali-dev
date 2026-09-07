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

ROOT_SETUP="/data/leet/build/root_build/bin/thisroot.sh"
TREX_BIN="/data/leet/build/TRExFitter_build_cb/bin/trex-fitter"

echo "Host: $(hostname)"
echo "Start: $(date)"
echo "Config: $CONFIG"
echo "TRExFitter steps: $TREX_STEPS"
echo "PWD: $PWD"

TREX_RUNTIME="/data/leet/TRExFitter"

if [ ! -f version.txt ]; then
  cp -f "${TREX_RUNTIME}/version.txt" ./version.txt
fi

if [ ! -f jobSchema.config ]; then
  cp -f "${TREX_RUNTIME}/jobSchema.config" ./jobSchema.config
fi

if [ ! -f "$ROOT_SETUP" ]; then
  echo "ERROR: ROOT setup script not found: $ROOT_SETUP" >&2
  exit 3
fi

if [ ! -x "$TREX_BIN" ]; then
  echo "ERROR: trex-fitter binary not executable or not found: $TREX_BIN" >&2
  exit 4
fi

source "$ROOT_SETUP"

echo "ROOTSYS=${ROOTSYS:-<unset>}"

if command -v root-config >/dev/null 2>&1; then
  root-config --version
else
  echo "WARNING: root-config not found after ROOT setup"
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