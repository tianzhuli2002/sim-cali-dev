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

# Make config absolute before we cd into TRExFitter source dir
if [ ! -f "$CONFIG" ]; then
  echo "ERROR: config file does not exist: $CONFIG" >&2
  exit 2
fi

CONFIG="$(readlink -f "$CONFIG")"

# Default TRExFitter command sequence if none is given.
TREX_STEPS="${*:-hwf}"

SETUP_SCRIPT="/home/leet/FF/myanalysis-fastframes/Fit/condor_setup.sh"
ROOT_SETUP="/data/leet/build/root_build/bin/thisroot.sh"
TREX_SRC="/data/leet/TRExFitter"              # directory containing jobSchema.config
TREX_BIN="/data/leet/build/TRExFitter_build_cb/bin/trex-fitter"

echo "Host: $(hostname)"
echo "Start: $(date)"
echo "Config: $CONFIG"
echo "TRExFitter steps: $TREX_STEPS"
echo "Initial PWD: $PWD"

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

if [ ! -d "$TREX_SRC" ]; then
  echo "ERROR: TRExFitter source/runtime dir not found: $TREX_SRC" >&2
  exit 6
fi

if [ ! -f "${TREX_SRC}/jobSchema.config" ]; then
  echo "ERROR: jobSchema.config not found in TREX_SRC: $TREX_SRC" >&2
  echo "Find it with: find /data/leet /home/leet -name jobSchema.config 2>/dev/null" >&2
  exit 7
fi

source "$SETUP_SCRIPT"
source "$ROOT_SETUP"

if [ ! -f "${TREX_SRC}/version.txt" ]; then
  echo "custom ROOT 6.36.10 build $(date -Iseconds)" > "${TREX_SRC}/version.txt"
fi

cd "$TREX_SRC" || exit 8

echo "Runtime PWD: $PWD"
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