#!/usr/bin/env bash

usage() {
  echo "Usage: trex-fit.sh /path/to/config.config [steps] [trex-fitter options]"
  echo
  echo "Examples:"
  echo "  trex-fit.sh config.config            # hwf"
  echo "  trex-fit.sh config.config w"
  echo "  trex-fit.sh config.config f"
  echo "  trex-fit.sh config.config f 'FitResultsRootFile=seed.root'"
}

if [ $# -lt 1 ] || [ $# -gt 3 ]; then
  usage
  exit 1
fi


CONFIG="$1"

if [ ! -f "$CONFIG" ]; then
  echo "ERROR: config file does not exist: $CONFIG" >&2
  exit 2
fi

CONFIG="$(readlink -f "$CONFIG")"
TREX_STEPS="${2:-hwf}"
TREX_OPTIONS="${3:-}"

# The ROOT build and the TRExFitter executable and source tree of the fits (site-specific; one coherent pair).
: "${ROOT_SETUP:?export ROOT_SETUP=/path/to/root/bin/thisroot.sh (the ROOT that trex-fitter is linked against)}"
: "${TREX_BIN:?export TREX_BIN=/path/to/trex-fitter}"
: "${TREX_RUNTIME:?export TREX_RUNTIME=/path/to/TRExFitter (source tree with version.txt and jobSchema.config)}"

echo "Host: $(hostname)"
echo "Start: $(date)"
echo "Config: $CONFIG"
echo "TRExFitter steps: $TREX_STEPS"
echo "TRExFitter options: $TREX_OPTIONS"
echo "PWD: $PWD"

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

# thisroot.sh shell detection can fail after StatAnalysis setup.  The wrapper
# declares one custom TREx/ROOT pair: enforce that pair before loading C++ code.
ROOT_BIN_DIR="$(dirname "$ROOT_SETUP")"
ROOT_RUNTIME_DIR="$(dirname "$ROOT_BIN_DIR")"
ROOT_LIB_DIR="$ROOT_RUNTIME_DIR/lib"
if [ ! -x "$ROOT_BIN_DIR/root-config" ] || [ ! -f "$ROOT_LIB_DIR/libCore.so" ]; then
  echo "ERROR: declared ROOT runtime is incomplete: $ROOT_RUNTIME_DIR" >&2
  exit 5
fi
export ROOTSYS="$ROOT_RUNTIME_DIR"
# StatAnalysis exports headers for a different ROOT release.
export ROOT_INCLUDE_PATH="$ROOT_RUNTIME_DIR/include"
export PATH="$ROOT_BIN_DIR:$PATH"
export LD_LIBRARY_PATH="$ROOT_LIB_DIR:${LD_LIBRARY_PATH:-}"

echo "ROOTSYS=$ROOTSYS"
"$ROOT_BIN_DIR/root-config" --version || exit 5
LINKED_LIBRARIES="$(ldd "$TREX_BIN")" || exit 6
if printf '%s\n' "$LINKED_LIBRARIES" | grep -q 'not found'; then
  echo "ERROR: TREx has unresolved runtime libraries:" >&2
  printf '%s\n' "$LINKED_LIBRARIES" >&2
  exit 6
fi
mapfile -t ROOT_LINKS < <(printf '%s\n' "$LINKED_LIBRARIES" | awk '
  $1 ~ /^lib(Core|RIO|Hist|Tree|Roo|MathCore|Thread|Imt|Matrix|ROOT|Minuit|Graf|Gpad|Net|Physics)/ && $2 == "=>" {print $3}')
if [ "${#ROOT_LINKS[@]}" -eq 0 ]; then
  echo "ERROR: no linked ROOT libraries found for $TREX_BIN" >&2
  exit 6
fi
for LIBRARY in "${ROOT_LINKS[@]}"; do
  RESOLVED_LIBRARY="$(readlink -f "$LIBRARY")"
  case "$RESOLVED_LIBRARY" in
    "$ROOT_LIB_DIR"/*) ;;
    *) echo "ERROR: TREx ROOT library is outside declared runtime: $LIBRARY -> $RESOLVED_LIBRARY" >&2
       exit 6 ;;
  esac
done
echo "Validated TREx ROOT/RooFit runtime libraries:"
printf '%s\n' "${ROOT_LINKS[@]}"

echo
echo "Running:"
echo "  $TREX_BIN $TREX_STEPS $CONFIG $TREX_OPTIONS"
echo

if [ -n "$TREX_OPTIONS" ]; then
  "$TREX_BIN" "$TREX_STEPS" "$CONFIG" "$TREX_OPTIONS"
else
  "$TREX_BIN" "$TREX_STEPS" "$CONFIG"
fi
status=$?

echo
echo "End: $(date)"
echo "Exit status: $status"

exit "$status"