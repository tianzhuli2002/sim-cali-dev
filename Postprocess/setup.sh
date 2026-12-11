#!/usr/bin/env bash

# Standalone Postprocess environment: repository imports (including the shared plotting style in Fit/src)
# plus ROOT/PyROOT.
POSTPROCESS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
POSTPROCESS_REPO_ROOT="$(dirname "$POSTPROCESS_DIR")"
export PYTHONPATH="$POSTPROCESS_REPO_ROOT:$POSTPROCESS_DIR:$POSTPROCESS_REPO_ROOT/Fit/src:${PYTHONPATH:-}"

if ! python3 -c 'import ROOT' >/dev/null 2>&1; then
    POSTPROCESS_HAD_ERREXIT=0
    POSTPROCESS_HAD_NOUNSET=0
    case $- in *e*) POSTPROCESS_HAD_ERREXIT=1 ;; esac
    case $- in *u*) POSTPROCESS_HAD_NOUNSET=1 ;; esac
    set +eu

    export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
    if [ ! -f "$ATLAS_LOCAL_ROOT_BASE/user/atlasLocalSetup.sh" ]; then
        echo "ERROR: Cannot find ATLASLocalRootBase; Postprocess requires PyROOT" >&2
        return 1 2>/dev/null || exit 1
    fi
    source "$ATLAS_LOCAL_ROOT_BASE/user/atlasLocalSetup.sh"
    lsetup root

    if [ "$POSTPROCESS_HAD_ERREXIT" -eq 1 ]; then set -e; fi
    if [ "$POSTPROCESS_HAD_NOUNSET" -eq 1 ]; then set -u; fi
fi

if ! python3 -c 'import ROOT' >/dev/null 2>&1; then
    echo "ERROR: Postprocess environment cannot import PyROOT" >&2
    return 1 2>/dev/null || exit 1
fi

unset POSTPROCESS_DIR POSTPROCESS_REPO_ROOT
unset POSTPROCESS_HAD_ERREXIT POSTPROCESS_HAD_NOUNSET
