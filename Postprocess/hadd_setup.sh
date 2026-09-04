#!/usr/bin/env bash

# Standalone batch environment for Postprocess merge jobs.
export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
export ALRB_localConfigDir="$HOME/localConfig"

if [ ! -f "$ATLAS_LOCAL_ROOT_BASE/user/atlasLocalSetup.sh" ]; then
    echo "ERROR: Cannot find ATLASLocalRootBase" >&2
    return 1 2>/dev/null || exit 1
fi

source "$ATLAS_LOCAL_ROOT_BASE/user/atlasLocalSetup.sh"
asetup StatAnalysis,0.7,2026-08-27T2301 || return 1 2>/dev/null || exit 1
