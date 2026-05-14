#!/bin/bash
set -euo pipefail

CONFIG="${1:?Usage: $0 /path/to/config.config}"

echo "Host: $(hostname)"
echo "Start: $(date)"
echo "Config: $CONFIG"
echo "PWD: $PWD"

source /home/leet/FF/myanalysis-fastframes/Fit/condor_setup.sh
source /data/leet/build/root_build/bin/thisroot.sh

echo "ROOTSYS=$ROOTSYS"
root-config --version
ldd /data/leet/build/TRExFitter_build_cb/bin/trex-fitter | grep -E "ROOT|RooFit|HistFactory" || true

/data/leet/build/TRExFitter_build_cb/bin/trex-fitter hwf "$CONFIG"

echo "End: $(date)"