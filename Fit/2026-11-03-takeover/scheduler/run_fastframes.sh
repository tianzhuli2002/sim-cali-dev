#!/bin/bash
set -o pipefail
cd /home/leet/FF/sim_cali_test/Fit
# FastFrames needs the release, not the Fit editable package installation.
export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
source /cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase/user/atlasLocalSetup.sh || exit 1
asetup StatAnalysis,0.8.0 || exit 1
source /cvmfs/sft.cern.ch/lcg/releases/gcc/14.3.0-c8dfb/x86_64-el9/setup.sh
source /cvmfs/atlas.cern.ch/repo/sw/software/0.8/StatAnalysis/0.8.0/InstallArea/x86_64-el9-gcc14-opt/setup.sh
source /home/leet/FF/build/setup.sh || exit 1
export LD_LIBRARY_PATH=/home/leet/FF/install_canonical_ttbar_smoke/lib:${LD_LIBRARY_PATH:-}
export PYTHONDONTWRITEBYTECODE=1
python3 -u /home/leet/FF/fastframes/python/FastFrames.py --config /home/leet/FF/sim_cali_test/Fit/2026-10-31-research-audit/z_joint_production/joint_mc.yml --samples "^${1}$" --step h --split_n_jobs "$2" --job_index "$3" --ncpus 2 --no_progress_bar
