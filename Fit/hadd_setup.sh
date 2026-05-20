export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
export ALRB_localConfigDir=$HOME/localConfig
source ${ATLAS_LOCAL_ROOT_BASE}/user/atlasLocalSetup.sh

asetup StatAnalysis,0.6,latest
# Override ROOT from asetup/StatAnalysis with your local ROOT
#source /data/leet/build/root_build/bin/thisroot.sh
