export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
export ALRB_localConfigDir=$HOME/localConfig
source ${ATLAS_LOCAL_ROOT_BASE}/user/atlasLocalSetup.sh
asetup StatAnalysis,0.6,latest

#lsetup "root 6.34.04-x86_64-el9-gcc13-opt" #on chicago for config gen
#asetup StatAnalysis,0.4,latest
#asetup StatAnalysis,0.4.0
#asetup StatAnalysis,0.3,latest

#lsetup "python 3.9.18-x86_64-el9" #only on lxplus
# Intentionally do NOT update submodules here.
# This avoids resetting `comb_CDI` to the parent repo pinned commit when sourcing.
# git submodule update --init --recursive

# if [ ! -d ".venv" ]; then
#     echo "setting up virtual environment and activating it"
#     python3 -m venv .venv && source .venv/bin/activate
#     pip install -r /home/sdellasa/QT_SimCalib/fastframes/SimCalibFrame/Fit/requirements
# else
#     echo "virtual environment already set, activating it"
#     source .venv/bin/activate
# fi

