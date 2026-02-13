#!/bin/bash
# export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
# export ALRB_localConfigDir=$HOME/localConfig
# source ${ATLAS_LOCAL_ROOT_BASE}/user/atlasLocalSetup.sh
# source /home/sdellasa/miniforge3/bin/activate myAnaEnv

source /home/sdellasa/QT_SimCalib/fastframes/SimCalibFrame/Fit/condor_setup.sh
pip install -e .

#Here insert your command
trex-fitter hwf /data/leet/FFTutorial/myanalysis-fastframes/Fit/trex-output-sim/configs_pcbt/config_PCBT_HyPER_Zll_test.config 
#/data/sdellasa/QT_SimCalib/trex-output-sim/configs_pcbt/config_PCBT_HyPER_0p0025_HyPERCut_cst65WPlSF.config
#trex-fitter hwdfp /data/sdellasa/QT_SimCalib/trex-output-sim/configs_pcbt/config_PCBT.config