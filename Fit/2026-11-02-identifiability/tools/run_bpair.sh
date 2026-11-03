#!/bin/bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh >/dev/null 2>&1
export PYTHONDONTWRITEBYTECODE=1
R=2026-11-02-identifiability/results
for s in ttbar_nonallhad ttbar_nonallhad_Herwig ttbar_nonallhad_Sherpa; do
  timeout 3600 python3 -u 2026-11-02-identifiability/tools/project_bpair.py /data/leet/FFTutorial/sim_cali_postprocess_1_10/all/${s}_run3.root --output $R/BPAIR_${s}_run3.npz > $R/BPAIR_${s}_run3.log 2>&1
  echo "$s exit $?" >> $R/BPAIR_driver.log
done
