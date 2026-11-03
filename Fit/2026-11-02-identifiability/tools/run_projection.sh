#!/bin/bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh >/dev/null 2>&1
export PYTHONDONTWRITEBYTECODE=1
for s in ttbar_nonallhad ttbar_nonallhad_Herwig ttbar_nonallhad_Sherpa single_top; do
  python3 -u 2026-11-02-identifiability/tools/project_w_tag_states_sv.py --input-dir /data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/fullstat_valid_3246647 --sample $s --years 2022 2023 2024 --output 2026-11-02-identifiability/results/W_SV_${s}_run3.npz > 2026-11-02-identifiability/results/W_SV_${s}_run3.log 2>&1 &
done
wait
