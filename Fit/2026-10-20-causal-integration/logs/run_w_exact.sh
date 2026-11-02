#!/usr/bin/env bash
for n in tt_hw_bnf3_wb tt_hw_bnf3_r1c_wb; do
  C=/data/leet/FF/campaign_outputs/causal_integration_20_10/$n/trex/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_$n.config
  /home/leet/FF/sim_cali_test/Fit/2026-10-20-causal-integration/tools/run_trex_candidate.sh $C /home/leet/FF/sim_cali_test/Fit/2026-10-20-causal-integration/logs/$n.log "python /home/leet/FF/sim_cali_test/Fit/2026-10-20-causal-integration/w/validate_wb_histograms.py --histograms /data/leet/FF/campaign_outputs/causal_integration_20_10/$n/trex/SIM_CAL_GN2v01_PCBT_HyPER_$n/Histograms --job SIM_CAL_GN2v01_PCBT_HyPER_$n --log /home/leet/FF/sim_cali_test/Fit/2026-10-20-causal-integration/logs/$n.log" || echo "$n FAILED" >> /home/leet/FF/sim_cali_test/Fit/2026-10-20-causal-integration/logs/run_w_exact.status
  echo "$n done $(date -Is)" >> /home/leet/FF/sim_cali_test/Fit/2026-10-20-causal-integration/logs/run_w_exact.status
done
