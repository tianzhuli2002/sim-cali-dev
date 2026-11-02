# Exact cluster3227911 shard contract

`EXPECTED_SHARDS.csv` lists270 exact output paths: nine Run3 signal samples ×30 native shards. Names follow the authoritative FastFrames `MainFrame.cc` contract: `<sample>_Njobs_30_jobIndex_<0..29>.root`. No other sample family is expected. No wildcard first-match selection or duplicate submission is allowed.

A scheduler success alone does not publish an output. Require ExitCode0, the exact nonempty file, ROOT open/non-zombie/non-recovered, all eight exact pre-tag parent classes/dimensions/axis domains, finite contents/errors, and full current85/77 content/SumW2/flow closure against the legacy selected parents in the same shard. Repeat correspondence to prior1_10 merged signal outputs after all new shards merge; in-shard closure alone does not prove identical production input coverage.

Example for an actually completed shard (do not run before its exact job succeeds):

```bash
python3 Postprocess/diagnostics/muon_tag_side_2_10/validate_fastframes.py \
 --source /data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/fullstat/ttbar_nonallhad_2023_Njobs_30_jobIndex_0.root \
 --sample ttbar_nonallhad_2023 \
 --config /data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/config/TtbarSingleLeptonCalibration.yml \
 --output Postprocess/diagnostics/muon_tag_side_2_10/execution/ttbar_nonallhad_2023_job0
```

Use the exact native environment in PREFLIGHT_VALIDATION.md. Zero-content shard parents must be explained by the exact shard input accounting, not silently accepted or substituted. Production output-size/runtime growth must be recorded from first completed shards; tiny-pilot timing cannot stand in for that measurement.
