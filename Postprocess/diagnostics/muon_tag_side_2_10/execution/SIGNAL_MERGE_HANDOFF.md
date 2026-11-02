# Frozen signal-only merge handoff

TASK_ID=TAGSIDE_3227911_VALIDATE_THEN_MERGE
HEAD=ee89e95379bfc23b41bc7a1834a1e46db77c6ddf
CLUSTER=3227911
INPUT_SHARDS=execution/EXPECTED_SHARDS.csv (270 exact paths)
FROZEN_FASTFRAMES_CONFIG=/data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/config/TtbarSingleLeptonCalibration.yml
POSTPROCESS_CONFIG=/data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10/config/postprocess_signal.yml
OUTPUT_ROOT=/data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10

The source code and YAML remain dirty as recorded by CODE_STRUCTURE_AUDIT; the operator snapshot's regions/samples equal maintained production. Only output paths were changed. All 270 submitted jobs are terminal ExitCode0 in the captured Condor history. Scheduler matching was repaired in place, never resubmitted.

Do not merge until `validate_shards.py` finishes all 270 exact files. It requires non-zombie/non-recovered ROOT, all eight exact schemas, finite contents/SumW2, nonzero analyzed support, known categorical encoding, pre-tag→current85/77 closure, and current-selected equality against each exact prior1_10 shard in contents/SumW2/flows/entries. A known -1 sentinel is retained/reported and fails every physical tag selection; other unexpected ranks fail. Outputs: FULLSTAT_SHARD_VALIDATION.csv and FULLSTAT_SHARD_RUNTIME_STORAGE.csv. Each source sample must have all native indices 0..29 exactly once.

The operator config contains only three Run3 signal merge targets (Sherpa, PP, PH). Run through the one maintained interface, using the native ROOT environment:

```bash
python3 Postprocess/runPostprocessing.py merge ttbar \
 --config /data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10/config/postprocess_signal.yml --local
```

Expected artifacts are exactly `all/ttbar_nonallhad_Sherpa_run3.root`, `all/ttbar_nonallhad_run3.root`, and `all/ttbar_nonallhad_Herwig_run3.root`. No data/background/Run2 is included. Existing 1_10 output is never overwritten. The merge config requests one hadd job and 64GB; head-node available memory was 165GiB at preparation, so do not run three simultaneous local merges. The maintained merger owns shard-family completeness, temporary output and subprocess failure propagation.

On success, validate merged selected 85/77 parents against the prior three 1_10 merged ROOT signals, then run the exact source scan command in SOURCE_SCAN_CONTRACT.md. Do not interpret tighter selections before that gate. No automatic retry: if any validator or merge fails, inspect the exact source/sample/parent/bin context and return to reasoning. Never restart the completed FastFrames cluster. GPT-6 Luna execution routing is unavailable under the current thread limit; these exact commands may be continued by the current model without inventing a switch.

Input coverage: the frozen source metadata contains 9049 existing signal files; the nine explicit sample names/DSIDs/campaigns are in FULLSTAT_SIGNAL_INPUT_AUDIT.csv. Native Utils::selectedFileList uses a deterministic modulo 30 assignment; the complete index set partitions every file, without max_event in the submitted command. Native no_progress_bar outputs do not persist the all-input read-event counter. The all-shard prior selected entries and complete selected histogram equality are direct evidence for analyzed event coverage; they must not be described as an independently measured all-input event counter.

Memory recovery: first validator exited137 after216 completed per-shard PASS gates. Remaining54 resume uses explicit first216 log with all432 corresponding new/prior nonempty files predating frozen prelaunch history capture04:08:27. This guards modification timestamps, not cryptographic content identity. First216 quantitative CSV details were not flushed and remain unavailable; their scientific closure evidence is the immutable per-shard log. Newly resumed54 retain quantitative tables; FULLSTAT_SHARD_GATE.csv joins all270 gate evidence. ROOT TKey.ReadObj heap ownership is now explicitly assigned and freed per parent; production outputs are unchanged.

After maintained merge, run independent complete sparse-cell checks (all24 families, flows included), not projections alone:
```bash
python3 Postprocess/diagnostics/muon_tag_side_2_10/validate_merged.py \
 --input-root /data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10/all \
 --prior-root /data/leet/FFTutorial/sim_cali_postprocess_1_10/all \
 --config /data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/config/TtbarSingleLeptonCalibration.yml \
 --output Postprocess/diagnostics/muon_tag_side_2_10/execution/MERGED_SIGNAL_VALIDATION.csv
```
Expected: every exact selected sparse cell and SumW2 matches prior selected parents, all pretag85/77 projections close, and selected entry counts match. Known-1 sentinel content/error is reported separately. If any failure, do not scan or retry blindly.
