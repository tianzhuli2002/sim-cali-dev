# Signal-only production status

Cluster3227911 completed all270 signal jobs with authoritative ExitCode0. All270 shard gates now PASS; the maintained three-signal merge is running (handle81201, execution/signal_merge.log). No data/background or Run2 production was prepared or launched. Historical scheduler checkpoints below describe the resolved initial idle state.

`FULLSTAT_SIGNAL_INPUT_AUDIT.csv` proves all 9049 explicit local files exist for the nine Run3 samples (Sherpa, PP, PH ×2022/2023/2024). Input metadata is `/home/leet/FF/metadata_sim_cali_10_6/{filelist.txt,sum_of_weights.txt}`. The frozen operator YAML is `/data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/config/TtbarSingleLeptonCalibration.yml`, copied from the now-validated maintained YAML with only histogram output changed to the new root's `fullstat/` directory.

Native file sharding uses `--split_n_jobs 30 --job_index 0..29`; each sample is named exactly. `/home/leet/FF/tagSide_2_10_jobs/samples.txt` contains 270 native jobs. `/home/leet/FF/tagSide_2_10_jobs/run.sh` initialises the exact compiled FastFrames release and runs 2 threads. `submit.sub` requests 2 CPUs and 32GB/job, uses shared filesystem paths, and propagates failures through `set -eo pipefail` plus `exec`. `bash -n` passed. `condor_submit -dry-run /home/leet/FF/tagSide_2_10_jobs/dry-run.ads /home/leet/FF/tagSide_2_10_jobs/submit.sub` produced 270 valid ads, with no real submission.

The generic upstream batch_submit helper is not used: it sources a copied `CustomClassForBatch/build/setup.sh` without building the copied custom class. The explicit wrapper uses the already validated install instead. The install is shared and must not be rebuilt while the campaign is active.

After the downstream gate passes, the exact submission is:

```bash
condor_submit /home/leet/FF/tagSide_2_10_jobs/submit.sub
```

Do not overwrite 1_10 merged/split inputs. Merge the signal shards only into `/data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10`, then perform the tag-selection source scan before considering any data/background production. All current-selection equivalence checks must be repeated on full-stat merged signal parents before interpreting the scan.

## Read-only resume audit 2026-10-02

`condor_q 3227911.0 -better-analyze` proves the idle condition is a scheduler match failure: `TARGET.FileSystemDomain == MY.FileSystemDomain` rejects every slot. The job domain is nfs.af.uchicago.edu; workers advertise machine domains.115 slots otherwise match CPU/memory, but zero match the domain requirement. Exact evidence is in execution/cluster 3227911_better_analyze.txt. No scheduler mutation, restart or duplicate submission was made by this audit.

Existing successful cluster 3217949 logs prove local AF workers c096/c007 run absolute home FastFrames paths and write shared data outputs. Running download job 3207474 on c074 also executes its shared/data download script. Direct SSH to c001 was denied, so direct remote stat is not claimed. A proposed in-place Requirements edit retaining CPU/memory/disk/Arch/OS and restricting numeric c*.af.uchicago.edu workers was sent to the main task for review. No external MWT2 worker is proposed.

Full-stat schema and timing evidence remains pending until an exact existing shard job completes. 270 exact filenames and a validation command are recorded in execution/EXPECTED_SHARDS.csv and SHARD_VALIDATION_CONTRACT.md. CODE_STRUCTURE_AUDIT.md proves all eight snapshot schemas equal the live maintained pre-tag parents.

## Verified production checkpoint

Cluster 3227911 now has 270 authoritative history records, all JobStatus 4/ExitCode 0, with no live jobs. The in-place scheduler repair was performed by the main task and is documented in execution/3227911_scheduler_repair.md. No duplicate campaign was submitted. Full-stat structural validation is running under the exact 270-shard contract; the current log is execution/all270_validation.log.

First PP 2022 shard 3 passes all eight exact schemas and 85/77 contents/SumW2/flow reproduction. Its explicit -1 tag sentinel has SumW 5.6894 and SumW2 1.0307 (~0.026% pre-tag yield); physical tag selections exclude it. The validator was corrected to preserve this declared invalid category, report it, and reject unknown 0/other encodings. Synthetic retained -1/exclusion/unknown 0 tests passed. The source scanner similarly records known invalid tag/probe bins in TAG_SELECTION_EXCLUDED_ACCOUNTING.csv; it no longer incorrectly requires zero -1 occupancy. Production code was not changed.

All 270 file-size/runtime comparisons against exact matching 1_10 shards are in execution/FULLSTAT_RUNTIME_STORAGE_COMPARE.csv. Whole-file storage grew 2.238–2.589 times by period/sample; median observed runtime ratios range 0.957–1.313. Worker and campaign load differ, so these runtime ratios are operational comparisons, not controlled causal measurements. No background/data production is justified by these transport checks.

## Final shard gate and merge checkpoint

All270 exact shards pass eight-family full sparse current85/77 and prior1_10 content/SumW2/flow/entry comparisons. First validator was killed with exit137 after216 successful per-shard gates because TKey.ReadObj heap histograms lacked Python ownership; explicit ownership/freeing fixed memory (resume RSS~0.7GB). Remaining54 finished exit0. First216 quantitative rows were not flushed and are unavailable; immutable first216_validation.log records completed gate evidence, not fabricated metrics. FULLSTAT_SHARD_GATE.csv covers270 with explicit evidence routes; FULLSTAT_SHARD_VALIDATION.csv contains432 family rows for the resumed54. All432 first216 new/prior sources predate frozen prelaunch history capture04:08:27; FIRST216_SOURCE_IDENTITY_AUDIT.csv records timestamps/sizes, not cryptographic identity. Production files were never modified by validation.

Authorized maintained local merge started after this gate, using one hadd process and64GB request into only the three new Run3 signal files. Independent24-family merged sparse equality against actual1_10 merged signals is mandatory before fullstat source interpretation. Handoff: execution/SIGNAL_MERGE_HANDOFF.md.
