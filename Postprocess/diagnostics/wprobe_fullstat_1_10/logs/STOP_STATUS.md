# W-probe full-stat Postprocess stop status

Snapshot: 2026-10-01T11:10:44-05:00

## Stop action

The broad command was running when the stop request arrived. Exact owned tree:

- PID 261643: campaign shell running `python3 Postprocess/runPostprocessing.py make-inputs ttbar --config Postprocess/configs/postprocess.yml --resume --workers 2 --validation full | tee .../make_inputs_initial.log`.
- PID 261779: the matching `make-inputs` Python process.
- PID 261787: its multiprocessing resource tracker.
- PIDs 1042339 and 1047162: its two `multiprocessing.spawn` workers.
- PID 261780: this command's `tee` process.

SIGTERM was sent to PID 261779 and its three identified Python children (261787, 1042339, 1047162). After a five-second wait, the task shell and `tee` had exited naturally. A subsequent process-list check found no matching command or listed PID. No SIGKILL was needed. No unrelated `spawn_main` process was signalled.

## PUBLISHED_AND_VALIDATED

These canonical `splitByPt` outputs were reported as atomically published after full validation and compact-parent closure in the current work session. The earlier progress note explicitly records 146 compact-parent closure checks for the Run-2 products; the Run-3 Herwig report records 28,556 histogram checks and the W auxiliary projection closure checks.

- `W_jets_Sherpa_run2.root` — 30,582,234 bytes; mtime 2026-10-01T09:44:17-05:00
- `Z_jets_Sherpa_run2.root` — 31,097,500 bytes; mtime 2026-10-01T09:53:57-05:00
- `data_run2.root` — 3,086,426 bytes; mtime 2026-10-01T08:42:56-05:00
- `data_run3.root` — 3,099,786 bytes; mtime 2026-10-01T09:58:51-05:00
- `diboson_run2.root` — 30,274,838 bytes; mtime 2026-10-01T09:59:03-05:00
- `single_top_run2.root` — 30,129,188 bytes; mtime 2026-10-01T09:52:52-05:00
- `ttbar_nonallhad_Herwig_run2.root` — 33,015,158 bytes; mtime 2026-10-01T09:25:13-05:00
- `ttbar_nonallhad_Herwig_run3.root` — 32,990,040 bytes; mtime 2026-10-01T10:40:34-05:00
- `ttbar_nonallhad_run2.root` — 32,597,564 bytes; mtime 2026-10-01T09:18:58-05:00

## PUBLISHED_BUT_NOT_RECHECKED

These ROOT files existed in the canonical `splitByPt` directory at stop time but were not established as successfully revalidated against the current configuration by this stopped `make-inputs` run. This category includes files outside its active ttbar rebuild scope. Their existence is not a validation claim.

- `W_jets_Sherpa_run3.root` — 7,980,554 bytes; mtime 2026-10-01T07:38:36-05:00
- `Z_jets_Sherpa_run3.root` — 8,157,839 bytes; mtime 2026-10-01T07:38:40-05:00
- `Zll_VBS_run2.root` — 1,522,684 bytes; mtime 2026-10-01T07:17:47-05:00
- `Zll_VBS_run3.root` — 2,027,713 bytes; mtime 2026-10-01T07:17:47-05:00
- `Zll_WZ_run2.root` — 1,522,459 bytes; mtime 2026-10-01T07:17:47-05:00
- `Zll_WZ_run3.root` — 2,015,524 bytes; mtime 2026-10-01T07:17:47-05:00
- `Zll_W_jets_Sherpa_run2.root` — 1,501,134 bytes; mtime 2026-10-01T07:17:47-05:00
- `Zll_W_jets_Sherpa_run3.root` — 1,505,603 bytes; mtime 2026-10-01T07:17:47-05:00
- `Zll_ZZ_run2.root` — 1,522,613 bytes; mtime 2026-10-01T07:17:47-05:00
- `Zll_ZZ_run3.root` — 2,032,807 bytes; mtime 2026-10-01T07:17:47-05:00
- `Zll_Z_jets_MadGraph_run2.root` — 1,522,889 bytes; mtime 2026-10-01T07:17:47-05:00
- `Zll_Z_jets_MadGraph_run3.root` — 2,042,434 bytes; mtime 2026-10-01T07:17:48-05:00
- `Zll_Z_jets_SherpaShape_MadGraphYield_run3.root` — 1,999,358 bytes; mtime 2026-10-01T07:17:48-05:00
- `Zll_Z_jets_Sherpa_run2.root` — 1,522,820 bytes; mtime 2026-10-01T07:17:48-05:00
- `Zll_Z_jets_Sherpa_run3.root` — 2,050,568 bytes; mtime 2026-10-01T07:17:48-05:00
- `Zll_data_run2.root` — 374,467 bytes; mtime 2026-10-01T07:17:48-05:00
- `Zll_data_run3.root` — 432,092 bytes; mtime 2026-10-01T07:17:48-05:00
- `Zll_single_top_run2.root` — 1,514,175 bytes; mtime 2026-10-01T07:17:48-05:00
- `Zll_single_top_run3.root` — 1,798,018 bytes; mtime 2026-10-01T07:17:48-05:00
- `Zll_ttbar_run2.root` — 1,520,736 bytes; mtime 2026-10-01T07:17:48-05:00
- `Zll_ttbar_run3.root` — 1,965,773 bytes; mtime 2026-10-01T07:17:48-05:00
- `diboson_run3.root` — 8,403,186 bytes; mtime 2026-10-01T07:38:44-05:00
- `single_top_run3.root` — 8,202,825 bytes; mtime 2026-10-01T07:38:44-05:00
- `ttbar_nonallhad_Sherpa_run3.root` — 9,183,146 bytes; mtime 2026-10-01T07:39:22-05:00
- `ttbar_nonallhad_run3.root` — 9,331,688 bytes; mtime 2026-10-01T07:39:31-05:00

## TEMPORARY_INCOMPLETE

No temporary workspace was deleted. File existence alone does not establish validity.

- `/data/leet/FFTutorial/sim_cali_postprocess_1_10/splitByPt/.ttbar_nonallhad_Sherpa_run3.split-qa9_ohb1`
  - `output/ttbar_nonallhad_Sherpa_run3.root` — 11,230,120 bytes; mtime 2026-10-01T11:08:45-05:00
- `/data/leet/FFTutorial/sim_cali_postprocess_1_10/splitByPt/.ttbar_nonallhad_run3.split-ui88jimh`
  - `generation_status.json` — 583 bytes; mtime 2026-10-01T11:01:05-05:00
  - `output/ttbar_nonallhad_run3.root` — 33,946,203 bytes; mtime 2026-10-01T11:01:05-05:00

Specific state at stop:

- `.ttbar_nonallhad_run3.split-ui88jimh/output/ttbar_nonallhad_run3.root` had a generation status with `ok: true`, including 22,600 W auxiliary objects and 720 auxiliary closure checks. The interactive command had advanced to full validation (`opening generated output`, `checking ROOT structure`, `starting streaming closure`) when stopped. There was no completed validation status, and it was not atomically published by this attempt.
- `.ttbar_nonallhad_Sherpa_run3.split-qa9_ohb1/output/ttbar_nonallhad_Sherpa_run3.root` existed without a generation status file when stopped. Its worker was still active; treat it as incomplete generation. It was not validated or published by this attempt.

## NOT_ATTEMPTED

- The final `check --stage inputs` command.
- Baseline histogram reproduction comparison.
- Source-level W-probe diagnostic scans, pre-fit candidate freeze, support audit, and all W00/W10/W11/W20/W30 candidate fits.
- No merge or FastFrames production was run.

## UNKNOWN

- Validation status of the `PUBLISHED_BUT_NOT_RECHECKED` files under the updated canonical config. The final input check did not run.
- Whether either temporary ROOT output would pass full validation; neither was allowed to finish that stage.

## Worker errors observed

The run printed an electron selection inventory mismatch while validating a pre-existing cached output: old CvsB child keys at threshold 0.80 / WAnti90 were present where the new requested inventory expected B1 `WMax2` children and the configured base-selection CvsB threshold 0.70. This was the stale-cache rejection that caused regeneration under `--resume`; it was not a reported failure of the two in-flight newly generated outputs. The PP generation status itself reported `ok: true`; its validation was interrupted. The Sherpa temporary generation had no completion status. No other worker error was observed before termination.

## Repository and disk status

Branch: `refactor/p2-full-architecture`

`git diff --check` exit code: 0. Output: `no whitespace errors`

Current `git status --short`:

```text
 M Calibrator/Variables.h
 M FastFramesConfig/TtbarSingleLeptonCalibration.yml
 M Fit/README.md
 M Fit/condor_submit.sh
 M Fit/setup.sh
 M Fit/src/config_tools/arguments_utils.py
 M Fit/src/config_tools/blep_model.py
 M Fit/src/config_tools/effmc_utils.py
 M Fit/src/config_tools/fit_settings.py
 M Fit/src/config_tools/fit_yield_contract.py
 M Fit/src/config_tools/generate_config.py
 M Fit/src/config_tools/normfactor_policy.py
 M Fit/src/config_tools/normfactor_renderer.py
 M Fit/src/config_tools/normfactor_semantics.py
 M Fit/src/config_tools/parameter_policy.py
 M Fit/src/config_tools/region_renderer.py
 M Fit/src/config_tools/region_splits.py
 M Fit/src/config_tools/sample_renderer.py
 M Fit/src/config_tools/sf_samples.py
 M Fit/src/config_tools/trex_model.py
 M Fit/src/config_tools/wprobe_model.py
 M Fit/src/config_tools/zll_model.py
 M Fit/src/plot_tools/correlation.py
 M Fit/src/plot_tools/normfactor_truth.py
 M Fit/src/plot_tools/readCDI.py
 M Fit/src/plot_tools/sf_plot_style.py
 M Fit/src/workflow_tools/genconfig_alt.py
 M Postprocess/README.md
 M Postprocess/compact_projection.py
 M Postprocess/configs/postprocess.yml
 M Postprocess/hadd_setup.sh
 M Postprocess/postprocess_context.py
 M Postprocess/postprocess_split.py
 M Postprocess/postprocess_validation.py
 M Postprocess/projection_core.py
 M Postprocess/ttbar_projection.py
 M Root/TtbarSingleLeptonCalibrationFrame.cc
 M Root/Variables.cc
 M sample_naming.py
 M selection_catalogue.py
 M tests/test_fit_interface.py
 M tests/test_postprocess_split_optimisation.py
 M tests/test_projection_harness.py
 M tests/test_trex_model_contract.py
 M tests/test_zll_65_policy.py
 M tools/generate_synthetic_ttbar_parents.py
?? Fit/20-9-Presentation/audit/
?? Fit/20-9-Presentation/audit_bundle_inventory.json
?? Fit/20-9-Presentation/audit_manifest.json
?? Fit/20-9-Presentation/diagnostics/
?? Fit/20-9-Presentation/inputs/
?? Fit/20-9-Presentation/logs/
?? Fit/20-9-Presentation/plots/
?? Fit/20-9-Presentation/presentation_plots/
?? Fit/20-9-Presentation/settings/alt_mc/combined_alt_mc_floatSFl_g10.ini
?? Fit/20-9-Presentation/settings/alt_mc/combined_alt_mc_floatSFl_g10_new.ini
?? Fit/20-9-Presentation/settings/alt_mc/sherpa_closure_discrimination_22_9/C90_08.ini
?? Fit/20-9-Presentation/settings/alt_mc/sherpa_closure_discrimination_22_9/diagnostic_profiles/
?? Fit/20-9-Presentation/settings/alt_mc/ttbar_sherpa_complement.ini
?? "Fit/20-9-Presentation/settings/alt_mc/zll_direct_cvslight_only copy.ini"
?? Fit/20-9-Presentation/settings/alt_mc/zll_direct_optimal_pythia2sherpa.ini
?? Fit/20-9-Presentation/settings/combined_alt_mc_floatSFl_g10.ini
?? Fit/2026-10-01-fit-campaign/
?? Fit/2026-10-01-wprobe-information-campaign/
?? Fit/settings/examples/
?? Fit/settings/fullstat_run3/experimental/
?? Fit/src/config_tools/resolved_settings.py
?? Fit/src/config_tools/wprobe_observation.py
?? Postprocess/blep_wmax_projection.py
?? Postprocess/configs/sherpa_closure_c90_08.yml
?? Postprocess/configs/sherpa_closure_discrimination_22_9.yml
?? Postprocess/configs/tagged_mlb_lowpt.yml
?? Postprocess/configs/ttbar_wprobe_primitives.yml
?? Postprocess/diagnostics/c77_bias_attribution.py
?? Postprocess/diagnostics/canonical_ttbar_study.py
?? Postprocess/diagnostics/final_ttbar_preflight.py
?? Postprocess/diagnostics/tagged_mlb_study.py
?? Postprocess/diagnostics/wprobe_candidate_smoke.py
?? Postprocess/diagnostics/wprobe_chain_smoke.py
?? Postprocess/diagnostics/wprobe_fullstat_1_10/
?? Postprocess/tagged_mlb.py
?? Postprocess/wprobe_auxiliary.py
?? Postprocess/wprobe_candidates.py
?? docs/repository_cleanup_followups.md
?? docs/repository_cleanup_inventory.csv
?? docs/repository_cleanup_next_actions.md
?? tests/check_w_reconstruction_variables.py
?? tests/compare_blep_complement_reference.py
?? tests/test_blep_wmax_projection.py
?? tests/test_blep_wmax_transfer.py
?? tests/test_c77_bias_attribution.py
?? tests/test_semantic_settings_interface.py
?? tests/test_tagged_mlb.py
?? tests/test_wprobe_auxiliary.py
?? tests/test_wprobe_candidates.py
?? ttbar_four_fit_truth_sf_20_40.csv
?? ttbar_four_fit_truth_sf_all_pt.csv
?? wprobe_candidate_catalogue.py
```

Current disk usage:

```text
14G	/data/leet/FFTutorial/sim_cali_postprocess_1_10
152M	/data/leet/FFTutorial/sim_cali_fit_1_10
```

The stop procedure did not delete or alter any published ROOT file or temporary workspace. The current `MAKE_INPUTS_PROGRESS.md` predates the last publication/worker states; this report supersedes it for stop-time status.
