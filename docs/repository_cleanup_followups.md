# Repository cleanup follow-ups

This is the conservative follow-up list after the generator/CvsLight diagnostic work. The canonical presentation subtree and all existing `Fit/20-9-Presentation` material were preserved. Generated Python bytecode cleanup from the previous pass is recorded in the inventory (291 unique `.pyc` paths; the live `Fit/.venv/` was excluded). The corresponding source modules remain. In this follow-up, one individually verified generated diagnostic subtree was archived; no historical ROOT file, Fit setting, source file, backup, or untracked analysis code was deleted.

The complete tracked/untracked/generated-file inventory is [`repository_cleanup_inventory.csv`](repository_cleanup_inventory.csv). The pre-cleanup source/configuration checkpoint is outside the repository at `/home/leet/sim_cali_test_precleanup_20260922_24d18e9/`.

## 1. Historical Fit settings — medium priority

- `Fit/settings/fullstat_run3/` — approximately 1.2 MB. This contains many completed-study and presentation-era settings, including `ttbar_base.ini`, the `presentation26_*` files, repaired settings, and many raw-GN2/D1c/CvsLight variants. Keep until each setting is mapped to its result directory and the associated physics question is closed. Safe to archive only after checking its `postprocess_root`, sample names, output directory, and any references in scripts or README files.
- `Fit/settings/legacy/` — approximately 890 kB. This is already the repository's designated legacy area. Retain it as recoverable historical configuration; do not modify old settings merely to satisfy current validation.
- `Fit/20-9-Presentation/settings/alt_mc/ttbar_optimal_sherpa_4NFb.ini` — untracked and protected presentation material. Keep until its result provenance is explicitly resolved; no automatic action is safe.

Treatment: requires a physics/provenance decision per setting. Do not archive all of `Fit/settings` as one unit.

## 2. Old fit results and generated TREx configurations — highest storage priority

- `Postprocess/diagnostics_output/fullstat_run3/fit_comparisons/` — approximately 2.7 GB. It contains multiple Zll, ttbar, combined, and rerun campaigns. Candidate subtrees include `presentation_rerun_20260919/`, `zll/`, and `ttbar/`, but they may be the only record of failed fits or alternative model decisions.
- `Postprocess/diagnostics_output/fullstat_run3/targeted_control_region_study/` — approximately 4.8 GB, including `inputs/`, continuation outputs, and `nf_truth/`. Preserve until the source ROOT production, settings, and fit logs are linked to each result.
- `Postprocess/diagnostics_output/fullstat_run3/standalone_fit_campaign_20260919_150255/` — approximately 523 MB, containing `settings/`, `fits/`, `comparisons/`, and logs. Archive only after confirming it is superseded by a reproducible campaign and retaining the settings/log provenance.
- `Postprocess/diagnostics_output/fullstat_run3/final_region_optimisation/` — approximately 61 MB. The `old_vs_new_*`, `c0*`, `zll_*`, `ttbar_sf_existing`, and `wprobe_origin` subtrees are historical study material, not disposable duplicates by name alone.
- `Postprocess/diagnostics_output/ttbar_generator_data_comparison/` — 10.0 MB and 144 files. This subtree had no active repository references; its complete contents, including `empty_pythia_categories.csv` and `empty_pythia_in_combined_fit.csv`, were compared with the canonical package and archived after copy/checksum verification. Archive: `/home/leet/sim_cali_test_archive_20260922_24d18e9/Postprocess/diagnostics_output/ttbar_generator_data_comparison/`. The archive manifest is `/home/leet/sim_cali_test_archive_20260922_24d18e9/archive_manifest.json`.

Treatment: the specific generator-comparison subtree is archived and removable from the active checkout. The larger result directories below remain `REVIEW`; each requires a result-by-result provenance check and checksum manifest before any archive/removal. No active Fit command, README, batch script, or unresolved physics comparison was found to reference the archived subtree.

## 3. Old diagnostic plots and numerical reports — medium priority

- `Fit/20-9-Presentation/plots/` — approximately 253 MB and protected by the task. Do not remove or relocate it merely because the new canonical output exists.
- `Fit/20-9-Presentation/plots/diagnostics/cvslight_and_sf_transfer/` — existing score, process-transfer, and truth-transfer outputs. The new package supersedes the presentation role of some files, but this directory contains a source contract and historical diagnostics; retain until the figures are explicitly migrated.
- `Postprocess/diagnostics_output/fullstat_run3/raw_gn2_presentation/`, `zll_score_study/`, `tagger_process_sf/`, `targeted_standalone_improvements/`, and `standalone_region_study/` — generated products with potentially unique study context. Compare tables and source settings before archiving.
- `Fit/20-9-Presentation/diagnostics/generator_and_cvslight/` — canonical new output. Keep `README.md` and `manifest.json`; generated `figures/`, `tables/`, and `validation/` are intentionally local presentation products and are not cleanup candidates.

Treatment: generated and reproducible products are safe to archive after checking the new manifest against the old provenance. Unique historical discrepancy plots should be retained.

## 4. Backup files and temporary artifacts — low/medium priority

- `Postprocess/diagnostics/fullstat_charm_study.py.bak.*` — 10 non-identical backups, about 1.1 MB total. They include `before_fast_zll_raw65`, `before_presentation_cleanup`, `before_projection_axis_fix`, and `broken_presentation_cleanup` variants. Keep until a content comparison identifies which physics changes are represented.
- `Postprocess/diagnostics/simple_probe_score_plots.py.before_composition_panel` — an untracked historical source variant. Keep; it may contain unique composition logic.
- Remaining `__pycache__` or `.pyc` files under `Fit/.venv/` and other environment-owned locations were not removed. They are disposable environment caches, but deleting them is unnecessary for this task and could perturb a live environment.

Treatment: non-identical backups require a code/physics comparison. Identical backups can be removed only after checksum verification and a retained pre-cleanup checkpoint. Temporary ROOT or log files in generated output remain review items because they may explain failed production. The temporary staging mechanism used by the maintained plotting runner leaves no staging directory after successful publication.

## 5. Redundant or unmaintained code — high decision risk

- `Postprocess/diagnostics/cvslight_and_sf_transfer.py` and the new `cvslight_truth_sf.py` now have distinct roles: the former contains the established score-transfer diagnostics and numerical helpers; the latter computes conditional tagged-efficiency SFs from joint truth parents. Do not merge or delete either without comparing their source populations and tests.
- `Postprocess/diagnostics/fullstat_charm_study.py`, `standalone_truth_diagnostics.py`, `tagger_process_sf.py`, `merge_sf_closure.py`, and `zll_probe_diagnostics.py` remain referenced by historical workflows or contain unique truth/reference conventions. Search maintained scripts and settings before considering archival.
- `Postprocess/diagnostics/run_ttbar_generator_comparison.py` is the maintained one-command entry point. Do not reintroduce the old scattered `Postprocess/diagnostics_output/ttbar_generator_data_comparison` runner as a second normal interface.

Treatment: requires a physics calculation and caller audit. Port unique behaviour and tests before any archival; filename similarity or lack of a literal import is insufficient.

## 6. Repository layout and naming — lower priority

- Generated outputs are split between `Postprocess/diagnostics_output/`, protected presentation plots, and historical campaign directories. Future work should migrate only after provenance is recorded, with `generator_and_cvslight` remaining the canonical destination for this diagnostic family.
- `Fit/settings/fullstat_run3/` has many long experiment-specific names. A future index or small README mapping settings to result directories would help, but do not introduce a schema or rename settings while active fits depend on them.
- Existing diagnostic entry points have different command-line conventions. Keep the new no-argument runner as the normal generator/CvsLight interface and audit other runners separately.

Treatment: targeted documentation and caller checks are safe. Broad reorganisation is not justified by this task.

## 7. External data and storage — retain

- `/data/leet/FFTutorial/sim_cali_postprocess_16_9/all` — approximately 14 GB; the verified Run-3 merged inputs used by the new package.
- `/data/leet/FFTutorial/sim_cali_postprocess_16_9/splitByPt` — approximately 132 MB; relevant to truth-parent and Fit reconstruction checks.
- `/data/leet/FFTutorial/sim_cali_postprocess_5_9/all` — approximately 13 GB; used by the active historical ttbar Fit settings and therefore important for provenance, but not the source of the new 16_9 generator package.
- `/data/leet/FFTutorial/sim_cali_postprocess_5_9/splitByPt` — approximately 187 MB; retained for the same reason.

Treatment: retain and do not relocate or delete as part of repository cleanup. The active ttbar settings still point to 5_9 while the new direct truth-parent diagnostic uses 16_9; this source distinction is recorded in the canonical manifest.
