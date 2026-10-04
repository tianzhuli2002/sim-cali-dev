# Prioritised repository cleanup next actions

The only follow-up cleanup completed in this pass was the verified archive of the old generator-comparison output. The new canonical package is `Fit/20-9-Presentation/diagnostics/generator_and_cvslight/`; the items below remain in place because they may contain unique fit provenance or physics decisions.

| Priority | Candidate | Approx. size | Treatment | Check still required |
|---|---|---:|---|---|
| 1 | `Postprocess/diagnostics_output/fullstat_run3/targeted_control_region_study/` | 4.8 GB | REVIEW | Map each `inputs/`, `continuation/` and `nf_truth/` subtree to its settings, source ROOT production and logs; archive only completed reproducible subtrees. |
| 2 | `Postprocess/diagnostics_output/fullstat_run3/fit_comparisons/` | 2.7 GB | REVIEW | Separate valid Zll results from failed/incomplete ttbar campaigns; retain the T0–T5 failure evidence until the workspace-memory and D1c-parent decisions are closed. |
| 3 | `Postprocess/diagnostics_output/fullstat_run3/standalone_fit_campaign_20260919_150255/` | 523 MB | REVIEW | Verify that its settings and logs are reproduced by a maintained campaign before archiving any fit/result subtree. |
| 4 | `Fit/20-9-Presentation/plots/` | 253 MB | KEEP/REVIEW | Protected presentation material; compare individual generated products with the canonical package before considering migration. Do not remove as a directory. |
| 5 | `Fit/settings/fullstat_run3/` | 1.2 MB | REVIEW | Resolve each setting’s `postprocess_root`, samples, output directory and callers. Keep active/presentation-reproduction settings; move only completed historical settings to a dated archive. |
| 6 | `Fit/settings/legacy/` | 890 kB | KEEP | Designated historical settings area; retain until a physics/provenance decision identifies a specific obsolete study. |
| 7 | `Postprocess/diagnostics/fullstat_charm_study.py.bak.*` | ~1.1 MB | REVIEW | Compare the ten non-identical backups for unique projection or score conventions; port/test any unique behaviour before archiving. |
| 8 | `Postprocess/diagnostics/simple_probe_score_plots.py.before_composition_panel` | small | KEEP/REVIEW | Untracked historical source may contain unique composition logic; compare callers and physics before any action. |
| 9 | `Fit/20-9-Presentation/settings/alt_mc/ttbar_optimal_sherpa_4NFb.ini` | small | KEEP/REVIEW | Untracked presentation setting; identify its corresponding result and explain the four-NF/bottom-pT change before archiving. |
| 10 | `Postprocess/diagnostics_output/fullstat_run3/final_region_optimisation/` and `raw_gn2_presentation/` | ~61 MB plus related generated products | REVIEW | Preserve historical model-selection evidence until its conclusions and settings are linked to current presentation outputs. |

External data are not cleanup targets. The major relevant stores are `/data/leet/FFTutorial/sim_cali_postprocess_16_9/all` (~14 GB), `/data/leet/FFTutorial/sim_cali_postprocess_16_9/splitByPt` (~132 MB), `/data/leet/FFTutorial/sim_cali_postprocess_5_9/all` (~13 GB), and `/data/leet/FFTutorial/sim_cali_postprocess_5_9/splitByPt` (~187 MB). Retain them; the active historical Fit settings use 5_9 while the canonical direct truth-parent diagnostic uses 16_9.

The pre-cleanup source/configuration checkpoint is `/home/leet/sim_cali_test_precleanup_20260922_24d18e9/`. The completed archive has its own per-file SHA256 manifest at `/home/leet/sim_cali_test_archive_20260922_24d18e9/archive_manifest.json`.
