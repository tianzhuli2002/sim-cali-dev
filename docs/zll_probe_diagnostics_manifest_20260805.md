# Zll probe GN2 diagnostics task manifest — 2026-08-05

This manifest identifies the files owned by the focused Zll extension in the
live dirty worktree.  It is not a patch manifest for unrelated pre-existing
changes.

## Central contracts

- `selection_catalogue.py`: exhaustive Zll PCBT rank selections and native pT intervals.
- `Postprocess/diagnostics/schemas.py`: compact Zll reconstructed/truth schema inventory and role capabilities.
- `Postprocess/diagnostics/gn2_scores.py`: explicit GN2 score registry and exact weighted partitions, including `pc`, `c_vs_u`, `c_vs_light`, and `log_c_over_light`.
- `Fit/src/config_tools/zll_model.py`: immutable Zll flavour products, factor attachments, and pooled truth formula.

## FastFrames

- `Calibrator/Variables.h`, `Root/Variables.cc`: probability status and event-level score functions.
- `Root/ZllCalibrationFrame.cc`: leading-probe variables, pT/PCBT ranks, native probabilities, derived scores, and fit-flavour alias.
- `FastFramesConfig/ZllCalibration.yml`: one reconstructed and one truth-capable inclusive diagnostic region with complementary compact parents.
- `tests/test_probe_diagnostics.cxx`: probability and score edge cases.

## Postprocess

- `Postprocess/diagnostics/zll_probe_diagnostics.py`: strict ROOT projection, closure, tables, templates, and plots.
- `Postprocess/postprocess_jobs.py`, `Postprocess/runPostprocessing.py`, `Postprocess/postprocess_context.py`: integrated job routing and selection CLI.
- `Postprocess/configs/postprocess.yml`: bounded four-role diagnostic inputs and candidate grids.
- `tests/test_zll_score_parent_contract.py`, `tests/test_zll_gn2_split_consistency.py`: score-parent, schema, role, and selection contracts.
- `Postprocess/README.md`: operator commands and the native-versus-derived probability definition.

## Fit

- `Fit/src/config_tools/arguments_utils.py`: strict optional `[zll_norms]` and `[zll_probe_score_split]` parsing.
- `Fit/src/config_tools/parameter_policy.py`: factorised parameter construction and pooled truth values.
- `Fit/src/config_tools/generate_config.py`: hard failure preventing a requested score split from being silently ignored.
- `Fit/tests/test_zll_factorised.py`: parser, inventory, attachment, category-inheritance, and truth tests.
- `Fit/settings_zll_factorised.ini`: structural 4+2+3 factor validation setting.
- `Fit/settings_zll_factorised_score_split_validation.ini`: parser/construction-only threshold setting; not a physics recommendation.
- `Fit/README.md`: exact interface and current activation limitation.

## Generated validation products

- FastFrames bounded ROOT files: `/data/leet/FFTutorial/sim_cali_zll_gn2_diagnostics_smoke/fastframes/`.
- Integrated tables, plots, and ROOT templates: `/data/leet/FFTutorial/sim_cali_postprocess_30_7/diagnostics/zll_probe/`.
- Generated factorised config: `Fit/trex-output-sim-zll/configs_pcbt/config_SIM_CAL_GN2v01_PCBT_HyPER_zll_factorised_validation.config`.

Generated products are not maintained source and are not added to this manifest
as repository files.
