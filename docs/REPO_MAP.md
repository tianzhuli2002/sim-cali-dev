# Repository map

The normal path is:

```text
FastFrames
    ↓
merge
    ↓
make-inputs
    ↓
check
    ↓
genconfig
    ↓
TREx
```

| I want to change... | Go here |
|---|---|
| event selection | `Root/SelectionCuts.cc`, `Root/TtbarSingleLeptonCalibrationFrame.cc`, `Root/ZllCalibrationFrame.cc` |
| variables / scores | `Root/Variables.cc`, `Calibrator/Variables.h`, `Postprocess/diagnostics/gn2_scores.py` |
| FastFrames parent definitions | `FastFramesConfig/TtbarSingleLeptonCalibration.yml`, `FastFramesConfig/ZllCalibration.yml` |
| production entrypoint | `Postprocess/runPostprocessing.py` |
| diagnostics entrypoint | `Postprocess/runDiagnostics.py` |
| job registries and dispatch | `Postprocess/postprocess_jobs.py` |
| merge job implementation | `Postprocess/postprocess_production.py:_merge`, `Postprocess/merge_planner.py` |
| make-inputs job implementation | `Postprocess/postprocess_production.py:_pt_split`, `Postprocess/postprocess_split.py` |
| check job implementation | `Postprocess/postprocess_jobs.py:_check_outputs` |
| generic projection mechanics | `Postprocess/compact_projection.py:project_compact_parents` |
| ttbar/W projection | `Postprocess/compact_projection.py:_ttbar_electron`, `_ttbar_w_auxiliary`, `_ttbar_w_efficiency_inputs`, `_ttbar_w` |
| Zll projection | `Postprocess/compact_projection.py:_zll`, `_project_zll_score_category` |
| pT splitting | `Postprocess/postprocess_split.py`, `Postprocess/postprocess_context.py` (`PtScheme`) |
| W normalisation model | `Fit/src/config_tools/wprobe_model.py` |
| Zll normalisation model | `Fit/src/config_tools/zll_model.py` |
| float/Gaussian/fixed/truth policy | `Fit/src/config_tools/parameter_policy.py`, `Fit/src/config_tools/normfactor_policy.py` |
| region splits | `Fit/src/config_tools/region_splits.py` |
| TREx rendering | `Fit/src/config_tools/trex_model.py`, `Fit/src/config_tools/normfactor_renderer.py`, `Fit/src/config_tools/region_renderer.py` |
| SF plots | `Fit/src/plot_tools/all_in_one_scale_factor.py`, `Fit/src/plot_tools/sf_compare.py` |
| correlations | `Fit/src/plot_tools/correlation.py`, `Fit/src/plot_tools/correlation_compare.py` |
| b-enhanced diagnostics routing and implementation | `Postprocess/postprocess_diagnostics.py:_b_enhanced_diagnostics`, `Postprocess/diagnostics/b_enhanced.py`, `Postprocess/diagnostics/render_b_enhanced.py` |
| score-study routing and implementation | `Postprocess/postprocess_diagnostics.py:_score_study`, `Postprocess/diagnostics/fullstat_charm_study.py`, `Postprocess/diagnostics/score_study_core.py`, `Postprocess/diagnostics/simple_probe_score_plots.py` |
| production Fit settings | `Fit/settings_ttbar_sl.ini`, `Fit/settings_zll.ini`, `Fit/settings_combined.ini` |
| Run-3 studies | `Fit/settings/fullstat_run3/`, `Postprocess/diagnostics_output/fullstat_run3/` |
| legacy Fit settings | `Fit/settings/legacy/` |
| legacy Postprocess code | `Postprocess/legacy/` |

The operator entry points are `Postprocess/runPostprocessing.py` for
production and `Postprocess/runDiagnostics.py` for optional diagnostics.
Generated TREx configurations and fit outputs are written under the selected
Fit settings' output root.
