# Muon W-probe and Zll score implementation, 2026-08-06

## Outcome

The source, Postprocess, and Fit interfaces requested by this task are implemented without renaming existing production variables or regions. The existing PCBT65×PCBT100 behavior is retained, PCBT65×PCBT90 is activated in its isolated validation settings, the one permitted 65×90 fit completed, and the two permitted unsplit Zll closure fits completed.

Full-statistics D1c and Zll score products are not available. A bounded Zll FastFrames run reached the first remote input and failed because the required grid proxy `/tmp/x509up_u15778` was absent. The bounded-production gates therefore did not pass, no production was submitted, no threshold scan was fabricated, and neither score-split fit was run.

Canonical result directory:

`/data/leet/FFTutorial/sim_cali_postprocess_30_7/diagnostics/muon_zll_score_implementation_20260806`

Command/recovery workspace:

`/tmp/sim_cali_muon_zll_score_impl_20260806_072409`

## ttbar implementation

- The validation pair list is `PCBT65_PCBT100, PCBT65_PCBT90`; both orientations are rendered.
- All 16,400 generated GN2 HistoNames resolved against existing `pTSplits` objects.
- The attachment inventory has 1,920 rows. All 400 parent/lt6/ge6 attachment signatures match.
- Existing `65×100` HistoNames and factor names are unchanged.
- W1/W2 GN2v01 `pb`, `pc`, `pu`, `ptau`, `plight`, probability sum/status, `c_vs_light`, and `log_c_over_light` are calculated at the exact W-candidate indices.
- `probe_W_D1c_NOSYS` is the event-level maximum of the two candidate `c_vs_light` values. It is valid only if both candidate statuses are valid.
- Status values protect bad candidate indices, missing elements, non-finite values, out-of-range probabilities, and invalid sums/denominators.
- Eleven non-PCBT65 ordered-pair regions book compact reconstructed D1c parents with axes: average W SV mass, W1 pT, W2 pT, D1c, and D1c status. No static child-region family was added.
- Low/high/invalid Postprocess projectors enforce an exact score-axis edge and preserve direct Sumw and Sumw2.
- The disabled D1c Fit interface hard-fails on absent/non-edge thresholds and missing sample capabilities. Its temporary validation config stops on 1,500 missing new histogram attachments across 300 child blocks, as expected before production.
- The optional `wprobe_charm_factorised_legacy_b` model changes only ll versus lc/cl. Its lb/bl attachments remain the exact legacy attachments. It was generated and structurally tested but not fitted.

### Isolated 65×90 fit

The new fit is:

`SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sl_alt_WAnti90_legacy_c2bin_65x100_65x90`

It completed with status 0, covariance quality 3, EDM (1.6903×10^-5), minNLL -1359.0361, and 679 free parameters. The completed legacy baseline had status 0, covariance quality 3, EDM (1.7944×10^-5), minNLL -1413.9842, and 659 free parameters. The NLL values are not interpreted as evidence of improved SF closure because the region/statistical models differ.

`SFc65` shifts are +0.0064 to +0.0257. Its uncertainty ratios are 0.9824–0.9941. `SFb65` changes are at most (4.4×10^-5), with uncertainty ratios within (8×10^-5) of unity. The largest new-region SF/statistical correlation magnitude is 0.0616.

### Truth scopes

The default remains `global_ttbar` and reproduces the prior global values. The implementation now exports:

- `global_ttbar`: electron bLep + muon W1 + muon W2;
- `muon_wprobe`: muon W1 + W2 only, each candidate counted once;
- `electron_blep`: electron bLep only.

Pass/fail Sumw and Sumw2, efficiencies, SFs, uncertainties, and exact histogram provenance are exported. Existing fits were not rerun. Their mean absolute charm-SF pulls are:

| model | global truth | muon-W truth |
|---|---:|---:|
| legacy | 1.011 | 1.023 |
| pair+1c | 1.094 | 1.104 |
| full factorised | 0.788 | 0.791 |

The qualitative full-model result survives the scope change, but this does not promote that model and does not establish causation. Low-pT WP90/WP85 behavior and the uncertainty increases remain in the detailed tables.

## Zll implementation

- The auxiliary score is exactly the existing GN2v01 probability score: `pc/(pc+pu+ptau)`.
- The current Zll probe is the leading baseline-JVT jet used by `jet1_SVMass`.
- Existing variable names, region names, parent selection, PCBT definitions, and GN2Flip-selected regions are preserved.
- A GN2v01 auxiliary score may intentionally split a GN2Flip-selected parent. No `score_tagger` setting was added.
- Reconstructed four-dimensional parent schemas and MC truth-capable five-dimensional schemas are configured for data and all fitted sample roles.
- CLow/CHigh/CInvalid Postprocess projectors enforce exact score edges and direct Sumw/Sumw2 closure.
- The disabled Fit interface validates score spelling, exact edges, invalid handling, and complete sample capability. Before production, its validation config reports 252 missing attachments across 144 child blocks.
- Factorised Zll attachments reproduce all 72 legacy flavour-block attachment domains, including matching background blocks. No factor contains CLow, CHigh, or CInvalid.

### Unsplit closure

Both permitted unsplit fits completed:

| model | status | cov. quality | EDM | minNLL | free parameters | Zll NFs |
|---|---:|---:|---:|---:|---:|---:|
| legacy | 0 | 3 | 6.5630×10^-6 | -35335.9226 | 43 | 12 |
| factorised | 0 | 3 | 1.8855×10^-5 | -35285.7804 | 40 | 9 |

The same 672 histogram references and identical 120 Region/Sample/Histo signatures were used. Mean absolute SF truth pull changes from 0.978 to 0.875; the worst pull changes from 3.10 to 2.32. Mean absolute generator-NF residual changes from 0.0414 to 0.0302. The charm 20–50 GeV residual remains about +0.123 in both models. The factorised model is not promoted from NLL or these closure summaries alone.

## Validation

- Focused Fit tests: 42 passed.
- Probe-diagnostics C++ build and CTest: passed in ROOT 6.40/GCC14.
- Python compilation of task modules: passed.
- Synthetic D1c and Zll low/high/invalid projector tests: exact Sumw/Sumw2 closure passed.
- Broader Fit suite: 162 passed, 2 failed, 5 skipped. The failures are pre-existing source-routing expectations that omit the live `diboson_run3` component.
- Broader Postprocess suite: 62 passed, 3 failed, 1 skipped. The failures are pre-existing 22 GeV exact-edge and run2/run3 default expectation mismatches. The new threshold-schema test passes.

## Production blocker and next action

No full-production jobs were submitted, so there are no job IDs. D1c invalid yields, D1c separation, CInvalid yields, statistically viable threshold ranges, and full-statistics score plots remain unestablished.

The immediate prerequisite is:

```bash
voms-proxy-init -voms atlas
```

After a proxy exists, rerun the bounded all-role FastFrames matrix. Only after every reconstructed/data and truth-capable/MC parent passes should the task submit the scoped ttbar D1c and Zll score-parent production, run Postprocess closure, and create the threshold scans. The later score-split campaign should be a reviewed-threshold D1c structural campaign and a reviewed-threshold Zll CLow/CHigh campaign; neither should start before the full-statistics closure and attachment gates pass.

## Task-attributable files

- `Calibrator/Variables.h`
- `Root/Variables.cc`
- `Root/TtbarSingleLeptonCalibrationFrame.cc`
- `tests/test_probe_diagnostics.cxx`
- `FastFramesConfig/CreateLCRegions.py`
- `FastFramesConfig/LightCharmEnhancedRegions.yml`
- `FastFramesConfig/TtbarSingleLeptonCalibration.yml`
- `FastFramesConfig/TtbarSingleLeptonCalibrationFull.yml`
- `FastFramesConfig/ZllCalibration.yml`
- `Postprocess/PostprocessingCpp/Postprocessing.h`
- `Postprocess/PostprocessingCpp/PostprocessingSplit.cpp`
- `Postprocess/configs/postprocess.yml`
- `Postprocess/postprocess_context.py`
- `Postprocess/postprocess_split.py`
- `Postprocess/tests/test_runner_context.py`
- `Fit/src/config_tools/arguments_utils.py`
- `Fit/src/config_tools/config_audit.py`
- `Fit/src/config_tools/effmc_utils.py`
- `Fit/src/config_tools/truth_reference.py`
- `Fit/src/config_tools/generate_config.py`
- `Fit/src/config_tools/histonames.py`
- `Fit/src/config_tools/region_splits.py`
- `Fit/src/config_tools/region_renderer.py`
- `Fit/src/config_tools/sample_renderer.py`
- `Fit/src/config_tools/normfactor_policy.py`
- `Fit/src/config_tools/normfactor_renderer.py`
- `Fit/src/config_tools/parameter_policy.py`
- `Fit/src/config_tools/sf_samples.py`
- `Fit/src/config_tools/wprobe_model.py`
- `Fit/tests/test_truth_reference_uncertainty.py`
- `Fit/tests/test_wprobe_d1c_split.py`
- `Fit/tests/test_wprobe_factorised.py`
- `Fit/tests/test_zll_score_split.py`
- `Fit/settings_ttbar_sl_alt_WAnti90_c2bin_65x100_65x90.ini`
- `Fit/settings_ttbar_sl_alt_WAnti90_d1c_split_validation.ini`
- `Fit/settings_ttbar_sl_alt_WAnti90_wprobe_charm_factorised_legacy_b.ini`
- `Fit/settings_zll_unsplit_legacy_closure.ini`
- `Fit/settings_zll_unsplit_factorised_closure.ini`
- `docs/muon_zll_score_implementation_20260806.md`

No production variable or region was renamed. No histogram family was pruned. No D1c-split, Zll score-split, clean charm-only, coarse-pair, or previously completed fit was run.

## Continuation bounded validation — 2026-08-06 10:45 CDT

The initialized proxy was validated (`voms-proxy-info -exists -valid 01:00`),
and the reported proxy path was `/home/leet/x509_u15778`. An authenticated
configured ROOT URL opened successfully. FastFrames was run with the rebuilt
out-of-tree Calibrator library first in `LD_LIBRARY_PATH`; no production source
change was needed.

The bounded ttbar matrix processed all seven live 2022 roles and wrote
non-empty, non-zombie ROOT files. A temporary ntuple smoke independently checked
400 W-probe events: `plight`, `c_vs_light`, `log_c_over_light`, and event-level
`D1c` arithmetic had zero mismatches. Canonical D1c projection generated
low/high/invalid children for all seven roles. Direct closure over 99,792
fitted-observable/flow cells passed in Sumw and Sumw2; the maximum Sumw2 residual
was `8.88e-16`. No invalid D1c population occurred in this bounded slice.

The Zll matrix is blocked by configured-input availability, not by score
arithmetic. The configured `Zll_data_2022` URL opens but contains only metadata
objects and no `reco` tree. Of the nine one-file MC role probes, three produced
ROOT outputs (`Zll_Z_jets_MadGraph_2022`, `Zll_single_top_2022`,
`Zll_ttbar_2022`) and six produced no output because the selected remote file
had no usable `reco` tree. The three available files contain 72 reconstructed
and truth-capable score parents in the configured PCBT85/90 domains. A temporary
Zll ntuple smoke checked 168 events with zero probability/c_vs_light arithmetic
mismatches. Since required data and MC roles are missing, CLow/CHigh
Postprocess closure, full-statistics diagnostics, and scoped production were not
run or submitted.

Continuation evidence is under:

`/data/leet/FFTutorial/sim_cali_postprocess_30_7/diagnostics/muon_zll_score_implementation_20260806/continuation_20260806_094318/`

No threshold was selected. No score-split fit, D1c-split fit, clean charm-only
fit, or completed fit was rerun.
