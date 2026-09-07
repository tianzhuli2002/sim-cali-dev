# ttbar single-lepton quality and double-b audit

> **Historical audit:** this file records the implementation state before the
> 30 July 2026 Postprocess interface refactor. Current commands are
> `study-b-enhanced` and `build-b-enhanced-profiles`; final derived templates
> now live under `fitInputs`. The recorded physics definitions and validation
> results remain historical evidence rather than current command documentation.


This is the Phase-0 current-state audit for the electron quality and double-b
study.  It records the tree as inspected on 29 July 2026, before changing the
physics behaviour requested by the study.  The earlier exhaustive component
inventory remains in `docs/w_veto_and_sample_naming_audit.md`; the tables below
state the corresponding source-role and former-name mapping explicitly.

## Dirty working tree

The branch is `tim_revamp_merge_sdellasa_main` at `29a2e5d`.  The tree was
already substantially dirty.  Tracked changes cover the FastFrames frame and
configuration, Postprocess, Fit configuration/rendering/plotting, tests and
documentation.  Untracked material includes `Fit/tests/`,
`Postprocess/tests/`, `tests/`, the W-veto implementation and audit, local Fit
settings/results, validation reports and helper scripts.  Three obsolete
Postprocess Python scripts are marked deleted.  The exact status was captured
with:

```text
git status --short

M: .gitignore, CMakeLists.txt, Calibrator/Variables.h,
   FastFramesConfig/{CreateBRegions.py,CreateLCRegions.py,
   LightCharmEnhancedRegions.yml,TtbarSingleLeptonCalibration.yml,
   TtbarSingleLeptonCalibrationFull.yml,ZllCalibration.yml},
   Fit/{README.md,hadd_setup.sh,pyproject.toml,requirements,setup.sh,
   settings_combined.ini,settings_combined_alt.ini,settings_zll.ini,
   settings_zll_Flip.ini,settings_zll_Flip_alt.ini}, Fit/src/**,
   Fit/tools/plot_sfl_transfer_summary.py, Postprocess/README.md,
   Postprocess/configs/postprocess.yml, Postprocess/postprocess_*.py,
   Postprocess/runPostprocessing.py, Postprocess/validate_pt_splitting.py,
   Postprocess/PostprocessingCpp/PostprocessingSplit.cpp,
   Postprocess/PostprocessingPython/Plotter*/**, Root/{Variables.cc,
   TtbarSingleLeptonCalibrationFrame.cc,ZllCalibrationFrame.cc}
D: Postprocess/PostprocessingPython/{checkOuputs.py,mergeFiles.py,
   mergeFilesZll.py}
??: AGENTS.md, AUDIT_POSTPROCESS_CONFIG.md, sample_naming.py, docs/,
    Fit/tests/, Postprocess/tests/, tests/, Postprocess/w_veto.py,
    Fit/src/plot_tools/w_veto.py, Fit/results/, local Fit settings and scripts,
    validation reports, generated/reference FastFrames YAML and tools/
```

No reset, clean, checkout, deletion, commit or push is authorised by this
study.  Generated and unrelated dirty material must be preserved.

## Files belonging to the existing naming and W-veto work

Pattern-specific diffs and untracked-file searches identify the following
files.  This is deliberately narrower than the complete dirty tree.

Sample naming:

```text
FastFramesConfig/TtbarSingleLeptonCalibration.yml
FastFramesConfig/ZllCalibration.yml
Fit/settings_combined.ini
Fit/settings_combined_alt.ini
Fit/settings_zll.ini
Fit/settings_zll_Flip.ini
Fit/settings_zll_Flip_alt.ini
Fit/src/config_tools/{effmc_utils.py,fit_model.py,samples_utils.py}
Fit/src/plot_tools/{correlation.py,normfactor_truth.py}
Fit/src/root_tools/{map_histo.py,trex_pseudodata.py}
Fit/src/workflow_tools/genconfig_alt.py
Postprocess/README.md
Postprocess/configs/{postprocess.yml,postprocess_ttbar_sherpa.yml}
Postprocess/PostprocessingPython/PlotterZll/extract_lcb.py
sample_naming.py
tests/test_fastframes_sample_configs.py
Fit/tests/{test_normfactor_truth.py,test_settings_validation.py,
test_source_routing.py}
docs/w_veto_and_sample_naming_audit.md
```

Fixed-WP W veto:

```text
Calibrator/Variables.h
Root/{Variables.cc,TtbarSingleLeptonCalibrationFrame.cc}
FastFramesConfig/TtbarSingleLeptonCalibration.yml
Postprocess/{README.md,postprocess_split.py,w_veto.py}
Postprocess/tests/test_w_veto.py
Fit/{README.md,pyproject.toml}
Fit/src/config_tools/{arguments_utils.py,config_audit.py,fit_paths.py,
generate_config.py,region_renderer.py,region_splits.py,sample_renderer.py}
Fit/src/plot_tools/w_veto.py
Fit/tests/{test_w_veto_config.py,test_w_veto_diagnostics.py}
tests/test_w_veto_rank.cxx
docs/w_veto_and_sample_naming_audit.md
```

## Existing fixed-WP W-veto flow

The current data flow is:

| Stage | Exact object |
|---|---|
| FastFrames source decisions | `jet_GN2v01_FixedCutBEff_90_select`, `_85_select`, `_77_select` |
| FastFrames event variable at audit time | `max_W_HyPER_GN2_NOSYS` (misleading historical name; it is a rank) |
| Parent at audit time | one THnSparse per electron b-enhanced fit region with axes `(jet_bLep_HyPER_SV_mass, jet_bLep_HyPER_pt, max_W_HyPER_GN2, probe_HyPER_m_lb)` |
| Postprocess projection | `Postprocess/w_veto.py`, called by the streaming job-3 implementation in `postprocess_split.py` |
| Output suffix | no suffix for `none`; `_W0Tag90`, `_W0Tag85`, `_W0Tag77` for fixed vetoes |
| Fit setting | `[region_splits] ttbar_b_enhanced_w_veto = none|WP90|WP85|WP77` |
| Generated TREx region | existing `B_ENHANCED_*` name for `none`; the same name with `W0TagXX` routing for a selected veto |

The default `none` path uses the existing one-dimensional histogram names and
does not project or rename the baseline fit inputs.

### Exact rank mapping

`CommonVariables::maxWTagRank` validates the nested decisions separately for
W1 and W2 and returns the maximum of their ranks:

| Rank | Meaning for the more b-like W candidate | W0Tag selections passed |
|---:|---|---|
| `-1` | invalid W index or out-of-range decision vector | none |
| `0` | fails WP90 | WP90, WP85, WP77 |
| `1` | passes WP90 and fails WP85 | WP85, WP77 |
| `2` | passes WP85 and fails WP77 | WP77 |
| `3` | passes WP77 | none |

An inconsistent `WP77 && !WP85` or `WP85 && !WP90` decision raises.  The
Postprocess cuts are therefore exactly rank `==0`, rank `<=1`, and rank `<=2`,
with the invalid rank excluded explicitly.

## Current electron selection

The baseline parent selection in
`FastFramesConfig/TtbarSingleLeptonCalibration.yml` is:

```text
Electron_pass_basic_NOSYS
&& Electron_pass_transverseMass_NOSYS
&& Common_pass_met_NOSYS
&& Electron_pass_pt_NOSYS
&& Common_pass_hyper_NOSYS
&& Electron_pass_bhadtag_HyPER_NOSYS
```

`Electron_pass_bhadtag_HyPER_NOSYS` is defined in
`Root/TtbarSingleLeptonCalibrationFrame.cc` by applying
`jet_GN2v01_FixedCutBEff_65_select` at `bHad_indexHyPER_NOSYS`.  It is thus the
current fixed-WP65 bHad anchor.  The current W-veto diagnostic parent is also
after this anchor.  The requested new diagnostic and double-b parents must be
placed before it, without moving the existing fit parents.

## Existing muon two-probe machinery

The l/c-enhanced muon region is an event-level two-probe model:

* W1 is the higher-pT HyPER hadronic-W jet and W2 the lower-pT jet.
* `CreateLCRegions.py` forms ordered PCBT pairs with
  `Muon_pass_W1Tag_PCBTWP<i>_HyPER_NOSYS &&
  Muon_pass_W2Tag_PCBTWP<j>_HyPER_NOSYS`.
* The retained pT axes are ordered `jet_W1_HyPER_pt` then
  `jet_W2_HyPER_pt`; Postprocess projects ordered pT pairs.
* Ordered truth components are `ll, lc, cl, cc, lb, bl, cb, bc, bb` using
  `Muon_pass_HyPER_<pair>Flavour_NOSYS`.
* The fitted observable is `average_SV_mass_Wjets_HyPER`, sourced from
  `ljets_SV_Mass_average_HyPER_NOSYS`, the arithmetic average of the two W-jet
  SV masses.
* Region names are
  `CL_ENHANCED_PCBT<wp1>_PCBT<wp2>_<ptW1>_<ptW2>`.
* A component name retains the ordered truth pair, ordered PCBT pair and
  ordered pT pair.  `sf_samples.two_dimension_flavour_sf` attaches the SF for
  every occurrence of the requested flavour in the two positions; hence an
  event receives the product of its W1 and W2 probe factors.
* `Norm_W_<ij>_<ptW1>_<ptW2>` is the native ordered pair normalisation.  The
  parameter policy may explicitly exclude or group combinations, including
  the existing optional `ll/lc/cl` grouping, but production truth components
  remain unmerged.
* One source event fills one average-SV-mass entry in one ordered pair region.
  It is not represented by separate W1 and W2 Poisson observations.

This is the architecture to mirror for the requested ordered bLep/bHad model.

## Existing continuous GN2 discriminants

The repository already calculates the GN2v01 b-discriminant vector as

```text
log(pb / (0.2*pc + 0.01*ptau + 0.79*pu))
```

and also reads the established `jet_GN2v01_b_discriminant_NOSYS` column.
Larger values are more b-like.  Current role variables are:

| Role | Existing variable | Source | Invalid sentinel |
|---|---|---|---:|
| bHad | `jet_bHad_HyPER_GN2_score_NOSYS` | configured `jetGN2Score` at `bHad_indexHyPER_NOSYS` | `-100` |
| W1 | `jet_W1_HyPER_GN2_NOSYS` | `jet_GN2v01_b_discriminant_NOSYS` at `W1_indexHyPER_NOSYS` | `-1000` |
| W2 | `jet_W2_HyPER_GN2_NOSYS` | `jet_GN2v01_b_discriminant_NOSYS` at `W2_indexHyPER_NOSYS` | `-1000` |

The W aliases `probe_W1_HyPER_GN2_NOSYS` and
`probe_W2_HyPER_GN2_NOSYS` feed `probe_W_min_GN2_NOSYS` and
`probe_W_max_GN2_NOSYS`.  These are genuine raw scores, unlike the current
historical `max_W_HyPER_GN2_NOSYS` rank.  The sentinels and names were
inconsistent and must be made explicit before diagnostic binning is approved.

## Exact `mult3` definition

`hyper_TtbarLJets_mult3_Score_NOSYS` is defined in the custom frame as:

```text
hyper_TtbarLJets_TopHad_Score_NOSYS
* hyper_TtbarLJets_TopLep_Score_NOSYS
* hyper_TtbarLJets_WHad_Score_NOSYS
```

The implementation is the direct `float` product `a*b*c`; it applies no clamp,
absolute value, sentinel handling or finite-value check.  The maintained YAML
plots it over `[0,1]`, and existing region studies use thresholds between zero
and one, but the custom code itself does not establish the input branch ranges,
sign, invalid value or monotonic convention.  Therefore the only code-proven
range is the full finite/non-finite range of a float product, and “larger means
better” is not yet proven from the producer.  This is a diagnostic-only audit
finding: production diagnostics must account for underflow, overflow and
non-finite values rather than silently assuming `[0,1]`.

## Postprocess job inventory

At audit time, active job numbers were `1,2,3,4,5,6,7,8,10`.  Their names were respectively
`merge`, `flavour-fractions`, `pt-split`, `sv-mass`, `plots`, `check-outputs`,
`per-flavour`, `alt-nom-plots`, and `flavour-yields`.  Job `10` is Zll-only;
the others support both topologies.  Unused numbers suitable for the requested
new ttbar jobs began with `9`, `11`, and `12`.  These are now respectively
`fixed-wp-w-veto-diagnostics`, `ttbar-b-quality-diagnostics`, and
`quality-profile-projection`.

## Previous Fit-side `plotwveto`

At audit time the implementation was `Fit/src/plot_tools/w_veto.py`.  It parsed Fit settings,
resolves nominal and alternative ttbar ROOT files from `[sample_sources]`,
reads the compact diagnostic sparse, writes six CSV tables plus PDF/PNG plots,
and defaults to `<fit_dir>/<fit_name>/WVetoStudy`.  Its active entry point is:

```toml
plotwveto = "plot_tools.w_veto:main"
```

in `Fit/pyproject.toml`, and the direct documented caller is the command in
`Fit/README.md`.  `plotdiagnostics` did not call it, and no shell workflow
caller was found.  Tests were `Fit/tests/test_w_veto_diagnostics.py`; Fit config
routing was separately covered by `Fit/tests/test_w_veto_config.py`.  The
diagnostic implementation has now moved to Postprocess job 9.  The console
entry, Fit module, direct Fit documentation and Fit-only diagnostic test were
removed; Fit retains only configuration-routing tests.

## Canonical sample and source-role mapping

Component names are `<canonical>_<year>` and merged names are
`<canonical>_<run_period>.root`; Fit uses the canonical stem.  The exhaustive
per-year DSID rows are in the companion audit.  The compact exact mapping is:

| Production | Campaign/year | DSIDs | Former component family | Canonical/Fit logical stem | Source role |
|---|---|---|---|---|---|
| ttbar | data 2015-18, 2022-24 | 0 | `data` | `data` | real ttbar-channel data |
| ttbar | mc20a/d/e 2016-18 | 410470 | `ttbar_singlelep` + `ttbar_dilep` | `ttbar_nonallhad` | nominal primary |
| ttbar | mc23a/d/e 2022-24 | 601229,601230 | split ttbar decay components | `ttbar_nonallhad` | nominal primary |
| ttbar | mc20a/d/e 2016-18 | 411233,411234 | `ttbar_*_herwig` | `ttbar_nonallhad_Herwig` | alternative/validation primary |
| ttbar | mc23a/d/e 2022-24 | 601414,601415 | split Herwig components | `ttbar_nonallhad_Herwig` | alternative/validation primary |
| ttbar | mc20a/d/e 2016-18 | 700661,700662 | `ttbar_singlelep_Sherpa` family | `ttbar_nonallhad_Sherpa` | alternative primary |
| ttbar | mc23a/d/e 2022-24 | 700809,700810 | Sherpa decay components | `ttbar_nonallhad_Sherpa` | alternative primary |
| ttbar | mc20a/d/e | 700338-700349 | `Wenu/Wmunu/Wtaunu_*` | `W_jets_Sherpa` | nominal background |
| ttbar | mc23a/d/e | 700777-700785 | split W+jets | `W_jets_Sherpa` | nominal background |
| ttbar | mc20a/d/e | 700320-325,700335-337,700792-794 | `Zee/Zmumu/Ztautau/Z_nunu*` | `Z_jets_Sherpa` | nominal background |
| ttbar | mc23a/d/e | 700786-700797 | split Z+jets | `Z_jets_Sherpa` | nominal background |
| ttbar | mc20a/d/e | 601352,601355,410644,410645,410658,410659 | `single_top_1/2/3` | `single_top` | nominal background |
| ttbar | mc23a/d/e | 601348-601352,601355 | split single-top | `single_top` | nominal background |
| ttbar | mc20a/d/e | 701040,045,050,055,060,065,085,090,105,115,120,125 | `diboson_had/leptonic` | `diboson` | nominal background |
| ttbar | mc23a/d/e | 701040,045,050,055,060,065,085,090,095,100,105,110,115,120,125 | split diboson | `diboson` | nominal background |
| ttbar validation | mc20a/d/e | 600642,600643 | dedicated cb sample | `ttbar_cb_validation` | validation-only, deliberately unmerged |
| ttbar validation | mc23a/d/e | 601412,601413 | dedicated cb sample | `ttbar_cb_validation` | validation-only, deliberately unmerged |
| Zll | data 2015-18, 2022-24 | 0 | `data` | `Zll_data` | real Zll-channel data |
| Zll | mc20a/d/e | 700320-325,700335-337,700792-794 | `Zee/Zmumu/Ztautau/Z_nunu*` | `Zll_Z_jets_Sherpa` | nominal primary |
| Zll | mc23a/d/e | 700786-700797 | split Z+jets | `Zll_Z_jets_Sherpa` | nominal primary |
| Zll | mc20a/d/e | 506193-506198,512198-512200 | MadGraph Z+jets components | `Zll_Z_jets_MadGraph` | alternative primary |
| Zll | mc23a/d/e | 558480-558509 | MadGraph Z+jets components | `Zll_Z_jets_MadGraph` | alternative primary |
| Zll | mc20a/d/e | 700338-700349 | `Wenu/Wmunu/Wtaunu_*` | `Zll_W_jets_Sherpa` | background |
| Zll | mc23a/d/e | 700777-700785 | split W+jets | `Zll_W_jets_Sherpa` | background |
| Zll | mc20a/d/e | 410470 | `ttbar_singlelep/dilep` | `Zll_ttbar` | background |
| Zll | mc23a/d/e | 601229,601230 | split ttbar | `Zll_ttbar` | background |
| Zll | all MC campaigns | same single-top DSIDs as ttbar row | `single_top_1/2/3` | `Zll_single_top` | background |
| Zll | all MC campaigns | 701040,045,050,055,060,065 | VBS components | `Zll_VBS` | background |
| Zll | all MC campaigns | 701125 | WW | `Zll_WW` | background |
| Zll | mc20a/d/e; mc23a/d/e | 701105,115,120; plus 701110 in mc23 | WZ | `Zll_WZ` | background |
| Zll | mc20a/d/e; mc23a/d/e | 701085,090; plus 701095,100 in mc23 | ZZ | `Zll_ZZ` | background |

Every Zll production-channel output deliberately retains the `Zll_` prefix.
Grouped DSIDs share one explicit sample definition.  The companion audit proves
the exact year expansion and merge consumer for each component.

## Reproduced full-fit regression failures

The required focused command was initially run from `Fit/` after
`source setup.sh`.  Both tests failed:

```text
test_combined_routes_nominal_and_alternative_independently
AssertionError: 'ttbar_nonallhad_Sherpa' != 'ttbar_nonallhad'

test_data_and_alt_targets_share_nominal_model
data nominal samples:
  ('ttbar_nonallhad', 'W_jets_Sherpa', 'Z_jets_Sherpa', 'single_top')
alt nominal samples:
  ('ttbar_nonallhad_Sherpa', 'W_jets_Sherpa', 'Z_jets_Sherpa',
   'single_top', 'diboson')
```

The cause is production settings, not generator capitalisation and not a stale
canonical-name expectation.  `settings_combined.ini` correctly declares
ttbar nominal `ttbar_nonallhad`, alternative `ttbar_nonallhad_Sherpa`, and the
four-sample nominal model.  `settings_combined_alt.ini` reverses those two
source roles and adds `diboson`.  Consequently the alt fit changes both the
model primary and the model composition instead of changing only pseudo-data.
The correction is implemented: the alternative settings now use the same
`ttbar_nonallhad`, W+jets, Z+jets and single-top nominal model as the data fit,
retaining Sherpa solely as the alternative pseudo-data primary.  The focused
tests and the full Fit suite pass.  Zll routing remains independently Sherpa
nominal/MadGraph alternative.

## Implemented quality model

The misleading fixed-WP variable is now
`max_W_HyPER_GN2_WP_rank_NOSYS`; active code contains no reference to its old
name.  The rank mapping and selections are numerically unchanged.  Continuous
role scores are derived from

```text
D_b = log(pb / (0.20*pc + 0.01*ptau + 0.79*pu))
```

as `jet_bHad_HyPER_GN2_discriminant_NOSYS`,
`jet_W1_HyPER_GN2_discriminant_NOSYS`, and
`jet_W2_HyPER_GN2_discriminant_NOSYS`.  The minimum and maximum W variables
propagate the explicit `-1000` invalid sentinel if either assignment is
invalid.  Larger values are more b-like.  The study axis is finite `[-15,15]`;
underflow, overflow and the invalid sentinel are counted separately and are
not silently selected.  Its exact established threshold edges are WP90
`-1.34`, WP85 `-0.378`, WP77 `0.844`, WP70 `1.892`, WP65 `2.669`, plus the
candidate edge `6.0`.

The pre-WP65 diagnostic parents are:

```text
Reco:
  bLep pT, bHad pT, bLep PCBT, bHad PCBT, nJets,
  bHad raw GN2, min-W raw GN2, max-W raw GN2

Truth:
  the eight reconstructed axes, then
  bLep flavour, bHad flavour, W1 flavour, W2 flavour

mult3:
  bLep pT, bHad pT, nJets, bHad raw GN2, min-W raw GN2,
  max-W raw GN2, mult3, bLep flavour, bHad flavour,
  W1 flavour, W2 flavour
```

Truth codes are `5=b`, `4=c`, and all other represented codes are light.  The
diagnostic selection is the electron baseline, transverse-mass, MET and
electron-pT requirements plus a valid HyPER assignment, before
`Electron_pass_bhadtag_HyPER_NOSYS`.  The separate mult3 parent retains the
audited direct product of the hadronic-top, leptonic-top and hadronic-W scores;
mult3 remains diagnostic-only.

The compact single-b fit parent remains after the legacy WP65 bHad anchor and
retains bLep SV mass, bLep pT, `m_lb`, and compact bHad/min-W/max-W score
partitions.  The double-b parents are before that anchor and retain one
event-level average b-role SV mass, ordered bLep/bHad pT and PCBT, W quality,
and, for MC, the ordered bLep/bHad truth pair.  Thus a source event fills one
Poisson observation, not separate bLep and bHad observations.

Postprocess jobs are now:

| Job | Name | Effect |
|---:|---|---|
| 9 | fixed-WP W-veto diagnostics | read-only CSV/PDF/PNG |
| 11 | continuous ttbar b-quality diagnostics | read-only CSV/PDF/PNG |
| 12 | quality-profile projection | validated atomic ROOT publication |

The reduced explicit profiles are `fixed_w0tag90`, `fixed_w0tag85`,
`fixed_w0tag77`, raw bHad `D_b>6`, symmetric W `max-W<-1.34`, asymmetric W
`min-W<-1.34 && max-W<0.844`, and their configured combined validation profile.
No scan automatically promotes a threshold to production.

## Fit routing and double-b construction

The default `single_bLep`, no-veto, no-profile settings render the same region
and sample structures as settings that omit all three keys.  Fixed-WP and raw
single-b names insert respectively `W0TagXX` or the exact profile token into
both ROOT directory and histogram names.  Double-b regions are

```text
DOUBLE_B_<profile>_PCBT<bLep>_PCBT<bHad>_<bLep low><high>_<bHad low><high>
```

and ROOT objects use the corresponding
`double_b_SV_mass_<region>[_<ordered truth pair>]` name.  Ordered truth pairs
are `bb, bc, bl, cb, cc, cl, lb, lc, ll`.  The configurable rate groups are
`bb=(bb)`, `bX=(bc,bl)`, `Xb=(cb,lb)`, and
`XX=(cc,cl,lc,ll)`.  For component `(f1,f2)`, the generated model applies
`SF_f1(bLep pT,bLep PCBT) * SF_f2(bHad pT,bHad PCBT)` using the shared global
SF parameters.  No W-specific SF or nuisance is present.  Double-b mode omits
the legacy electron blocks and retains the unchanged muon two-probe model.

## Reduced validation record

The coherent mc23a input slice uses at most 10,000 events for each of
`ttbar_nonallhad_2022`, `ttbar_nonallhad_Sherpa_2022`,
`W_jets_Sherpa_2022`, `Z_jets_Sherpa_2022`, and `single_top_2022`, plus the
accessible bounded data input.  FastFrames configuration validation found 499
regions and 5,660 booked histograms.  Real diagnostic production gave 10,463
data/MC score rows and 210 overlap rows.  Job 3 published 80 data histograms
and 9,504 histograms per MC file; strict closure checked 72 data and 5,984 MC
projections with maximum relative differences no larger than `1.243e-15`.
Job 12 published 144 double-b plus 2 single-b data templates and 1,440
double-b plus 64 single-b templates per MC file.  Config audits validated 96
fixed-WP, 96 raw-profile, and 1,440 double-b histogram references across the
five MC files.

All four requested alt-MC closure fits completed with Minuit status zero.  In
the 20--40 GeV reduced bin, the baseline, fixed-W0Tag90 and asymmetric-raw
WP90 b-SFs are respectively `0.100 +/- 2.677`, `0.100 +/- 2.882`, and
`0.100 +/- 1.903`; all sit at the configured lower bound.  The double-b
unity-fixed-NF validation gives `0.924 +/- 0.638`.  A separate explicitly
diagnostic floating-pair-NF fit gives `0.741 +/- 0.530`, with correlations to
`bb,bX,Xb,XX` of `-0.316, +0.0176, -0.0754, +0.191` at WP90.  These bounded,
statistically sparse results validate routing and execution only.  They do not
approve a double-b NF treatment or establish production physics performance.
The corresponding nominal-template electron-region yields and effective event
counts in the retained 20--40 GeV bin are baseline `89.486 / 431.84`, fixed
W0Tag90 `57.958 / 270.82`, asymmetric raw `71.713 / 333.61`, and double-b
W0Tag90 `25.870 / 128.41`.  These are weighted sums and
`N_eff=(sumw)^2/sumw2`, not ROOT entry counts.

Outputs are below
`/data/leet/FFTutorial/ttbar_b_quality_reduced_chain_29_7/{all,splitByPt,qualityProfiles}`
and `diagnostics/ttbar_b_quality/{tables,plots}`.  Fit workspaces and results
are below `Fit/trex-output-sim-ttbar_sl/` using the human-readable validation
fit names.  Failed intermediate fit attempts were moved to recoverable
`/tmp/...stale...` directories and were not used.

The unresolved physics choices are the production double-b normalisation
policy, whether any raw profile should be approved, and validation of the W
anti-tag as a fixed reconstruction-quality selection.  In particular, the
existing NormFactors do not calibrate W anti-tag efficiency.  Production use
requires nominal/alternative efficiency, data/MC score modelling, full-stat
alt-MC closure, SF stability and targeted-correlation studies.
