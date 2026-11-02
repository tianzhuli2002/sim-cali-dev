# W workstream: direct M source and likelihood decision

## Live state and provenance

The full source-only Uproot scan PID 411421 finished at 2026-10-19 14:25 CDT. It scanned the validated MC23E Pythia, Herwig, and Sherpa `reco` trees and passed selected-parent count, SumW, and Sumw2 closure for all three inputs. The full-scan products are `W_ALL_PAIR_M_AND_QUALITY_UPROOT.csv`, `_PROVENANCE.json`, and `uproot_source_pass.log` in this directory. The full scan did not run an SF fit.

An independent audit of the result found two classification defects after the scan. The original source CSV and log are preserved as raw provenance. `W_ALL_PAIR_M_AND_QUALITY_UPROOT_LABEL_CORRECTED.csv` applies the first, label-only correction and is not yet the final source table because the Sherpa duplicate-role issue remains unresolved. Derived outputs from before each fix are retained with `INVALID_STATE_LABEL_MAP` and `INVALID_DUPLICATE_ROLE` suffixes.

## Correctness findings

1. **0W/2W label inversion.** The vector pass stored `nm = number of selected W legs matching the two hard-W daughter jets`, where `nm=0,1,2`, but initially labelled indices as `2W,1W,0W`. The saved `correct_w_m_state_labels.py` relabels all direct-M, pair-M, and score/mjj quality rows without changing counts or weights. After relabelling, Pythia and Herwig direct-state counts exactly match `TTBAR_W_TRUTH_MATCH_STATES_MC23E.csv`; their P2W SumW fractions are 66.8040% and 57.0153%, matching the independent 66.8040% and 57.0153% values.

2. **Sherpa duplicate daughter-role match.** The initial vector logic allowed both hard-W daughter roles to be uniquely associated with the same reco jet. The independent state table identifies these as unknown. In Sherpa, current label-corrected counts are 1,143,380/589,464/100,946/5,420 for 2W/1W/0W/unknown, while the independent counts are 1,131,128/589,464/97,926/20,692. The 15,272-event unknown deficit is the sum of 12,252 extra 2W and 3,020 extra 0W events. This matches the omitted `i1 != i2` rule. Pythia and Herwig agree exactly and have no material affected population. The corrected main and mjj scripts now route two unique roles with the same reco index to unknown. A Sherpa-only full source pass is still required; current Sherpa M rows and quality rows are invalid.

3. **m_jj units in the full pass.** The loaded PID 411421 code divided `W_HyPER_mjj_NOSYS` by 1000, although the branch is already in GeV. Only `2W_purity_by_mjj` rows from that pass are invalid. Pair/M counts, parent closure, and max-score bins are unaffected. The targeted raw-GeV mjj pass is in flight under PID 1764781. It loaded the old state-label and duplicate-role mapping, so its Pythia/Herwig output can be relabelled after completion; its Sherpa output must be replaced from the corrected Sherpa full pass.

The direct selected-pair table is partitioned by all ordered reconstructed pair flavours (`ll`, `lc`, `lb`, `cl`, `cc`, `cb`, `bl`, `bc`, `bb`, `unknown_pair`) and W1/W2 reconstructed-pT cells. Unknown M and unknown pair states remain explicit. The source table retains event count, SumW, Sumw2, and effective statistics. All SF projections below are finite-response proxies, not an exact workspace Jacobian/Fisher projection.

## Direct M source and composition transfer

The independent selected-parent truth table establishes the global source fractions:

| Generator | 2W | 1W | 0W | Unknown |
|---|---:|---:|---:|---:|
| Pythia | 66.804% | 26.848% | 4.488% | 1.860% |
| Herwig | 57.015% | 30.464% | 10.464% | 2.056% |
| Sherpa | 65.778% | 28.664% | 5.232% | 0.326% |

The corrected Pythia and Herwig full table reproduces their direct-state count/SumW/Sumw2 partitions exactly. Sherpa source predictions are withheld pending the corrected Sherpa pass.

In the reconstructed W1/W2 20–40 GeV cell, Pythia has P(2W | known M)=52.54%, while Herwig has 39.96% (alpha-logit −0.509); Sherpa's current row is invalid. Across diagonal reconstructed-pT cells, the Herwig logit shifts are −0.509 (20–40), −0.508 (40–60), −0.311 (60–140), and −0.149 (140–400). These are conditioned on the selected reconstructed pair cell and exclude unknown M from the logit denominator; unknown remains separately tabulated.

Using Pythia conditional pair-flavour fractions in 2W and known 0/1W states, the M-only Herwig counterfactual predicts the low-low `lc+cl` fraction to fall from 38.87% to 35.93% (−2.94 pp), while the actual Herwig fraction is 37.38% (−1.49 pp). At 40–60 it predicts −2.28 pp versus an actual −0.59 pp; at 60–140 it predicts −1.07 pp versus an actual −0.77 pp. M therefore has the correct source direction in the low-pT charm cells, but its composition-only movement is stronger than the actual generator movement in the two lowest diagonal cells. The current diagonal weighted-binomial approximations put those M-only versus actual differences at about 5.6 and 5.3 combined-statistical standard deviations; cross-pair and shared-mixture covariance are omitted. The complete all-pair rows and source errors are in `W_M_PAIR_COUNTERFACTUAL.csv` once the Sherpa rows are replaced.

Within fixed direct M state in the 20–40 pair cell, Herwig/Pythia `lc` and `cl` fractions differ by less than 0.7 pp in 2W and 1W, while the 0W conditional fractions differ by +4.18 pp (`lc`) and +5.32 pp (`cl`). The major low-pT transfer is therefore consistent with the change in M population acting on the strongly different Pythia 2W versus 0W pair-flavour response, with an additional within-state residual in 0W. Full ordered-pair details are in `W_M_WITHIN_STATE_PAIR_FRACTIONS.csv` for the validated Pythia/Herwig rows.

## Comparison with the free1c fit direction

For Herwig, the M-only alternative/Pythia one-charm-to-ll ratios by charm-leg reconstructed-pT are 0.88976, 0.94250, 0.96974, and 0.98565. Their inverse, counteracting template factors are 1.12390, 1.06101, 1.03120, and 1.01456. The exact fitted free1c multipliers are 1.09418±0.03204, 1.08661±0.02082, 1.06700±0.01288, and 1.08900±0.03270. The first three source corrections differ from the fitted factors by approximately 0.9, 1.2, and 2.7 standard deviations when the small source statistical error is combined with the fit-factor error; the 140–400 source correction is far smaller than the fitted factor. The leading 20–40 correction has the right sign and compatible scale, but one common amplitude does not describe all pT cells.

In the 20–40 source pair-flavour vector, the inverse M correction has weighted cosine +0.895 with the exact fitted free1c template direction; the source movement itself has cosine −0.895. The weighted residual fraction is 0.446. This uses diagonal approximate pair errors and the historical free1c response, not the exact M likelihood derivative.

## Fit-facing SFc proxy and conditional-SV comparison

No compatible direct M → 20-coordinate SFc Jacobian/Fisher product exists. A bounded finite-response proxy is constructed from the exact saved free1c coordinate movement, scaled by `log(M-only alt/Pythia 1c-to-ll response) / log(exact fitted free1c multiplier)`. The source term estimates the SF bias to remove from the baseline; its inverse is the fit correction. The diagonal baseline-fit-error weighted cosine of the M source-correction proxy with the exact conditional-SV fit displacement is +0.968, with a 0.250 residual fraction. This is proxy-only alignment; exact fit covariance and cross-cell Jacobian are unavailable.

The existing `W_DIRECT_M_FITVISIBLE_SV_ORACLE.csv` contains per-pair/pT/WP M factors and a diagonal source-shape chi-square diagnostic; `W_DIRECT_M_FITVISIBLE_SV_TARGETS.csv` contains M×SV-state/origin yields. Neither contains an SFc coordinate response. `TTBAR_COORDINATE_SCOREBOARD.csv` stores fitted coordinate movements for named, already-run modes (including free1c and conditional-SV), but no per-template-bin likelihood derivative for the new all-pair M vector. The baseline `CorrelationMatrix.yaml` supplies parameter correlations/covariance, not this missing template-to-SF Jacobian. Thus the 20-coordinate M result below is explicitly a free1c finite-response scaling proxy; an exact Fisher/Jacobian projection cannot be reconstructed from current fit-influence assets.

At the two dominant low-pT cells, the local source-bias proxy is +0.0683 SFc at WP85/20–40 and +0.0624 at WP90/20–40. Subtracting those estimated biases from baseline pulls +4.287 and +4.010 gives residual proxy pulls −0.872 and −0.806. The proxy slightly overcorrects the coordinates; it has the right sign and the same scale as the baseline bias. The exact conditional-SV fit movements are −0.06157 and −0.05837, close in direction and size to the corresponding M source-correction proxies. The other 18 coordinates are in `W_M_SFC_LINEARIZED_PROXY.csv`. This is a finite-response scale estimate only; it is not an exact causal source-to-SF projection.

The compact figure `W_M_SFC_COORDINATE_PROXY.png` shows all 20 coordinates, with the 20–40 WP85/90 coordinates highlighted. Its M line shows the source-corrected SF estimate, not the physical source bias.

## Independent W-quality handle and fit-input audit

The corrected max-HyPER-score source distribution shows useful MC purity separation in Herwig: P(2W | max score) increases from 43.55% for score <0.25 (effective N 248,966) to 56.42%, 64.79%, and 74.30% across the next bins, with effective N 168,772, 148,194, and 129,320. Unknown counts remain separately recorded. The corrected raw-GeV m_jj purity result is pending.

This source-level separation does **not** establish a direct-M data constraint. I inspected the active candidate configuration `trex-output-sim-ttbar-sl/configs/config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sl_alt_WAnti90_NFb2bin_charm_factorised_exact1cll.config` and recursively inspected the ROOT keys in every configured Run-3 data/MC file under both `/data/leet/FFTutorial/sim_cali_postprocess_5_9/splitByPt` and its compact parent `/data/leet/FFTutorial/sim_cali_postprocess_5_9/all`: `data_run3.root`, `ttbar_nonallhad_run3.root`, `ttbar_nonallhad_Herwig_run3.root`, `W_jets_Sherpa_run3.root`, `Z_jets_Sherpa_run3.root`, `single_top_run3.root`, and `diboson_run3.root`. None contains the tested source variables `max_HyPER_score` or `W_HyPER_mjj`.

The parent ROOTs do contain the maintained `d1c_score_MuonCalibrationD1cDiagnosticsReco` parent (and its 13D variant) in data and all configured MC. Per the fit YAML this is `D1c=max(W1,W2)` for the CvsLight score, exposed as `probe_W_D1c_NOSYS`; it is distinct from the tested `probe_W_max_HyPER_score_NOSYS` and `W_HyPER_mjj_NOSYS`. Its data presence makes it a possible candidate control observable, but direct-M purity versus D1c has not been measured. The MC23E source trees used by the direct-M scan expose only the max/mean HyPER score branches among score-named W observables, not a D1c branch. The existing compact MC histograms do not carry direct-M labels. Therefore the relation needed to use D1c for alpha_M is unvalidated and cannot be recovered from the completed direct-M product; it needs a joint direct-M×D1c source product (from a compatible ntuple/input with that variable) and a fit-facing response study. The current exact alpha_M identifiability gate remains unmet.

## Decision and scope

**Observation:** Pythia and Herwig direct M states are independently validated. Herwig has a large 2W deficit, and its low-pT M-only pair-composition correction has the sign and approximate scale required by the free1c fit and the SFc pulls. The source-corrected finite-response proxy reduces the two dominant low-pT pulls to about 0.8 sigma in magnitude. The maximum-score source distribution has substantial 2W purity separation, but that exact score is absent from candidate histograms; a distinct data/MC D1c score parent exists, with its direct-M purity relation unmeasured.

**Interpretation:** M composition is now a credible leading causal explanation for the Herwig low-pT SFc bias. The source-only M transfer overpredicts the actual Herwig one-charm composition shift in the lowest two diagonal pT cells and fails to describe the high-pT free1c factor, so it is not yet established as a complete mechanism. The coordinate mapping remains an approximate free1c response proxy.

**Decision:** no exact alpha_M fit was run. The Sherpa duplicate-role-corrected source pass and corrected m_jj quality result remain outstanding. The existing D1c data/MC parent might be usable, but the current direct-M source products do not contain D1c and no M-conditioned D1c response has been validated. A joint direct-M×D1c source product and fit-facing response are the minimal physics blockers. After those inputs exist and corrected Sherpa/source results are reviewed, the smallest candidate would be a parent-preserving logit shift of known 2W fraction with unknown M separate and all pair flavours varied according to Pythia conditional responses at fixed true-flavour PCBT probability. The current free1c scaling proxy is not a substitute for an exact fit.

## Reproduction commands

From `Fit/` after sourcing `setup.sh`:

```bash
.venv/bin/python 2026-10-19-causal-completion/w/correct_w_m_state_labels.py
.venv/bin/python 2026-10-19-causal-completion/w/analyze_w_m_counterfactual.py \
  --input 2026-10-19-causal-completion/w/W_ALL_PAIR_M_AND_QUALITY_UPROOT_LABEL_CORRECTED.csv \
  --output-prefix W
MPLCONFIGDIR=/tmp/matplotlib .venv/bin/python \
  2026-10-19-causal-completion/w/plot_w_m_sfc_projection_proxy.py \
  --input 2026-10-19-causal-completion/w/W_M_SFC_LINEARIZED_PROXY.csv \
  --output 2026-10-19-causal-completion/w/W_M_SFC_COORDINATE_PROXY
```

The final reproduction path will additionally merge the corrected Sherpa-only full source pass and replace the current in-flight mjj output as described in the final provenance JSON and `W_FULL_SCAN_MJJ_UNIT_PROVENANCE.md`.
