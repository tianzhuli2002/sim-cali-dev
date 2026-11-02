# Workstream A: conditional W-mSV evidence

## Inputs and method

The source comparison uses the exact maintained ttbar inputs:

- Pythia: `/data/leet/FFTutorial/sim_cali_postprocess_1_10/all/ttbar_nonallhad_run3.root`
- Herwig: `/data/leet/FFTutorial/sim_cali_postprocess_1_10/all/ttbar_nonallhad_Herwig_run3.root`

The source parent is the 9D `NOSYS/MuonCalibrationReconstructionTruthParent` sparse histogram, with average W-pair SV mass, ordered W-jet pT and PCBT ranks, ordered reconstructed fit flavour, W-daughter match count, mjj, and mult3. The tables restrict to triangular common pT pairs from 20–400 GeV, PCBT ranks 1–6, and `ll/lc/cl`, matching the fitted ttbar support. M-only source comparisons preserve the pT-pair/flavour total and use diagonal Sumw2. They are source diagnostics, not a full-fit likelihood or causal decomposition.

The exact fit outputs are the baseline and `ttbar_herwig_pythia_bnf2_lcl_wconditional_msv_common_support_exact` results under `/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/`. Both RooFit results have status 0 and covQual 3. The input truth values are from `Fit/2026-10-16-corrected-sherpa-closure/results/TTBAR_GENERATOR_TRUTH.csv`.

## M: exactly two matched W daughters versus fewer

In the exact selected support, the truth-linked parent gives:

| Quantity | Pythia | Herwig | Herwig − Pythia |
|---|---:|---:|---:|
| `match=-1` fraction | 35.24% | 45.15% | +9.91 pp |
| known-match fraction | 64.76% | 54.85% | −9.91 pp |
| `P(2W | match known)` | 96.36% | 96.25% | −0.11 pp |
| `P(2W)` among all match states | 62.40% | 52.79% | −9.61 pp |

`wDaughterMatchCountAllowMissing` in `Root/Variables.cc` returns -1 for unavailable or inconsistent indices; it is not a physical `<2W` value. Therefore the 9.61 pp all-state difference cannot be reported as a 2W-vs-<2W composition difference. The valid complete-case M fraction differs by only 0.11 pp.

The all-support, fit-visible source diagonal-chi2 is 71,734 raw and 71,457 after a total-preserving, known-match-only M reweight (0.39% reduction). If the invalid step of treating `-1` as `<2W` is made, it falls to 22,844 (68.2% reduction), demonstrating that the apparent M explanation is driven by unknown match availability. Restricting to c-labelled SFc coordinates, raw chi2 is 8,064.6; known-only M changes it to 8,063.3 (0.016% reduction). The invalid `-1` reclassification lowers that restricted sum by 3.12%.

## Fixed-2W response, then V versus S

For the c-labelled jet leg in each SFc pT/WP coordinate, with a PCBT100 partner and exactly two matched W daughters, the mean Herwig-minus-Pythia any-valid-SV fraction is effectively zero across the 20 coordinates (mean −0.009 pp, RMS 1.43 pp; range −1.81 to +4.90 pp). Among events with any valid SV, the both-valid fraction changes by only +0.188 pp on average (RMS 0.268 pp; range −0.191 to +0.439 pp). In the both-valid subset, a three-band (0–2, 2–6, 6–10 GeV) source mass-shape comparison after total normalization has median diagonal chi2 0.48 for 2 degrees of freedom and maximum 4.15. The maintained fit merges these bands into one both-valid bin.

The source encodes average W-pair mSV using distinct ranges: negative for neither valid, 0–10 GeV for both valid, 10–20 GeV for W1 only, and 20–30 GeV for W2 only. In the exact calibration support no nonzero source content lies above the fit edge at 26 GeV. The fit uses edges `[-1000, 0, 10000, 26000]` when a PCBT100 partner is present, so its retained W-mSV response is V-like state information (none / both / one), with no continuous S shape. This is confirmed in `Fit/src/config_tools/region_renderer.py`.

The exact candidate config's `W_CONDITIONAL_MSV_RESPONSE_COMMON_SUPPORT` systematic applies to 1,140 `clenh_*` samples. Its CL-enhanced region bins are the three W-mSV states for a PCBT100 partner and a single yield bin otherwise. Thus the candidate changes the fit-visible no/both/single W-SV state yields. It does not add a continuous W-mSV spectrum within those states. The B-enhanced regions elsewhere in the config use b-jet SV-mass bins; they are not samples of this conditional W-mSV systematic.

## Exact fit outcome and causal limit

Across the 20 SFc coordinates, the pull RMS relative to the matched generator truth falls from 1.743 in the baseline fit to 0.565 in the conditional-mSV fit. For example, SFc PCBT85 20–40 GeV moves from +4.29 sigma to −0.36 sigma. Both fits converge with status 0 and covQual 3; candidate errors are at most about 2.3% larger than baseline. The candidate response nuisance alpha is correlated with SFc85 20–40 at about −0.40.

The summed SFc pull-squared falls 60.73→6.39 (89.5%). PCBT85/20–40 and PCBT90/20–40 account for 33.6% and 29.2% of that net reduction; PCBT77/20–40 adds 9.4%. Sixteen coordinates improve in pull-squared and four worsen slightly, with the net gain dominated by the three 20–40 GeV WPs above.

This establishes that the conditional-mSV model improves the fit closure. The truth-linked source evidence does not identify a large physical M, V, or within-both-valid S mismatch among known exact-2W events. The strong all-support M result appears only if unavailable `-1` matching is misclassified. Thus the existing products do not yet establish the physical mechanism responsible for the fitted correction; the conditional response may absorb an effect outside the measured fixed-2W observables.

The compact source products used for the historical exact-fit audit did not support a true hard-W charm (`C`) test: they stored reconstructed ordered fit flavour and a match count, not the hard-W daughter PDGs or identities. The fullsim event-linked analysis below supplies those inputs. The historical `lc/cl` categories remain reconstructed-flavour proxies.

## Fullsim event-linked MC23e truth analysis

The new read-only analysis uses the complete, validated semileptonic MC23e fullsim ntuples for Pythia, Herwig, and Sherpa. It applies the `MuonCalibrationTruthParent` selection, including the selected bLep WP85 and bHad WP77 parent, then identifies the hadronic W from the after-FSR daughter PDGs. A selected W pair is `2W` only when both distinct selected HyPER jets are the unique matched reco jets of those two hard-W daughters. Known `0W` and `1W` remain separate; incomplete or inconsistent role matching is `unknown`, never physical `0W`.

The selected parent contains 2,418,268 Pythia, 1,007,472 Herwig, and 1,839,210 Sherpa events. The weighted W-pair match fractions are:

| Selected W-pair state | Pythia | Herwig | Sherpa |
|---|---:|---:|---:|
| `2W` | 66.80% | 57.02% | 65.78% |
| `1W` | 26.85% | 30.46% | 28.66% |
| `0W` | 4.49% | 10.46% | 5.23% |
| `unknown` | 1.86% | 2.06% | 0.33% |

Thus Herwig has a real selected-pair matching-state shift relative to Pythia, dominated by less `2W` and more `0W`; Sherpa is much closer in its known match states. These are source fractions in the selected parent. The existing `wprobe_W_daughter_match_count` scalar uses a hadronic side inferred from match-count patterns and differs from the direct PDG-plus-six-role state in 135,872 Pythia, 52,614 Herwig, and 45,160 Sherpa selected-parent events. The direct analysis does not use that scalar to classify states. This is why the older scalar cannot stand in for hard-W topology when the top side is ambiguous.

Among exact-`2W` selected parents, the hard-W one-charm fraction is 48.22% for Pythia, 48.35% for Herwig, and 50.46% for Sherpa; the rest are true zero-charm W decays, with no two-charm W decays in these samples. This substantially narrows the interpretation of the historical free-1c fit gain: it is not evidence for a large Herwig-versus-Pythia hard-W charm-composition shift. It does not by itself exclude a selected-charm response difference.

At fixed `2W`, true `1c+1light`, selected charm-leg pT/exclusive-PCBT bins, and a rank-1 partner, the selected charm-daughter truth-flavour label is `c` in about 99.5% of supported cells for all three generators. The median Herwig-minus-Pythia change across 20 cells is −0.02 percentage points; Sherpa-minus-Pythia is +0.15 pp. This is a selected-jet truth-label check, not an SFc efficiency or a likelihood response measurement. The sparse 140–400 GeV / loose-WP cells have low effective statistics and should not be interpreted as precise outliers.

For `V`, the fit-visible W-pair state is no valid SV / both valid / one valid. In the same exact-`2W`, true-`1c+1light` support, the median Herwig-minus-Pythia change in the pair any-SV fraction is +0.03 pp and the median change in both-SV given any-SV is +0.34 pp. Sherpa medians are +0.88 pp and +0.23 pp. Tails across the 20 pT/WP cells are larger and include low-effective-statistics cells; at 20–40 GeV and WP90, for example, the any-SV changes are +0.26 pp (Herwig) and −0.07 pp (Sherpa), while both-SV given any-SV changes are +0.19 pp and +0.71 pp.

For `S`, the fullsim source comparison splits the both-valid pair mass into 0–2, 2–6, and 6–10 GeV bands. The current fit merges those bands into one both-valid bin, so continuous within-state shape has no independent likelihood degree of freedom. The effective count in the both-valid subset can be very small, especially for Sherpa; for 20–40 GeV / WP90 it is about 262, 101, and 11 for Pythia, Herwig, and Sherpa respectively. No source shape difference is promoted from those tails.

Validation found zero non-finite event weights, zero weight-square inconsistencies, zero malformed role-vector lengths, zero fit-SV-state / encoded-mass disagreements, and no selected event beyond the current fit's 26 GeV mSV edge. One Pythia event carries the three-slot all-unmatched schema-3 sentinel; it remains `unknown`. Sherpa signed-weight cancellation is substantial, so `Sumw2` and effective counts are retained and some sparse weighted fractions can be outside [0,1].

These results complete the direct M/C-label/V/S source measurements but do not provide the required fit-bin counterfactual, SF-influence projection, or an exact M/V/C fit. The Herwig `2W` shift is a physical M lead for a likelihood-facing source projection; it is not yet a nuisance decision. The historical conditional-mSV exact fits remain numerically useful, while their physical attribution and portability remain unresolved. Keep fixed/shared `lcl`; do not promote free-1c or a continuous S direction on this evidence.

## Reproducibility and validation

Run from `Fit/` after the documented setup:

```bash
source setup.sh
PYTHONPATH=.:../Postprocess:../Postprocess/diagnostics/wprobe_fullstat_1_10:$PYTHONPATH \
python3 2026-10-18-causal-physics-next/continuation/ttbar_w/analyze_w_msv_stages.py
```

The analysis completed using ROOT 6.40.00, checked ROOT class/dimension and finite nonnegative Sumw2, enforced exact input and fit-result presence, checked M-reweight total closure, and verified no selected source content beyond 26 GeV. `python3 -m py_compile Fit/2026-10-18-causal-physics-next/continuation/ttbar_w/analyze_w_msv_stages.py` also passed. Outputs are five CSVs in this directory: match support, global M oracle, per-SFc M coordinates, fixed-2W SV state/mass coordinates, and exact-fit coordinates with per-bin pull-squared attribution.

The separate fullsim event-linked MC23E source analysis was run from `Fit/` after setup with:

```bash
source setup.sh
MPLCONFIGDIR=/tmp/mpl_causal python3 2026-10-18-causal-physics-next/continuation/ttbar_w/analyze_w_truth_identified_mc23e.py
```

It completed over the three explicit single-lepton source files and wrote 12 match-state rows, 36 hard-W charm-composition rows, 60 exact-2W C/V/S rows, and 40 portability rows to `2026-10-18-causal-physics-next/results/TTBAR_W_{TRUTH_MATCH_STATES,HARD_W_CHARM_COMPOSITION,FIXED2W_C_V_S,FIXED2W_PORTABILITY}_MC23E.csv`, plus `TTBAR_W_TRUTH_IDENTIFIED_PROVENANCE_MC23E.json`. The two figures are `plots/TTBAR_W_TRUTH_MATCH_STATES_MC23E.{png,pdf}` and `plots/TTBAR_W_FIXED2W_C_V_S_MC23E.{png,pdf}`. A structural validation confirmed finite numeric values, per-generator selected-event and sum-of-weights closure, match-state and hard-W charm fraction closure, pair-SV and any-SV closure, and non-empty plots. Provenance records zero non-finite weights, bad weight squares, malformed role vectors, and SV-state/mass disagreements; one Pythia all-unmatched sentinel is retained as unknown.

The historical compact-parent audit did not run new production or a candidate
fit. The fullsim truth analysis used the separately authorized MC23E ntuples
already produced for this campaign; it did not run an exact M/C/V/S fit. No
maintained configuration or shared source file was changed.
