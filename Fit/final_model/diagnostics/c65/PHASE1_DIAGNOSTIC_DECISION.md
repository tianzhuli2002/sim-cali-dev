# Historical Phase 1 diagnostic decision

This is the Phase 1 snapshot before the completed likelihood-aligned
decomposition, CvsLight candidate fit, and Zll profiled-information audit.
Its fit recommendation and status claims are historical. Current decisions
are in the resolution campaign's `FINAL_PHYSICS_DECISION.md` and
`CAMPAIGN_STATUS.md`.

## 1. Why C77 closes better than C65

The selected b-containing W-pair fraction is lower in C77 than C65 in both
generators: alternative 0.154 versus 0.812, and nominal 0.130 versus 0.769,
aggregated over the exact ordered pT cells. However, normalized mSV shapes
alone do not explain the C65/C77 fit difference: their usable mean matched-cell
S_sep is larger in C77, and the measured yield-weighted shape-only mSV
excursion is 0.00822 of the total C65 W-pair yield versus 0.00931 in C77.
Composition therefore reduces the selected b-pair fraction but does not by
itself demonstrate less total shape exposure or explain C77 protection at fit
level. The exact projection and closure evidence is in
`diagnostics/c77_control/C65_VS_C77_SUMMARY.md`.

## 2. Active versus companion b

The exact ordered rank axes establish the labels. In 65×100, W1 is the active
C65 probe, so `bl` has b active and `lb` has b companion. In 100×65, W2 is
active, so `lb` has b active and `bl` has b companion. Across nominal and
alternative MC, C65 b-active fractions are effectively 1.000 in both
categories and raw-GN2 children. This means the b-containing population
directly occupies the SFc-sensitive coordinate.

## 3. bHad shell

The source partition closes in both SumW and SumW2 and closes to the archived
K1 selected C65 templates. The aggregate bHad-shell enrichment is
`1.197 ± 0.014` in nominal Sherpa and `1.147 ± 0.003` in Powheg+Pythia. Every
C65 pT bin has `R_enrich > 1` and usable N_eff, but the aggregate is below the
predeclared 1.5 requirement. Decision: `BHAD_SHELL_CONTROL=NOT_INFORMATIVE`;
do not add this control to a candidate fit.

## 4. bLep shell

The aggregate bLep-shell enrichment is `1.187 ± 0.015` in nominal Sherpa and
`1.148 ± 0.003` in Powheg+Pythia. Every pT bin has `R_enrich > 1` and usable
N_eff, but the aggregate again fails 1.5. Decision:
`BLEP_SHELL_CONTROL=NOT_INFORMATIVE`; it is not a first-round fit handle.
Neither shell advances, so no four-way tag-shell split is considered.

## 5. Best data-observable separation

`wprobe_W_daughter_match_count` is truth-only and excluded from candidate
ranking. The current raw-GN2 discriminator has the strongest source-level
separation, but its threshold-6 split is already in K1. Among additional
available tagger observables, pair maximum CvsLight is the strongest matched
candidate in the 60–140 GeV cell; W-probe CvsB and log(pc/pb) are not present in
the saved parents. The exact refreshed ranking and effective statistics are
in `diagnostics/c65/BL_LB_DISCRIMINATOR_RANKING.md`. The saved W-mass edges do
not represent the exact 60.4–100.4 GeV GOOD_W window; no W-mass cut is frozen.
The separate 14D pretag reconstruction parent adds W mass, `hyper_mult3`, and
hadronic-top mass jointly with the tag shells; its 67,702 source-bin rows close
in SumW and SumW2 in all 26,238 tight-plus-shell comparisons. That parent
integrates over raw-GN2 child, so these variables do not define a child-specific
fit split. See `diagnostics/c77_control/B_CONTROL_RECONSTRUCTION_SUMMARY.md`.

## 6. Misassignment and top-b leakage

The old nominal Sherpa compact parent reported match count -1 because its
producer only recognized event_jet_truth_idx. The checked Sherpa source files
contain six scalar closest-reco-jet indices and six ΔR < 0.3 match counts;
5,000 events from each DSID verified the semantics. A corrected adapter now
uses count-one links as unique and preserves nonunique or incomplete
top-b origin as ambiguous. Powheg's six-entry vector follows the same role
logic.

A focused C65 parent over all 2,251 exact Sherpa 700809/700810 mc23a/d/e
files closes all 872 populated raw-to-C65 projection cells in SumW and SumW2.
Known top-b contributes 71.0% of fitted-range bl/lb SumW and 77.6% of SumW2.
The ambiguous/inconsistent share remains 21.4% of SumW and is not reassigned;
known top-b still exceeds all other origins combined.
SHERPA_ORIGIN_LABEL_STATUS=BUG_FIXABLE
BL_LB_ORIGIN=TOP_B_LEAKAGE_DOMINANT

Historical compact parents remain unchanged. Exact results are in the
resolution campaign diagnostics/c65/W_MATCH_ORIGIN_AUDIT.md and its closure
and marginal CSVs.

## 7. SV-state modelling

Aggregated over C65 pT and ordered-parent orientations, the `bl` state is W1
only in 96.14% of nominal and 95.56% of alternative MC; the `lb` state is W2
only in 91.01% and 91.17%, respectively. The largest corresponding aggregate
state-fraction change is 0.58 percentage points. This does not indicate a
large generator-driven state migration. The archived state comparison has neither fitted mSV nor raw-GN2 child.
The new C65 origin parent contains both axes jointly with truth origin. Per-pT results and
effective counts are in `diagnostics/sv_state/SV_STATE_INTERPRETATION.md`.
The 140–400 GeV nominal `lb` W1-only weighted fraction is −0.367% from signed
MC weights; it is retained unchanged and is not a probability in that cell.

## 8. Child-specific SFc truth

Invalid. `GN2lt6` and `GN2ge6` are mutually exclusive, exhaustive partitions of
the selected templates and close in SumW and SumW2 for both generators. The
parent is post-selection and has no matched pretag charm numerator/denominator
or weighted efficiency closure. A child SFc would not have an exact physical
efficiency definition. Decision: `CHILD_SFC_TRUTH=INVALID`; no child SFc
candidate is allowed.

## 9. Shape dimensionality

One normalized mode explains 99.6556% of the alternative-minus-nominal C65
bl/lb mSV shape norm under the predeclared 90% threshold. Its normalized
three-bin direction is `(0.7065, 0.0012, -0.7077)`, moving weight between the
first and third fitted mSV bins. The SVD retains the ordered pT, parent
orientation, companion-pT and raw-GN2 child rows. This supports testing one
correlated shape direction before considering separate bl and lb modes.

## 10. Justified fit changes

The bHad and bLep shell controls, W-mass split, and child-specific SFc are not
justified. The only supported first production candidate is one correlated
leading bl+lb mSV shape nuisance. Previous one-component hybrid shape oracles
showed a +20.91% median direct-bias improvement with the `lb` shape (4/4 C65
bins moving as expected; median uncertainty 0.831× K1) and +17.55% with the
`bl` shape (3/4 bins; 0.820× K1). These are diagnostic oracle comparisons,
not a new closure measurement. A source-isolated alt-like morph must be
defined and audited before fitting. The current generated W-probe sample
blocks aggregate ttbar and non-ttbar input files, so a candidate
implementation must prove that the nuisance changes only the intended ttbar
source and preserves the existing background sum, normalization, and support.
At the Phase 1 gate, no candidate fit had been run. The follow-up resolution
campaign then implemented the source-isolated A1 morph and fit it on exact K1
support. A1 was healthy but failed closure (1/4 C65 SFc pulls within 2, with
the 60–140 GeV pull at +3.764), so it was rejected for freeze. The exact
candidate result and source-level Herwig check are in
`../../../2026-10-04-c65-resolution-campaign/results/A1_FIT_DECISION.md` and
`../../../2026-10-04-c65-resolution-campaign/diagnostics/c65/A1_SECOND_GENERATOR_SOURCE_AUDIT.md`.
