# Presentation campaign — strong-model handoff

This is a navigation and evidence handoff for the subsequent integrated
physics/statistical interpretation. It is not a final calibration-model
choice.

## Audit paths

Pass 1 inventory and validity:

- audit/pass1/fit_inventory.csv
- audit/pass1/fit_validity.md
- audit/pass1/ttbar_data_config_diff.md
- audit/pass1/handoff.md

Pass 2 ttbar score-enabled failure:

- audit/pass2/ttbar_failure.md
- audit/pass2/optimal_vs_nod.md
- audit/pass2/wprobe_score_regions.csv
- audit/pass2/handoff.md

Pass 3 Zll model, mapped inputs and truth references:

- audit/pass3/zll_model_and_inputs.md
- audit/pass3/mapped_nominal_validation.csv
- audit/pass3/zll_truth_references.csv
- audit/pass3/handoff.md

Pass 4 numerical results:

- audit/pass4/physical_sf_results.csv
- audit/pass4/effective_nf_results.csv
- audit/pass4/closure_metrics.csv
- audit/pass4/parameter_correlations.csv
- audit/pass4/model_change_comparisons.md
- audit/pass4/handoff.md

Pass 5 bounded anomaly checks:

- audit/pass5/anomaly_investigations.md
- audit/pass5/targeted_diagnostics.csv
- audit/pass5/handoff.md

## Authoritative fit status

The presentation inventory contains 22 settings/configuration identities:
15 alternative-MC and 7 data. There are 21 final RooFitResults. Twenty
results are classified numerically valid with status=0, covQual=3 and
invalidNLL=0. The direct fixed-WP65 alternative-MC fit is retained with the
explicit flag valid_with_invalid_nll_flag and invalidNLL=12. The original
ttbar optimal data fit, p20_ttbar_optimal_data, has no final RooFitResult,
text result or correlation matrix. It must not be treated as a fitted point.

p20_ttbar_optimal_data_nod is valid: status=0, covQual=3,
EDM=3.1610e-08 and invalidNLL=0. Its exact result path is recorded in
audit/pass1/fit_inventory.csv. The score-enabled p20_ttbar_optimal_alt_mc is
also valid. The original and nod settings share an output root, so all
attribution uses the complete fit-name directory.

## ttbar numerical evidence

The valid alternative-MC ladder is summarized in
audit/pass4/model_change_comparisons.md and point-by-point in
audit/pass4/physical_sf_results.csv. The SFc bias RMS over 20 independently
floating points is:

- base: 0.3365;
- WAnti90: 0.3166;
- merged b-NF: 0.3114;
- raw-GN2: 0.0608;
- factorised W: 0.1693;
- factorised W plus exact1c score: 0.1696;
- optimal: 0.0501.

Only factorised W to factorised W plus score is score-isolated. The score
changes one-charm normalisation values and errors, but not the aggregate SFc
closure RMS in that controlled alternative-MC pair.

The valid optimal_nod data values include
SFb_pcbt65_20_40=0.9734 +/- 0.0060,
SFc_pcbt65_20_40=1.4144 +/- 0.1316 and
Ratio_W_1c_c20_40=0.9493 +/- 0.0313. Baseline-to-nod data is not score-only:
it also changes WAnti selection, bottom-NF pT binning, W normalisation and
raw-GN2 regions.

The score partition itself closed in Sumw and Sumw2 for the checked
100x90, 90x100 and 100x100 parent cells, with empty invalid children.
Selected score-child data/MC responses are nonuniform. This supports a
possible real-data modelling or numerical-conditioning issue but does not
identify the original terminal failure stage. The minimum additional test
is one unchanged, isolated score-enabled data execution with complete
launcher/TREx stdout/stderr and minimiser/HESSE logging.

## Direct GN2v01 Zll four-way evidence

The four alternative-MC models are direct base, fixed-WP65-only,
CvsLight-only and optimal. Floating-light bias RMS values over 16 points are
0.3556, 0.1819, 0.2653 and 0.0671 respectively. The fixed-WP65-only result
has invalidNLL=12 and is not a clean validity reference.

At direct 70–65, 20–50 the point values are 1.4791, 1.0694, 1.4756 and
1.0612 against truth 0.9479. At direct 90–85, 20–50 they are 0.9100,
0.9091, 0.9113 and 0.9109 against truth 0.9052. Thus the component effects
are WP/pT dependent; the aggregate optimal improvement is not a proof that
CvsLight alone is responsible.

Direct data light values shift less at the selected points:
70–65, 20–50 is 2.7202 +/- 0.1174 to 2.6316 +/- 0.1179, while 90–85,
20–50 is 1.4517 +/- 0.0059 to 1.4672 +/- 0.0052. The direct 65–0 optimal
point is fixed to one and is not an independent measurement. The associated
20–50 effective b/c/light NFs change from (0.8571,1.0796,1.2402) to
(0.8735,0.9987,1.2478).

## GN2Flip truth and data evidence

Pass 3 independently recalculates/records 144 native-grid truth points for
direct GN2v01 and GN2Flip using the maintained physical tagger populations
and aggregate Zll source scope. Flip charm is fixed to one in the fit and
is excluded from independent closure. Its alternative-MC floating-light
bias RMS is 0.0789 in the base and 0.0602 in the optimal model.

Flip data does not use b/c CDI as the fit policy: b and light float, charm is
fixed to one. The nominal GN2 CDI line is only a plotting reference and is
not Flip truth. At 90–85, 20–50 the direct/Flip data light SFs are
1.4517/1.3647 in the base and 1.4672/1.3728 in the optimal model.

The selected nominal fractions differ strongly even for the same printed
90–85 label: direct base (b,c,l)=(0.127,0.394,0.479), Flip base
(0.387,0.169,0.444). The optimal CvsLight-low children are direct
(0.125,0.296,0.579) and Flip (0.319,0.123,0.558). No transferable
direct/Flip data SF relation is established.

## Mapped nominal and CDI policies

The Zll data overlay leaves Zll_data_run3.root as the collision observation
and maps the canonical Sherpa nominal link to
Zll_Z_jets_SherpaShape_MadGraphYield_run3.root. Representative mapped
primary yields equal the MadGraph target to machine-level numerical
precision. Mapped shapes and flavour compositions are not the original
Sherpa ones. Representative mapped child Sumw2 residuals reach about
2.1e-3 for CvsLight and 1.5e-2 for raw65 in low-statistic cells; no
full-source covariance claim is made.

Direct data CDI b/c uses first_overlap; ttbar CDI light uses ordered.
The direct and Flip physical taggers do not share truth references. The
Pass 3 CSV records every native pT/WP assignment and the generated
parameter policy.

## Local data-description evidence

The selected direct optimal 90–85/CvsLight-low, 20–50 fit-ready region has
data total 144,367 and a NormFactor-scaled nominal-template total 144,437.
Its three observable bins are data (122,278, 22,019, 70) versus scaled
(122,749.8, 21,626.4, 61.1). The selected Flip optimal region has data
143,422 versus scaled 143,684. These are local aggregate/shape checks from
audit/pass5/targeted_diagnostics.csv, not full post-fit predictions or global
goodness-of-fit measures; workspace nuisance shifts were not reconstructed.

## SUPPORTED INTERPRETATION

The direct data model changes can be partly absorbed by flavour NFs and the
fixed b/c assumptions, but the existing fits do not isolate a unique causal
decomposition.

## UNRESOLVED questions

1. The direct data campaign lacks isolated data variants for WP65-only and
   CvsLight-only changes. This limits a causal explanation of the smaller
   data shift relative to alternative-MC closure.
2. The current fit-ready products do not define a common data-applicable
   physical coordinate for direct and Flip. A matched-population study would
   be needed before interpreting their SF difference as transfer or
   process dependence.
3. The exact original ttbar optimal data failure stage is missing. No
   further score-enabled fit was run in this audit.
4. The local NormFactor-scaled template checks do not replace a complete
   common-observable goodness-of-fit assessment. Raw NLL values from differently subdivided
   models should not be compared directly.

The strong-model session should use the tables and source paths above to
separate physical conclusions from policy assumptions and to decide whether
the remaining isolated data/ttbar diagnostics are worth authorising.
