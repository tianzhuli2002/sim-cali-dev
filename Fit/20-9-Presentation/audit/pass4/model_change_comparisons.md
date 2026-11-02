# Pass 4 — model-change comparisons

This is a numerical evidence summary, not a final model ranking. The
underlying point-by-point values are in `physical_sf_results.csv` and the
normalisation rows are in `effective_nf_results.csv`; correlations are in
`parameter_correlations.csv`. Existing fit-comparison tables used for the
extraction are under `Fit/20-9-Presentation/plots/` and the corresponding
fit-name directories under `fits/`.

## Validity and comparison convention

The comparison contains the 20 fits with a final RooFitResult classified as
`numerically_valid`, plus the direct fixed-WP65 alternative-MC fit, which
is retained with Pass 1's classification `valid_with_invalid_nll_flag`
(`invalidNLL=12`). The original `p20_ttbar_optimal_data` has no final
result and is not represented as a fitted point. `p20_ttbar_optimal_data_nod`
is valid (`status=0`, `covQual=3`, `EDM=3.1610e-08`,
`invalidNLL=0`).

The closure summaries below are unweighted RMS values of fit-minus-truth
over the stated independently floating physical SF points; they are not
pulls and do not include truth-fit covariance. Fixed and tied SFs are
excluded. The 100–90 rows are retained separately as derived AntiSF checks
and are not counted as independent floating measurements.

## ttbar alternative-MC ladder

| fit | SFb bias RMS (20 points) | SFc bias RMS (20 points) | max |bias| SFb | max |bias| SFc |
|---|---:|---:|---:|---:|
| `p20_ttbar_base_alt_mc` | 0.0200 | 0.3365 | 0.0509 | 1.0000 |
| `p20_ttbar_wanti90_alt_mc` | 0.0168 | 0.3166 | 0.0367 | 1.0510 |
| `p20_ttbar_bnf_merge_alt_mc` | 0.0156 | 0.3114 | 0.0575 | 1.0071 |
| `p20_ttbar_raw_gn2_alt_mc` | 0.0198 | 0.0608 | 0.0499 | 0.1422 |
| `p20_ttbar_factorised_w_alt_mc` | 0.0237 | 0.1693 | 0.0535 | 0.6803 |
| `p20_ttbar_factorised_wscore_alt_mc` | 0.0224 | 0.1696 | 0.0456 | 0.6803 |
| `p20_ttbar_optimal_alt_mc` | 0.0144 | 0.0501 | 0.0558 | 0.1437 |

The ladder is cumulative: only
`factorised_w -> factorised_wscore` is a controlled score comparison.
In that pair, SFc RMS is 0.1693 versus 0.1696, while the mean fitted SFc
error falls from 0.2303 to 0.2135. The three fitted `Ratio_W_1c` values
change from (0.8909, 0.9324, 0.9104) to (0.9227, 0.9235, 0.8684) for the
20–40, 40–140 and 140–400 charm-normalisation bins; their truth references
are (0.9126, 0.9658, 0.9320). Thus the score changes the one-charm
composition fit, but this comparison does not show a material aggregate
SFc-closure improvement by itself.

The large SFc closure change occurs earlier in the ladder: the raw-GN2
candidate reduces the SFc bias RMS from 0.3365 to 0.0608, and the final
optimal model is 0.0501. This is not evidence that the charm score alone
caused the final improvement.

The targeted correlations show the corresponding identifiability structure.
For example, in the base alternative-MC model
`Norm_bLep_b_20_40`–`SFb_pcbt65_20_40` is -0.974 and
`Norm_W_bl_140_400_60_140`–`SFc_pcbt65_140_400` is -0.926. In the
optimal model the strongest reported W-composition relation is
`Norm_W_recoPair_lead20_40_sub20_40`–`Ratio_W_1c_c20_40` at -0.803,
while `Ratio_W_1c_c20_40`–`SFc_pcbt90_20_40` is -0.689. These are fit
correlations, not independent evidence of a physical bias.

## ttbar data points available for comparison

The baseline data model is not a matched no-score version of the optimal
model: it has `base` rather than WAnti90, independently split b-NF pT
bins, the `shared_ll_lc_cl` W model and no raw-GN2 split. Therefore
baseline data versus `optimal_data_nod` is a broad ladder comparison, not
an attribution to removal of `wprobe_charm`.

The valid score-disabled optimal data fit gives, for example:

| parameter | baseline data | optimal_nod data |
|---|---:|---:|
| `SFb_pcbt65_20_40` | 1.1490 +/- 0.0272 | 0.9734 +/- 0.0060 |
| `SFb_pcbt65_60_140` | 0.9677 +/- 0.0052 | 0.9627 +/- 0.0039 |
| `SFc_pcbt65_20_40` | 2.1172 +/- 0.6004 | 1.4144 +/- 0.1316 |
| `SFc_pcbt65_60_140` | 1.2394 +/- 0.5506 | 1.5378 +/- 0.1124 |
| `SFc_pcbt90_20_40` | 0.8440 +/- 0.0137 | 0.8634 +/- 0.0215 |

The optimal_nod effective factors include
`Ratio_W_1c_c20_40=0.9493 +/- 0.0313`,
`Ratio_W_1c_c40_140=0.9827 +/- 0.0108` and
`Ratio_W_1c_c140_400=1.0050 +/- 0.0337`. These have no one-to-one
baseline counterpart because the baseline uses the different shared W
parameterisation. The original score-enabled data fit remains incomplete;
there is no valid final data value with which to compare the score-enabled
optimal model.

## Direct GN2v01 Zll alternative-MC two-factor study

The four floating-light-point summaries are:

| fit | WP65 policy | CvsLight | light bias RMS (16 points) | max |bias| |
|---|---|---|---:|---:|
| `p20_zll_direct_base_alt_mc` | tied to WP70 | off | 0.3556 | 0.8451 |
| `p20_zll_direct_fixed1_only_alt_mc` | fixed to 1 | off | 0.1819 | 0.3837 |
| `p20_zll_direct_cvslight_only_alt_mc` | tied to WP70 | on | 0.2653 | 0.6797 |
| `p20_zll_direct_optimal_alt_mc` | fixed to 1 | on | 0.0671 | 0.2067 |

The fixed1-only result carries Pass 1's invalid-NLL flag, so its numerical
improvement is evidence about the fitted point but not a clean numerical
validity reference. The combined optimal model has substantially smaller
light bias than either isolated change in this alternative-MC sample. The
point table must be used to separate WP65 and CvsLight effects; an aggregate
RMS does not establish additivity or causality.

The direct data light points are all floating for 70–65 through 90–85. The
largest baseline-to-optimal shift is 0.164 in the 90–85, 150–300 cell
(1.3930 +/- 0.0179 to 1.4225 +/- 0.0140); the 70–65 shifts range from
-0.161 to -0.012 over the four pT bins. The 65–0 row is tied in the
baseline and fixed to one in the optimal model, so it is not a second
independent data measurement.

Direct Zll normalisation rows show a simultaneous model change. For example,
the light NF changes from (0.8567, 0.9929, 1.0441, 1.1001) in the base
alternative-MC fit to (0.8557, 0.9845, 1.0342, 1.0853) in the optimal fit,
while the charm NF changes from (0.9476, 0.9592, 0.9671, 0.9565) to
(0.9556, 1.0369, 1.0637, 1.1162) across the four native pT bins. The
largest base-model charm/light NF correlations are about -0.65 to -0.70;
in the optimal model they fall to about -0.36 to -0.51 for the reported
threshold set. These are conditional model correlations, not a proof that
the optimal data SF is unbiased.

## GN2Flip Zll ladder

The independently floating b and light physical SF bias RMS values are:

| fit | b RMS (20 points) | light RMS (20 points) |
|---|---:|---:|
| `p20_zll_flip_base_alt_mc` | 0.0570 | 0.0789 |
| `p20_zll_flip_cvslight_only_alt_mc` | 0.0725 | 0.0700 |
| `p20_zll_flip_raw65_only_alt_mc` | 0.0580 | 0.0777 |
| `p20_zll_flip_optimal_alt_mc` | 0.0731 | 0.0602 |

Charm is fixed to one in these configurations and is not an independently
measured closure point. The corresponding Flip light-NF truth differences
in the base and optimal fits are small compared with the direct-Zll charm-NF
shifts, but the physical light-SF references are the independent Flip
references recorded in Pass 3 rather than the nominal-GN2 CDI line.

## Reference and uncertainty limitations

All truth rows use the maintained aggregate Zll or ttbar reference scope
recorded in Pass 3 and the existing truth-reference utilities. A data row
has no truth closure. `naive_combined_pull` in `closure_metrics.csv` is
only a diagnostic ratio of the fit-minus-reference difference to the
quadrature of the two saved errors; fit/reference covariance is unavailable
and no formal significance is claimed. CDI-fixed b/c entries and tied or
fixed WP65 entries are present in the physical table for provenance but are
excluded from independent closure summaries.

## Status of the evidence

**CONFIRMED:** The numerical values and RMS summaries above are reproduced
from the inventoried final results and the maintained truth/NF extraction;
fixed, tied and incomplete fit identities are labelled rather than silently
treated as measurements.

**SUPPORTED INTERPRETATION:** The controlled W-score comparison changes
composition-NF values and their errors but does not materially change the
aggregate SFc closure RMS, while the raw-GN2 and other optimal-ladder changes
carry larger cumulative effects.

**UNRESOLVED:** No saved fit/reference covariance supports formal closure
significances, and the missing score-enabled ttbar collision-data result
prevents a direct data score comparison.
