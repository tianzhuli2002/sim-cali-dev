# Pass 4 handoff

## Evidence produced

The machine-readable Pass 4 tables are:

- `audit/pass4/physical_sf_results.csv`: 1,296 unique
  fit/physical-flavour/WP/pT rows from 21 fit identities. It includes
  fitted, fixed, tied and derived rows for provenance, plus
  `fit_status`, `covariance_quality`, `edm` and `invalid_nll`.
- `audit/pass4/effective_nf_results.csv`: 618 primitive and reconstructed
  physical-NF rows from the maintained `normfactor_truth` implementation.
  Alternative-MC rows carry the configured truth reference; collision-data
  rows intentionally have blank truth fields.
- `audit/pass4/closure_metrics.csv`: 848 floating-point closure rows and
  derived 100–90 AntiSF checks. Fixed and tied points are not counted as
  independent closure measurements. Its `naive_combined_pull` is explicitly
  not a covariance-corrected significance.
- `audit/pass4/parameter_correlations.csv`: 1,681 targeted correlations
  above the stated threshold from the authoritative correlation matrices.
- `audit/pass4/model_change_comparisons.md`: compact numerical summaries
  for the ttbar ladder, direct-Zll WP65/CvsLight study, GN2Flip ladder and
  the valid ttbar data points.

All four CSVs have unique data rows, no embedded header rows and no
non-finite numeric tokens. The relevant extraction source paths are retained
in the rows.

## CONFIRMED numerical findings

**CONFIRMED:** The valid ttbar alternative-MC ladder has 20 independently
floating b and c SF points per fit. The unweighted SFc bias RMS changes from
0.3365 in `p20_ttbar_base_alt_mc` to 0.0608 in
`p20_ttbar_raw_gn2_alt_mc`, 0.1693 in
`p20_ttbar_factorised_w_alt_mc`, 0.1696 in the controlled
`factorised_wscore` comparison, and 0.0501 in the final optimal fit.
Only the factorised-W to factorised-W-score pair isolates the score; the
full ladder does not.

**CONFIRMED:** The direct-Zll alternative-MC floating-light bias RMS values
for base, fixed-WP65-only, CvsLight-only and optimal are respectively
0.3556, 0.1819, 0.2653 and 0.0671. The fixed-WP65-only fit carries
Pass 1's `invalidNLL=12` flag. These are fit-minus-reference summaries,
not formal pulls.

**CONFIRMED:** The direct data baseline and optimal light SFs differ at
most by 0.164 among independently floating 70–65 through 90–85 points.
The direct 65–0 entry changes from a tie to WP70 to a fixed-one assumption
and is not an independent data measurement.

**CONFIRMED:** GN2Flip b and light SFs use independent GN2Flip truth
references. Its charm SF is fixed to one and is not a closure point. The
Flip alternative-MC floating-light bias RMS is 0.0789 in the base and
0.0602 in the optimal model.

**CONFIRMED:** The original score-enabled ttbar optimal data fit remains
incomplete. No final data parameter vector or correlation matrix is
available. The score-disabled `p20_ttbar_optimal_data_nod` result is
numerically valid and its parameters are included as data points, not as a
truth closure.

## SUPPORTED INTERPRETATION

The ladder shows where the numerical closure and correlation patterns change,
but the cumulative settings do not identify a unique causal mechanism for
the optimal result. The score-only alternative-MC comparison is the relevant
controlled test and should be kept separate from the full ladder.

## Interpretation restrictions for Pass 5

1. Baseline ttbar data and `optimal_data_nod` are not a matched
   score-only comparison. Baseline also differs in WAnti selection, b-NF
   pT binning, W normalisation model and raw-GN2 regions.
2. The direct-Zll optimal closure improvement cannot be assigned uniquely to
   WP65 fixing or CvsLight from the aggregate RMS; the four-way point table
   and correlations are required.
3. Data SF values have no alternative-MC truth closure. Direct CDI-fixed
   b/c and Flip fixed-charm assumptions make their light-SF errors
   conditional on those inputs.
4. No formal closure significance is available because fit/reference
   covariance is not saved.
5. Raw NLL values across differently subdivided models are not used as a
   goodness-of-fit ranking.

## UNRESOLVED and suggested bounded Pass 5 targets

The remaining evidence questions are:

- use the four-way direct-Zll table and selected normalisation/correlation
  rows to separate the WP65 and CvsLight effects on alternative-MC closure
  from the smaller data shift;
- compare representative direct and Flip data light points with their
  distinct physical truth populations and NF policies, without using the
  nominal-GN2 CDI line as Flip truth;
- use only existing post-fit yield or residual products to assess whether
  a selected data region is described, and retain the Pass 2 conclusion
  that the exact score-enabled ttbar failure stage is unresolved.

The smallest missing ttbar diagnostic remains one isolated, unchanged
score-enabled data execution with complete launcher and TREx stdout/stderr
logging. It should not be started automatically in Pass 5.
