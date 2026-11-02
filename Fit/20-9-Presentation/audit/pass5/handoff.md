# Pass 5 handoff

## Scope completed

Three bounded anomalies were investigated using existing fit outputs and a
small set of fit-ready Zll XML/ROOT inputs:

1. direct-Zll alternative-MC closure versus collision-data response;
2. direct GN2v01 versus GN2Flip data light-SF differences;
3. the unresolved score-enabled ttbar optimal data result.

No fit, settings change, configuration generation or Postprocess production
was run.

## CONFIRMED evidence

- The direct alternative-MC closure improvement is heterogeneous. In the
  selected direct 70–65, 20–50 light point, the WP65 policy accounts for
  most of the movement (base 1.4791, CvsLight-only 1.4756, fixed-WP65-only
  1.0694, optimal 1.0612, truth 0.9479). In the selected 90–85, 20–50
  point all four values are about 0.91. The full point-level table is
  audit/pass4/physical_sf_results.csv.
- Direct data values change less in these selected coordinates, while the
  direct 20–50 charm NF changes from 1.0796 to 0.9987 and the light NF
  remains 1.2402 to 1.2478. This is consistent with model changes being
  absorbed partly by flavour normalisations, but does not prove a unique
  cause.
- In representative fit-ready Zll regions, the integrated NormFactor-scaled
  nominal-template totals agree with data at the 0.05–0.18% level. These are
  not full post-fit predictions because workspace nuisance shifts were not
  reconstructed. Three-bin shape residuals remain, so this is not a global
  goodness-of-fit claim.
- Direct and Flip use different physical populations. In the representative
  90–85 parent, direct base nominal fractions are (b,c,l)=(0.127,0.394,
  0.479), while Flip is (0.387,0.169,0.444). In the optimal CvsLight-low
  child they are direct (0.125,0.296,0.579) and Flip (0.319,0.123,0.558).
  Their independently defined truth SFs, fixed/floating flavour policies
  and effective NFs must therefore remain separate.
- The original ttbar score-enabled data failure remains stage-unresolved.
  The score-disabled result is valid; the score-enabled alternative-MC
  result and all checked score partitions are valid. No evidence justifies
  changing the score threshold or permanently removing the score.

## Output navigation

- anomaly report: audit/pass5/anomaly_investigations.md
- newly extracted selected-region evidence:
  audit/pass5/targeted_diagnostics.csv
- Pass 3 model/input definitions:
  audit/pass3/zll_model_and_inputs.md
- Pass 3 truth references:
  audit/pass3/zll_truth_references.csv
- Pass 4 point table:
  audit/pass4/physical_sf_results.csv
- Pass 4 effective normalisations:
  audit/pass4/effective_nf_results.csv
- Pass 4 correlations:
  audit/pass4/parameter_correlations.csv
- Pass 4 numerical summary:
  audit/pass4/model_change_comparisons.md
- Pass 2 ttbar failure evidence:
  audit/pass2/ttbar_failure.md and audit/pass2/optimal_vs_nod.md

## SUPPORTED INTERPRETATION

The smaller direct-data baseline-to-optimal light-SF movement is consistent
with flavour normalisations and fixed b/c assumptions absorbing part of the
model change. The selected local template checks are compatible with this
interpretation, but do not establish a unique causal decomposition.

## UNRESOLVED questions for the strong-model session

1. The direct data campaign lacks isolated data fits for WP65-only and
   CvsLight-only changes. The existing alternative-MC four-way result does
   not determine how the same components should be interpreted in data.
2. Direct and Flip have no common data-applicable physical efficiency
   coordinate in the current fit-ready products. A numerical equality of
   their light SFs is not a required or established physics relation.
3. The original ttbar score-enabled data failure needs one isolated,
   unchanged, fully logged execution to identify the terminal stage. It
   should be separately authorised; it was not started here.
4. The selected three-bin checks establish local yield and shape behaviour
   only. A global data-description assessment would require an existing
   post-fit yield/residual summary or a separately authorised compact
   extraction, not a raw NLL comparison across different region models.
