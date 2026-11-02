# Pass 2 handoff

## Established findings

1. The score-enabled collision-data optimal job did not publish a final
   RooFitResult.  Its partial tree proves that configuration and workspace
   construction occurred, but the available diagnostic log does not contain
   the terminal minimiser/HESSE error.  The exact failure stage is unresolved.

2. optimal_nod is a valid final fit:
   status 0, covariance quality 3, EDM 3.1610009065e-08 and invalid-NLL
   count 0.  All inspected physical parameters are finite and no physical
   SF/NF is at a bound.  Two MC-stat gamma nuisances are at their lower
   boundary, as expected for sparse templates.

3. The only intended optimal-versus-nod settings change is disabling
   region_split.wprobe_charm.  The generated configurations confirm that
   this replaces 90 score-child regions by 30 unsplit ordered-parent regions.
   The 187 NormFactor declarations remain present in both models; only the
   expected child/parent sample attachments change.

4. The score partition is structurally exhaustive for the checked inputs:
   all 30 parent cells close to low + high + invalid in Sumw and Sumw2.
   Every checked invalid child is empty.  This is a source-model warning but
   not evidence of an overlap or missing-bin implementation error.

5. The score children show collision-data response differences that are
   potentially relevant to the failure.  For example, the 60-140 diagonal
   cells have data/MC ratios 0.958/0.830 for 100x90 low/high and
   1.040/0.780 for 90x100 low/high.  The 100x100 children instead share a
   similarly low parent response.  The selected table is in
   wprobe_score_regions.csv.

6. The alternative-MC score-enabled optimal fit is valid
   (status 0, covQual 3, EDM 3.5750e-05, invalid-NLL 0).  Therefore the
   score construction is not shown to fail universally.  This does not
   rule out a collision-data modelling or conditioning problem.

## Supporting paths

- settings and generated-config inventory:
  audit/pass1/fit_inventory.csv
- previous campaign validity:
  audit/pass1/fit_validity.md
- exact settings/config comparison:
  audit/pass1/ttbar_data_config_diff.md and optimal_vs_nod.md
- partial score-enabled data job:
  Fit/20-9-Presentation/fits/data/ttbar/optimal/SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_optimal_data/
- valid score-disabled result:
  Fit/20-9-Presentation/fits/data/ttbar/optimal/SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_optimal_data_nod/Fits/
- score input ROOT directory:
  /data/leet/FFTutorial/sim_cali_postprocess_5_9/splitByPt
- score-region diagnostic source:
  Fit/20-9-Presentation/audit/pass2/wprobe_score_regions.csv

## Unresolved questions

- Whether the original score-enabled data job stopped in minimisation, HESSE,
  error decomposition or a later plotting/workflow stage.
- Whether the empty invalid child observations are merely harmless zero
  templates or trigger a failure in a particular TREx data-fit stage.
- Whether the low/high child data/MC differences are sufficiently large, after
  the full SV-mass fit and correlations, to make the score-enabled model
  numerically or physically inadequate.
- The missing score-enabled collision-data RooFitResult prevents a direct
  comparison of its SFb, SFc and W-NF estimates with optimal_nod.

## Minimum next diagnostic

Do not change the score threshold, remove the score permanently, tighten NF
constraints or rerun a model grid.  First recover the original launcher/TREx
stdout and stderr if available.  If it is not available, the smallest
discriminating execution is one unchanged score-enabled data fit in a new
isolated output location with complete terminal logging and preservation of
the first minimiser/HESSE failure.  The existing generated config and ROOT
inputs should be reused; no Postprocess regeneration is needed.

Until that evidence exists, optimal_nod can be used as a valid diagnostic
model, but it must not be presented as proof that wprobe_charm is
incorrect or should be removed from the calibration model.

