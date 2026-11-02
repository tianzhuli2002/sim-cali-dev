# Pass 1 handoff

## Confirmed

1. The live campaign contains 22 settings files: 15 alternative-MC
   configurations and 7 data configurations.  All 22 have a generated TREx
   config.  The complete path and model inventory is in
   `audit/pass1/fit_inventory.csv`.

2. Twenty-one jobs have an authoritative final RooFitResult.  Twenty are
   numerically clean at the primary-result level (`status=0`, `covQual=3`,
   zero invalid-NLL count and finite final parameters).  The direct Zll
   `fixed1_only` alternative-MC result has `status=0` and `covQual=3` but 12
   invalid-NLL evaluations and must remain flagged.  The original ttbar
   optimal data job has no final ROOT result, final text result, or
   correlation matrix.

3. `p20_ttbar_optimal_data_nod` is a real, job-specific completed result, not
   an inference from a plot or from the shared output directory.  Its stored
   result has `status=0`, `covQual=3`, `EDM=3.1610009e-08`, zero invalid-NLL
   evaluations, 659 floating and 941 constant parameters.  Its final text,
   correlation matrix and fit plots are also present.

4. The settings-level difference between original optimal and `optimal_nod`
   is the fit name plus disabling `[region_split.wprobe_charm]`.  The
   generated configs confirm that the exact1c child regions and samples are
   removed and the corresponding unsplit ordered-parent observations are
   restored.  The physical parameter names remain the same, while 36
   NormFactor attachment lists change to follow the replacement templates.

5. The baseline-to-optimal comparison is not isolated: it also changes
   WAnti90, the bLep bottom-NF pT grid, the factorised W normalisation,
   raw-GN2 W-probe regions and the W-charm score.  Baseline versus
   `optimal_nod` therefore cannot identify the W-charm-score effect by itself.

6. The current settings use the expected campaign-level source families and
   pT/SF policy distinctions.  The generated reference check found the exact
   configured ROOT files and histogram references with compatible classes,
   dimensions and finite metadata for all 22 configs.  This does not replace
   a numerical W-score parent/child closure check.

## Unresolved

- The original optimal data failure mechanism is not recoverable from the
  retained `logs/ttbar_data_optimal_failure_diagnostic.txt`.  The file proves
  that model/workspace preparation and partial output production occurred,
  but contains no authoritative minimiser/HESSE status, EDM or launcher error.
  The minimum missing evidence is the original command's complete terminal
  log or a preserved TREx failure log with the final stage and error.  Do not
  label the failure as a W-charm-score defect from the current evidence.

- The Pass 1 scope did not inspect W-probe histogram contents, score-child
  data/MC residuals, invalid-bin populations or likelihood directions.  The
  next focused task should compare the original optimal score children with
  the unsplit `optimal_nod` parent using common prefit observables and the
  exact generated sample attachments.  It should first use the existing
  `optimal_nod` result and not rerun it.

- The direct-Zll fixed-one-only alternative-MC result has invalid-NLL
  evaluations.  Any later closure ladder must either diagnose those
  evaluations or exclude that result from clean numerical summaries.

- Several converged fits have nuisance or physical parameters at a bound,
  especially the factorised-W/optimal ttbar alternative-MC fits.  Pass 2
  should identify whether those bounds affect the specific SFs being
  interpreted before using their uncertainties as unconstrained Gaussian
  errors.

- Per-fit code revision provenance is incomplete.  The recorded campaign
  anchor is branch `refactor/p2-full-architecture`, HEAD
  `964c7c97f2d95097aa9d46e79eb80d1c04658df9`, with a deliberately dirty
  worktree.  The pre-existing `audit_manifest.json` records the campaign
  context but does not independently prove the code revision used for every
  fit.  Comparisons relying on exact code identity should treat this as a
  caveat.

## Smallest Pass 2 sequence

1. Use `fit_inventory.csv` to resolve every result by exact fit name and
   start with the valid baseline, optimal_nod and alternative-MC ladder.
2. Inspect the original optimal generated config and any retained launcher
   or TREx log for the first missing stage; do not infer it from partial
   error-decomposition files.
3. Compare the W-charm parent/child histograms and generated attachments in
   original optimal against the unsplit parent in `optimal_nod`, including
   data and nominal/alternative MC, before considering any new fit.
4. Treat the original optimal result as unavailable unless a real final
   RooFitResult is recovered.  Do not overwrite the shared optimal output
   root or rerun a completed job.

## Provenance and worktree note

This Pass 1 wrote only the four files in `audit/pass1/`.  No settings,
source code, generated TREx config, ROOT input, fit result, log or existing
plot was modified.  The two trailing-whitespace warnings reported by
`git diff --check` are pre-existing in:

- `Fit/settings_ttbar_sl_alt_WAnti90_NFb2bin_charm_factorised_exact1cll.ini:60`
- `Fit/settings_ttbar_sl_alt_charm_factorised.ini:41`

They were not changed as part of this audit.
