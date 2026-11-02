# Presentation-campaign fit validity

This is a Pass 1 numerical-output audit.  It does not interpret the fitted
SFs or investigate the W-probe score histograms.  The full per-fit paths and
policies are in `audit/pass1/fit_inventory.csv`.

## Summary

There are 22 campaign settings and 22 generated TREx configurations.
Twenty-one jobs have an authoritative final `RooFitResult` in the expected
`Fits/<job>.root` file.  Twenty of those pass the basic numerical checks below
without an invalid-NLL flag.  One Zll alternative-MC result has a non-zero
invalid-NLL count and is retained only as a flagged result.  The original
ttbar optimal data job has no authoritative final result.

| classification | count | jobs |
|---|---:|---|
| numerically valid at the primary-result level | 20 | all jobs except the two rows below |
| valid result with invalid-NLL flag | 1 | `p20_zll_direct_fixed1_only_alt_mc` |
| incomplete; no primary final result | 1 | `p20_ttbar_optimal_data` |

The numerical classification is deliberately narrower than “the fit is a
good physics model”.  A status-zero result can still have physical
parameters at a bound, model mismodelling, or conditional uncertainties due
to fixed inputs.

## Primary-result checks

The result object was read from the `RooEvaluatorWrapper` key in each final
fit ROOT file.  The table reports the stored minimiser status, covariance
quality, EDM, invalid-NLL count, and the final floating/constant parameter
counts.  `status=0` and `covQual=3` are the expected successful numerical
values here.

### Alternative-MC ttbar

| fit | status | covQual | EDM | invalid NLL | float/constant | flags |
|---|---:|---:|---:|---:|---:|---|
| `p20_ttbar_base_alt_mc` | 0 | 3 | 2.4916351e-05 | 0 | 597/882 | none |
| `p20_ttbar_bnf_merge_alt_mc` | 0 | 3 | 3.9305941e-05 | 0 | 595/882 | none |
| `p20_ttbar_factorised_w_alt_mc` | 0 | 3 | 4.5770570e-05 | 0 | 600/882 | `SFc_pcbt65_140_400` at lower bound 0.1 |
| `p20_ttbar_factorised_wscore_alt_mc` | 0 | 3 | 6.2726189e-05 | 0 | 747/1095 | same `SFc` lower bound; one MC-stat gamma lower bound |
| `p20_ttbar_optimal_alt_mc` | 0 | 3 | 3.5750161e-05 | 0 | 806/1154 | two MC-stat gamma lower bounds |
| `p20_ttbar_raw_gn2_alt_mc` | 0 | 3 | 4.2091785e-05 | 0 | 655/944 | none |
| `p20_ttbar_wanti90_alt_mc` | 0 | 3 | 5.6434745e-05 | 0 | 600/879 | one MC-stat gamma lower bound |

The lower-bound `SFc_pcbt65_140_400` is a physical-SF boundary flag and
requires care in any closure interpretation.  The other listed boundaries
are MC-statistical nuisance coordinates.  They do not by themselves make the
fit invalid, but they are relevant to uncertainty and identifiability.

### Alternative-MC Zll

| fit | status | covQual | EDM | invalid NLL | float/constant | flags |
|---|---:|---:|---:|---:|---:|---|
| `p20_zll_direct_base_alt_mc` | 0 | 3 | 4.1436269e-06 | 0 | 36/177 | none |
| `p20_zll_direct_cvslight_only_alt_mc` | 0 | 3 | 4.1491833e-06 | 0 | 102/303 | none |
| `p20_zll_direct_fixed1_only_alt_mc` | 0 | 3 | 3.0553536e-06 | **12** | 36/181 | invalid-NLL flag; do not use as an unqualified valid closure result |
| `p20_zll_direct_optimal_alt_mc` | 0 | 3 | 5.6516621e-06 | 0 | 102/307 | none |
| `p20_zll_flip_base_alt_mc` | 0 | 3 | 1.7673514e-05 | 0 | 63/154 | none |
| `p20_zll_flip_cvslight_only_alt_mc` | 0 | 3 | 8.0438706e-06 | 0 | 107/254 | none |
| `p20_zll_flip_optimal_alt_mc` | 0 | 3 | 1.5180486e-05 | 0 | 131/278 | none |
| `p20_zll_flip_raw65_only_alt_mc` | 0 | 3 | 5.1335159e-05 | 0 | 87/178 | none |

The direct fixed-one-only result has a successful minimiser status and
covariance quality but 12 invalid-NLL evaluations.  It is therefore retained
for provenance, not treated as a clean numerical reference.  No final
parameter in the primary result was non-finite and no zero/invalid
uncertainty was found in the basic scan.

### Data

| fit | status | covQual | EDM | invalid NLL | float/constant | flags |
|---|---:|---:|---:|---:|---:|---|
| `p20_ttbar_base_data` | 0 | 3 | 1.6314892e-05 | 0 | 597/882 | one MC-stat gamma lower bound |
| `p20_ttbar_optimal_data` | **missing** | — | — | — | — | no final primary result |
| `p20_ttbar_optimal_data_nod` | 0 | 3 | 3.1610009e-08 | 0 | 659/941 | two MC-stat gamma lower bounds |
| `p20_zll_direct_base_data` | 0 | 3 | 2.3037938e-06 | 0 | 37/176 | none |
| `p20_zll_direct_optimal_data` | 0 | 3 | 1.7545161e-07 | 0 | 103/306 | one MC-stat gamma upper bound |
| `p20_zll_flip_base_data` | 0 | 3 | 3.7387991e-05 | 0 | 63/154 | none |
| `p20_zll_flip_optimal_data` | 0 | 3 | 9.2887304e-06 | 0 | 132/277 | none |

The optimal data fit with the suffix `_nod` is genuinely present and
numerically converged.  Its authoritative result is the job-specific file
under
`fits/data/ttbar/optimal/SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_optimal_data_nod/Fits/`.
The shared `output_root` must not be used to identify it without the job name.

## Original ttbar optimal data failure

The original job has generated configuration, `Histograms`, `Binnings`, and
RooStats/model material, and its job directory contains partial plotting and
error-decomposition artefacts.  It does **not** have any of the three
authoritative final products:

- `Fits/SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_optimal_data.root`;
- `Fits/SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_optimal_data.txt`;
- `CorrelationMatrix.yaml`.

The available diagnostic log is
`logs/ttbar_data_optimal_failure_diagnostic.txt`.  It inventories the
generated model and partial outputs but does not contain a reliable final
Minuit status, HESSE/covariance result, EDM, or launcher error.  The
error-decomposition files in that log are not fit-completion evidence; many
are short zero-valued placeholders.  No active process was present during
the audit.

Therefore the bounded conclusion is: model/workspace preparation reached a
substantial stage, but the exact failure point between that stage and an
authoritative final RooFitResult is not recoverable from the retained files.
It is not possible in Pass 1 to distinguish a minimisation failure from a
later result/plotting workflow failure.  The original fit is classified as
incomplete, not as a valid or invalid numerical fit.

## What was and was not checked

- All 22 generated configs were found and passed the existing structural
  configuration audit.  Exact referenced ROOT files/histograms were checked
  for presence, class/dimension compatibility and finite metadata; this was
  not a numerical parent/child closure audit.
- Final result ROOT files, final text files and correlation matrices were
  checked by exact job name.  The final result object was the
  `RooEvaluatorWrapper`/`RooFitResult` object described above.
- A separate HESSE status field was not available in a uniform retained
  primary-result record; the covariance quality is reported instead.
- No fit was rerun, and no large histogram/workspace ROOT file was opened for
  the W-probe physics diagnosis.
