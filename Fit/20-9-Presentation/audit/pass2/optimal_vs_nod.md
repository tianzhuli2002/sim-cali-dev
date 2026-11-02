# Score-enabled optimal versus optimal_nod

## Exact configuration difference

The settings compared are:

- Fit/20-9-Presentation/settings/data/ttbar_optimal.ini
- Fit/20-9-Presentation/settings/data/ttbar_optimal_nod.ini

Both use output_root
Fit/20-9-Presentation/fits/data/ttbar/optimal, so the complete fit name
must be used to identify products.  Their generated configs are:

- .../configs/config_SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_optimal_data.config
- .../configs/config_SIM_CAL_GN2v01_PCBT_HyPER_p20_ttbar_optimal_data_nod.config

The only settings-level model change is:

    [region_split.wprobe_charm]
    enabled = true  ->  false

The score-enabled block is exact1c_vs_ll, parents 100x90, 90x100 and 100x100,
binary edge 0.625 with invalid separate.  All of the following are unchanged:
WAnti90, merged b-NF pT bins [20,140,400], raw-GN2 parents 65x100 and
100x65 at threshold 6, factorised_one_charm W normalisation and its pT
bins, physical SF policies, CDI mapping, input HistoPath and the common
physical pT grid.

The generated-config comparison gives:

| item | score-enabled optimal | optimal_nod |
|---|---:|---:|
| Region blocks | 476 | 416 |
| Sample blocks | 4544 | 3944 |
| NormFactor names | 187 | 187 |
| score child regions | 90 | 0 |
| restored unsplit parent regions | 0 | 30 |

The 90 score regions are 3 ordered parents x 10 W1/W2 pT cells x
low/high/invalid.  They replace 30 unsplit parent observations.  The
corresponding 900 score-child sample blocks are replaced by 300 parent
sample blocks.  No independent physical SF/NF coordinate is introduced by
the score.  Thirty-six common NormFactor blocks differ textually only in
their attached sample lists: the 12 SF, 12 AntiSF and 12 squared physical
families are reattached from parent samples to child samples.  This is the
expected parent replacement, not an unrelated policy change.

## Numerical validity

| result | authoritative evidence | status | interpretation |
|---|---|---|---|
| baseline data | base/Fits/...p20_ttbar_base_data.root | status 0, covQual 3, EDM 1.6315e-05, invalidNLL 0 | valid |
| optimal data | optimal/Fits/...p20_ttbar_optimal_data.root | absent | incomplete; no final RooFitResult |
| optimal_nod data | optimal/Fits/...p20_ttbar_optimal_data_nod.root | status 0, covQual 3, EDM 3.1610e-08, invalidNLL 0 | valid |
| optimal alternative MC | optimal/Fits/...p20_ttbar_optimal_alt_mc.root | status 0, covQual 3, EDM 3.5750e-05, invalidNLL 0 | valid score-enabled reference |

The complete paths, including the fit-name directories, are recorded in
audit/pass1/fit_inventory.csv and audit/pass1/fit_validity.md.  The missing
optimal-data result means that a direct final-parameter comparison between
the two collision-data optimal variants is not available.

## Matched parameter evidence

The following is a matched comparison of optimal_nod collision data with the
score-enabled optimal alternative-MC fit.  It is not a comparison to the
missing score-enabled collision-data fit.

| parameter | optimal_nod data | optimal optimal-MC | data - reference |
|---|---:|---:|---:|
| SFb_pcbt65_20_40 | 0.9734 +/- 0.0060 | 0.9862 +/- 0.0053 | -0.0128 |
| SFb_pcbt65_60_140 | 0.9627 +/- 0.0039 | 0.9815 +/- 0.0034 | -0.0188 |
| SFb_pcbt90_20_40 | 0.9739 +/- 0.0268 | 0.9745 +/- 0.0248 | -0.0006 |
| SFc_pcbt65_20_40 | 1.4144 +/- 0.1316 | 0.9932 +/- 0.1093 | +0.4212 |
| SFc_pcbt65_60_140 | 1.5378 +/- 0.1124 | 1.0274 +/- 0.0976 | +0.5104 |
| SFc_pcbt90_20_40 | 0.8634 +/- 0.0215 | 0.9901 +/- 0.0171 | -0.1267 |
| SFc_pcbt90_60_140 | 0.9721 +/- 0.0119 | 1.0409 +/- 0.0107 | -0.0689 |
| Norm_bLep_b_20_140 | 0.7388 +/- 0.0031 | 0.9219 +/- 0.0034 | -0.1831 |
| Norm_bLep_b_140_400 | 0.7054 +/- 0.0044 | 0.8890 +/- 0.0048 | -0.1836 |
| Ratio_W_1c_c20_40 | 0.9493 +/- 0.0313 | 0.9303 +/- 0.0176 | +0.0190 |
| Ratio_W_1c_c40_140 | 0.9827 +/- 0.0108 | 0.9250 +/- 0.0067 | +0.0577 |
| Ratio_W_1c_c140_400 | 1.0050 +/- 0.0337 | 0.8760 +/- 0.0189 | +0.1290 |
| Norm_W_lb_20_40_20_40 | 1.0347 +/- 0.0458 | 0.9762 +/- 0.0443 | +0.0585 |
| Norm_W_bl_20_40_20_40 | 1.1129 +/- 0.0409 | 1.0224 +/- 0.0378 | +0.0905 |
| Norm_W_lb_60_140_20_40 | 1.1089 +/- 0.0355 | 0.9242 +/- 0.0324 | +0.1847 |
| Norm_W_bl_60_140_20_40 | 1.1079 +/- 0.0193 | 1.0072 +/- 0.0179 | +0.1007 |

These are fit-versus-alternative-MC comparisons, not formal data/MC
significances.  The data and MC use different observations, and the
reference-fit covariance is not available for a joint significance.

For context, the baseline data model uses a different W normalisation
model, shared_ll_lc_cl, and independently split b-Lep pT bins.  Therefore
its values are not a matched control for the optimal_nod model.  Examples
are baseline SFc_pcbt65_20_40 = 2.117 +/- 0.600 and
SFc_pcbt65_60_140 = 1.239 +/- 0.551, compared with optimal_nod values
1.414 +/- 0.132 and 1.538 +/- 0.112.  This demonstrates the large effect of
the broader optimal model ladder, but cannot be attributed to wprobe_charm.

## Correlation and interpretation

In optimal_nod data:

- SFc_pcbt65_20_40 correlates -0.235 with Ratio_W_1c_c20_40 and -0.326
  with Norm_W_lb_60_140_20_40;
- SFc_pcbt65_60_140 correlates -0.336 with Norm_W_bl_60_140_20_40;
- SFc_pcbt90_20_40 correlates -0.754 with Ratio_W_1c_c20_40 and +0.694
  with Norm_W_recoPair_lead20_40_sub20_40;
- SFc_pcbt90_60_140 correlates -0.406 with Ratio_W_1c_c40_140.

The score-enabled alternative-MC fit has analogous finite correlations,
including -0.689 between SFc_pcbt90_20_40 and Ratio_W_1c_c20_40.  Thus the
score-disabled collision fit is not singular; it still contains the intended
SF/NF ambiguity, but its final covariance is well behaved.

The score-enabled data model has no final fitted parameter values.  It is
therefore confirmed that removing the score changes the observation
decomposition and allows a valid fit, but not confirmed that the score alone
caused a numerical degeneracy.  The score-child table shows a plausible
collision-data modelling stress: child ratios differ substantially for
100x90 and 90x100, while all invalid children are empty.  Alternative-MC
closure with the score enabled rules out a universal construction failure.

The correct next diagnostic is a score-enabled data execution with complete
terminal logging, or recovery of the original launcher/TREx log, in an
isolated output location.  It must establish whether the failure occurs in
minimisation/HESSE or in later uncertainty/decomposition/plotting code.  No
physics policy should be changed before that evidence exists.

