# C65/C77 source diagnostics

## Inputs and selection

The exact `MuonCalibrationRawGN2TruthParent` is projected from the configured merged `all/` nominal Sherpa and alternative Powheg+Pythia inputs. C65 uses ranks 6×1 and 1×6; C77 uses ranks 4×1 and 1×4. The active jet is the coordinate carrying C65/C77 rank, and pT bins use `[low, high)`. K1's exact three mSV bins and all pT intervals come from the copied frozen support table.

C65 raw-child closure against the already validated K1 component templates: 2160/2160 SumW and SumW2 rows pass.
C65 `GN2lt6` + `GN2ge6` post-selection partition closure: 348/348 component rows pass SumW and SumW2.
The light fit category includes all truth labels other than 4 and 5; the compact W parent cannot split raw labels 0–3 from 6–15. The ordered component letters are W1 then W2.

## C77 versus C65

In the alternative sample, aggregate fractions over 20 C65 and 20 C77 ordered-parent/pT cells are: C65 f(bl)=0.5414, f(lb)=0.2704, f(bl+lb)=0.8118; C77 f(bl)=0.0895, f(lb)=0.0644, f(bl+lb)=0.1539. The CSV retains each cell, both generators, SumW, SumW2 and N_eff.
For positive non-negative mSV distributions, mean matched-cell S_sep(nominal, alternative) is C65=0.093394 (22/35 usable component cells) and C77=0.1972 (32/39 usable component cells). The selected-source b-pair fraction and yield-weighted shape-only mSV excursion do not both decrease from C65 to C77. These compact-parent comparisons therefore do not fully explain the fit-level difference; no causal protection claim is made from them alone.
After weighting shape-only total-variation displacement by the nominal bl/lb integrals and dividing by the nominal full W-pair yield, the measured mSV excursion is C65=0.0082185 (22/40 valid bl/lb cells) and C77=0.0093092 (34/40 valid cells). Nominal f(bl+lb) is C65=0.7685 versus C77=0.1303.

## Active versus companion role

For `65x100` and `77x100`, W1 is the active probe; `bl` means b active and `lb` means b companion. For `100x65` and `100x77`, W2 is active; `lb` means b active and `bl` means b companion. These mappings follow the ordered fit-flavour axis and the rank axes in the exact sparse parent.

## Observable separation

S_sep compares normalized `ll+lc+cl` with `bl+lb` distributions. Signed or non-positive weighted histograms are kept unchanged and marked unusable for S_sep; no bins are clipped.
Top available candidates averaged over valid C65/C77 pT/generator rows: pair_max_CvsLight C65 60-140 (S_sep=0.260); active_CvsLight C65 60-140 (S_sep=0.259); P_one_c_vs_ll C65 60-140 (S_sep=0.256); P_one_c C65 60-140 (S_sep=0.196); active_CvsLight C65 20-40 (S_sep=0.193)
The W mass parent has 10 GeV bins. The requested GOOD_W boundary at |mjj−80.4|<20 GeV is not exactly representable at both 60.4 and 100.4 GeV, so no threshold candidate is frozen from these compact bins.

## Shape dimensionality

mode 1: singular value 2.83717, explained squared norm 99.7%
mode 2: singular value 0.166799, explained squared norm 0.3%
mode 3: singular value 8.38653e-16, explained squared norm 0.0%
Using a predeclared 90% cumulative explained-squared-norm cutoff, the shape classification is `ONE_MODE`.
The SVD uses normalized alternative-minus-nominal three-bin mSV shape vectors for bl/lb across C65 pT, parent orientation, companion pT and raw-GN2 child. Signed bin contents are retained. Mode signs are fixed by the first non-zero mSV bin for reproducibility.

## Fit gate

No TREx candidate fit is run from these source projections. The validated full-stat tag-side pretag parents contain the disjoint bHad and bLep shells jointly with C65 ordered W-pair flavour and pT; the 21D parent also contains raw-GN2 child, mSV, W-match count, and assigned tag-side fit flavour. The exact closure and enrichment gates are reported in `B_CONTROL_SUMMARY.md`. The reconstruction parent separately supplies W mass, hyper_mult3, and top-mass quality by shell, integrated over raw-GN2 child. The Sherpa truth-match asymmetry is documented in `W_MATCH_ORIGIN_AUDIT.md`.
