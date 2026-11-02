# Stage 0: existing-results decision table

Updated on 2026-10-17 after completing the Powheg+Pythia 2LOSZ_L production and its standalone Sherpa-baseline generator fit, the focused BNF screens, and exact common-support W-response fits and injections for Sherpa and Herwig. The 200 exact Powheg shard outputs completed across the main production and repairs in Condor clusters 3570464, 3570465, 3570466, 3570470, and 3570485. Full shard auditing, merging, and make-inputs validation passed. Existing fits and prior result products were reused where possible; no final shared-SF ttbar+Zll fit or configuration refactor was run. SF pulls below use the fitted uncertainty only unless the row explicitly combines independent generator-statistical uncertainty.

## ttbar fit health and closure

All eight maintained ladder/bridge results have `fit_status=0` and `covQual=3`. NLL values are recorded for provenance but are not compared across different likelihoods or sample semantics.

| Comparison / model | Floating params | EDM | SFb pull RMS | SFc pull RMS | all 40 b/c pull RMS | Median / max SF error ratio vs fixed-lcl | max c-WP77 movement in fixed-lcl error |
|---|---:|---:|---:|---:|---:|---:|---:|
| Corrected Sherpa, BNF3 fixed shared lcl | 884 | 2.36e-5 | 1.122 | 1.085 | 1.103 | 1.000 / 1.000 | 0.000σ |
| Corrected Sherpa, BNF3 ordinary 1c, four pT ratios | 888 | 1.75e-5 | 1.000 | 1.423 | 1.230 | 1.021 / 1.954 | 1.176σ |
| Corrected Sherpa, BNF3 inclusive R1c | 885 | 2.47e-5 | 1.014 | 1.739 | 1.423 | 1.019 / 1.107 | 1.773σ |
| Corrected Sherpa, BNF2 fixed-lcl bridge | 883 | 3.37e-5 | 1.804 | 1.071 | 1.483 | 1.000 / 1.008 | 0.078σ |
| Herwig full process, BNF2 fixed shared lcl | 783 | 9.45e-5 | 1.026 | 1.743 | 1.430 | 1.000 / 1.000 | 0.000σ |
| Herwig full process, BNF3 fixed-lcl bridge | 784 | 8.78e-7 | 0.934 | 1.749 | 1.402 | 1.001 / 1.524 | 0.039σ |
| Herwig full process, BNF2 ordinary 1c, four pT ratios | 788 | 7.63e-5 | 1.124 | 0.786 | 0.970 | 1.020 / 1.816 | 1.995σ |
| Herwig full process, BNF2 inclusive R1c | 784 | 3.74e-7 | 1.067 | 0.953 | 1.011 | 0.998 / 1.045 | 1.559σ |

**Decision from existing evidence:** keep fixed-lcl as the comparison baseline. For corrected Sherpa, neither free 1c nor inclusive R1c improves the combined b/c closure; both worsen the c side and move C77. Herwig's free 1c improves the RMS pull metric, but its errors inflate by up to 1.82× and C77 moves 1.995σ, so this is not yet an accepted physical model. The BNF bridge changes the Sherpa b pull substantially (1.122 to 1.804) while leaving its c pull similar; the Herwig bridge has a small b-side improvement and effectively unchanged c pull. BNF grouping therefore matters for b-side closure, especially in Sherpa.

## Existing covariance evidence

The following maxima were extracted read-only from the corresponding `RooFitResult` covariance matrices. They are maximum absolute correlations across each parameter family, not one universal coefficient.

| Fit | bLep NF–SFb | bLep NF–SFc | W-rate NF–SFb | W-rate NF–SFc | A/X migration–SFb | A/X migration–SFc | W-composition parameter–SFc |
|---|---:|---:|---:|---:|---:|---:|---:|
| Sherpa BNF3 fixed-lcl | 0.891 | 0.071 | 0.143 | 0.343 | 0.717 | 0.090 | — |
| Sherpa BNF3 ordinary 1c | 0.889 | 0.177 | 0.241 | 0.834 | 0.714 | 0.254 | 0.854 |
| Sherpa BNF3 inclusive R1c | 0.889 | 0.081 | 0.149 | 0.344 | 0.714 | 0.094 | 0.255 |
| Sherpa BNF2 bridge | 0.747 | 0.055 | 0.085 | 0.342 | 0.677 | 0.097 | — |
| Herwig BNF2 fixed-lcl | 0.703 | 0.064 | 0.153 | 0.420 | 0.652 | 0.102 | — |
| Herwig BNF3 bridge | 0.840 | 0.080 | 0.241 | 0.414 | 0.721 | 0.105 | — |
| Herwig BNF2 ordinary 1c | 0.843 | 0.174 | 0.241 | 0.784 | 0.726 | 0.213 | 0.851 |
| Herwig BNF2 inclusive R1c | 0.693 | 0.074 | 0.154 | 0.416 | 0.646 | 0.113 | 0.384 |

The largest one-charm correlations are with charm SFs, reaching 0.854 (Sherpa) and 0.851 (Herwig). These support the observed degeneracy risk but do not alone establish the physical source of the W-probe transfer.

## Fitted W-composition parameters

| Fit | Parameter | Value ± fit error | Maximum absolute SF correlation |
|---|---|---:|---:|
| Sherpa ordinary 1c | `Ratio_W_1c_c20_40` | 0.94554 ± 0.04707 | 0.854 with `SFc_pcbt90_20_40` |
| Sherpa ordinary 1c | `Ratio_W_1c_c40_60` | 0.86631 ± 0.02151 | 0.547 with `SFc_pcbt90_40_60` |
| Sherpa ordinary 1c | `Ratio_W_1c_c60_140` | 0.86980 ± 0.01155 | 0.268 with `SFc_pcbt90_60_140` |
| Sherpa ordinary 1c | `Ratio_W_1c_c140_400` | 0.96702 ± 0.04565 | 0.552 with `SFc_pcbt90_140_400` |
| Sherpa inclusive R1c | `Ratio_W_1c` | 0.87791 ± 0.00920 | 0.255 with `SFc_pcbt90_20_40` |
| Herwig ordinary 1c | `Ratio_W_1c_c20_40` | 1.09418 ± 0.03204 | 0.851 with `SFc_pcbt85_20_40` |
| Herwig ordinary 1c | `Ratio_W_1c_c40_60` | 1.08661 ± 0.02082 | 0.686 with `SFc_pcbt90_40_60` |
| Herwig ordinary 1c | `Ratio_W_1c_c60_140` | 1.06700 ± 0.01288 | 0.546 with `SFc_pcbt90_60_140` |
| Herwig ordinary 1c | `Ratio_W_1c_c140_400` | 1.08900 ± 0.03270 | 0.513 with `SFc_pcbt90_140_400` |
| Herwig inclusive R1c | `Ratio_W_1c` | 1.07503 ± 0.00982 | 0.384 with `SFc_pcbt90_60_140` |

## Existing W-probe oracle

The corrected-Sherpa pTSplits oracle found a χ²-weighted residual reduction of **0.46%** for composition-only replacement and **96.5%** for conditional tag/observable-response replacement. The composition-only screen is therefore weak; the available oracle is compatible with a dominant conditional-response discrepancy. It is not a profiled SFc estimator test, and it combines tag-state and observable-shape response. No W nuisance is promoted from this result alone.

The existing `TTBAR_WPAIR_FLAVOUR_TRANSFER.csv` is built from complete fitted W-probe templates in ordered W-pair pT cells. Its `ll/lc/cl` fractions and `lc/cl` balance vary with cell, which reinforces that one inclusive R1c coordinate is coarse. The source-level 0W/1W/2W and conditional PCBT/average-SV-mass decompositions are recorded below; they remain descriptive projections and do not profile an estimator response against SFc.

## Herwig ordinary-1c run reconciliation

`ttbar_herwig_pythia_alt_1c_fit_plot.log` records one h/w/f execution. In the fit stage, an intermediate minimizer attempt returned status 3; a later attempt in the same run returned a valid minimum with status 0 and Hessian status 0. The final ROOT file is 4,950,899 bytes and was written at 08:47; it reads back as status 0, covQual 3, EDM `7.6264e-5`, matching the manifest's `ttbar_herwig_pythia_bnf2_1c` fit.

The generated config path named in the log currently exists and has the expected `SPLUSB`, `MCstatThreshold=0.02`, Gaussian MC-stat constraint, and campaign input directory. However, that config's mtime is 09:00 and the settings file's mtime is 08:51, both after the ROOT result. No earlier config snapshot or separate failed-result ROOT/log was found. Thus the apparent failure is resolved as an unsuccessful internal minimizer attempt followed by a healthy final fit, but exact byte-for-byte equivalence between the realized 08:33 likelihood and the post-fit generated config is not independently provable from retained provenance. The healthy final fit remains the valid recorded result; the failed intermediate attempt is not a second physics likelihood.

## Zll existing evidence

| Result | Floating params | status / covQual | EDM | NLL |
|---|---:|---:|---:|---:|
| All-WP CvsLight + HIER3, default SFl65 start | 81 | 0 / 3 | 3.54e-5 | -40941.495400 |
| Same model, all four SFl65 starts at 0.75 | 81 | 0 / 3 | 2.29e-5 | -41037.958353 |
| Same model, direct-truth SFl65 start | 81 | 0 / 3 | 2.70e-5 | -40966.443049 |
| Same model, all four SFl65 starts at 1.5 | 81 | 0 / 3 | 2.89e-5 | -40775.049503 |
| Same model, SFl65 fixed to generator truth | 77 | 0 / 3 | 2.08e-5 | -40950.275947 |
| Historical standalone HIER3 | 121 | 0 / 3 | 1.32e-7 | -76357.800877 |

The all-WP model reduces the fit-error-only RMS pull over 16 non-65 light-SF coordinates from **1.880** (historical HIER3) to **0.916**, with median fit uncertainty ratio **1.006** versus historical. Fixing SFl65 to truth moves those 16 coordinates by **0.098 fit errors RMS**, maximum **0.168**; the non-65 result is largely separable from the tail.

The free SFl65 values remain weakly constrained and high: fit-error-only pulls across the four pT bins are `2.379, 2.833, 4.008, 1.139` (RMS **2.786**). In the 20–40 GeV `65–0` parent the existing truth table has 87,367 weighted entries: 85,272 b (97.6%), 1,628 c (1.86%), and 467 light (0.535%). This supports a b-dominated tail limitation; it does not yet select a better partition.

The existing starts at 1.0, direct truth, and 1.5 are healthy and converge to the same saved parameter point within `3.75e-4` maximum absolute difference across the 81 floated coordinates; the four fitted SFl65 values agree within `2.0e-4`. Their stored `minNll` values span 191.394. The three workspaces have exactly equal `obsData` (156 entries, sumw 10,845,062), but their auxiliary `asimovData` differs for the direct-truth and 1.5 starts.

All three original saved vectors were evaluated on the default workspace's same `simPdf` and `obsData`, with `Extended=True` and `Offset=False`. Their NLLs differ from the default by at most `8.41e-6`, so they do not support distinct parameter-space minima. The stored `minNll` offsets remain unexplained by this comparison and must not be used to rank these separate workspaces. The auxiliary `asimovData` differences are recorded in `ZLL_MULTISTART_SUMMARY.csv`.

A deterministic production-start selection was then exercised with the three non-truth starts at 1.0, 0.75, and 1.5 on the same rounded MadGraph alternative-MC pseudo-data. All fits have status 0 and covQual 3. Their common-workspace observed-data NLLs are `42852908.53823439`, `42852908.53822184`, and `42852908.53822801`, respectively; the full spread is `1.25e-5` over 81 parameters. Maximum parameter-vector spread is `3.29e-4`. The selector records the 0.75 start as the deterministic lowest-NLL result, but the numerical spread is negligible and does not establish a physically distinct minimum. This validates the common-objective selection procedure on the campaign closure sample; it is not a fit to collision data.

The four existing TREx h/w/f Asimov runs recovered 80 SFl coordinates with healthy status/covQual; their largest absolute fit-error pull is **0.003762**. A new normal-WP-only injection adds 20 coordinates. With all fit starts reset to 1.0, `SFl_pcbt90_20_40` was injected at `1.009017362` and recovered as `1.009017547 ± 0.005743011` (pull `+0.000032`). The largest absolute pull among the other 19 SFl coordinates is `0.001920`. The fit has status 0, covQual 3, 81 floated parameters, 52 regions, and 156 likelihood bins. The isolated normal-WP recovery validates this part of the candidate; it does not by itself establish stability under data or generator changes.

The complete Powheg+Pythia Z+jets source catalog is resolved from six exact `2LOSZ_L` DIDs for DSIDs 601189/601190: 6,090 files, 100,220,473 catalog events, and about 1,258.367 GB from the rounded Rucio size strings. One direct PFN is recorded per catalog file; the earlier supplied new-ntuples list had only 152 `2LOSZ_L` PFNs. Representative files from all six DSID×campaign groups open with `reco`, their entry counts match Rucio, and all 13 required weight, GN2v01, jet, truth-label, and JVT branches are present. No GN2Flip probability branches are present. The raw selection branch names differ from the `selection_suffix`, but the current Zll frame derives `pass_ee`, `pass_mumu`, `ZMass`, `ZPt`, and leading-jet columns from loose lepton masks, four-vectors, jet pT/eta, and JVT inputs. An initial broad-config FastFrames smoke reached frame definitions after `SumWeightsGetter` produced the representative file's sumweights, then failed before event processing on the absent GN2Flip branches. The current production config filters to the two direct GN2v01 truth parents, and the frame skips GN2Flip definitions only when all four flip inputs are absent (partial availability remains a hard error). Full-catalog `NOSYS` normalization completed for all 6,090 files with 474 CutBookkeeper variation names checked per file, zero replica retries, and six finite positive group totals; the per-file sums reproduce `sum_of_weights.txt` and the audit. Seven nonfatal `TNetXNGFile::Close` socket-timeout warnings occurred after successful bin reads and zombie checks. The six-file smoke processed all six DSID×campaign groups and wrote the six-dimensional direct nominal and seven-dimensional joint truth parents; each has 20,851 selected entries. The first full-production output path exhausted the 5 TiB Ceph quota on `/data/leet` while 42 shards were written; indices 54 and 64 have 63-byte and empty ROOT files after `Disk quota exceeded`, and index 22 exited 134 after an allocator error. The active jobs were held, 42 validated shards were copied to a shared NFS output directory after a 256 MiB write-capacity probe, and the job configs, Postprocess output root, and standalone fit output were rerouted to NFS. The 155 unfinished production jobs were released, and indices 22, 54, and 64 are being retried. Merged histograms and the Powheg generator-robustness fit remain pending.

## Stage 1 work enabled by existing files

The separate Pythia, Herwig, and Sherpa `all/ttbar_nonallhad_*.root` files contain binned `MuonCalibrationReconstructionTruthParent` and W-origin truth-matching histograms, including ordered W flavours and the 0/1/2 daughter-match category. They contain no event `TTree`. Fit-facing split ROOT files do not retain the W match count. These `all/` parents support a source-specific W-pair matching decomposition, subject to verifying corrected Sherpa SL versus the fixed Pythia dilepton component. The current stored bLep parents give selected-candidate pT and assigned truth flavour, but do not include true leptonic-b pT/acceptance/reconstruction stages or the derived `jet_bLep_top_origin` variable. The bLep stage chain therefore cannot be completed from the current fit-facing split files alone.

## Stage 1 results

`tools/build_ttbar_causal_diagnostics.py` reads the exact binned parents at the configured `16_10/all/` paths. The Pythia and Herwig paths resolve to `1_10/all/` symlink targets; the configured Sherpa path resolves to the retained `SherpaSL + PPy8DL` hybrid in `16_10/all/`. The script requires exact common-pT edges, checks finite contents and Sumw2, and verifies content/error closure in the bLep flavour, W match, and W-pair projections. The CSVs have 24 bLep rows, 320 W match/pair rows, and 15,153 conditional-shape rows. All pT and conditional fractions close; every shape row is populated. The hybrid ratio uncertainties are intentionally blank because its fixed Pythia-DL part is shared/mixed and not separated in these parents.

## Resolved input provenance

The current production directory name does not identify the physical source for every configured path. The exact checks used for this report found:

| Configured input | Resolved source | Consequence |
|---|---|---|
| `16_10/all/Zll_Z_jets_Sherpa_run3.root` | symlink to `1_10/all/Zll_Z_jets_Sherpa_run3.root` | The Zll `all/` sparse schema was inspected on the resolved 1_10 file, not on a fresh 16_10 merge. |
| `16_10/all/Zll_Z_jets_MadGraph_run3.root` | symlink to `1_10/all/Zll_Z_jets_MadGraph_run3.root` | Same provenance limit for the alternative source. |
| `16_10/splitByPt/Zll_Z_jets_{Sherpa,MadGraph}_run3.root` | regular 16_10 files | Each file exactly matches the retained HIER3 and CvsLight histograms: 48 HIER3 and 128 CvsLight histograms, all bins and errors equal, maximum difference 0. |
| `16_10/all/ttbar_nonallhad_Sherpa_run3.root` | symlink to `16_10/all/ttbar_nonallhad_SherpaSL_PPy8DL_run3.root` | This is the hybrid Sherpa-SL plus fixed Pythia-DL parent. |
| `16_10/all/ttbar_nonallhad_run3.root`, `...Herwig_run3.root` | symlinks to the corresponding 1_10 `all/` files | These binned diagnostics do not establish fresh 16_10 Pythia or Herwig processing. |
| `16_10/splitByPt/ttbar_nonallhad_run3.root`, `...Herwig_run3.root` | symlinks to the corresponding 1_10 split files | The fit-facing Pythia/Herwig samples use the retained 1_10 split outputs. |
| `16_10/splitByPt/ttbar_nonallhad_SherpaSL_run3.root`, `ttbar_dilep_PPy8_fixed_run3.root` | regular 16_10 files | These remain the physical corrected-C2 split inputs. The separate hybrid split is also a regular 16_10 file. |

The 16_10 Postprocess config still maps HIER3 from the explicit historical `Fit/2026-10-07-fit-convergence/zll/joint65/templates/source_projected` directory. The exact-equivalence table therefore establishes that the current fit-facing projections equal the retained HIER3/CvsLight templates; it does not establish that the configured `16_10/all/` inputs regenerate the joint raw-GN2×CvsLight HIER3 parent.

The changed 2023 joint65 Sherpa source was reopened at its exact path. Its current file is 281,391,638 bytes (mtime_ns `1791507667728611952`) and contains 7D reconstructed and 8D truth `THnSparse` parents with both tagger ranks, CvsLight, a raw b-discriminant, probability status, and truth flavour. Its source-level reconstructed/truth closure is recorded in `JOINT65_RECO_TRUTH_CLOSURE.csv` (2,564 cells; maximum relative SumW and SumW2 residuals `4.62e-14` and `4.11e-14`); the truth projection closes to the resolved standard truth parent at `2.90e-14` and `2.74e-14`. The sparse source has a raw b-discriminant, not the `p_c/(p_b+p_c)` CvsB variable, and contains no eta or q/g label. It was not used for a current-fit CvsB or Flip×CvsLight conclusion.

### bLep selected-candidate transfer

The only stage measured here is the selected HyPER bLep candidate's reconstructed pT and assigned truth flavour. Full Pythia/Herwig selected-yield transfer rises with pT:

| pT [GeV] | Pythia / Herwig selected-candidate yield | Assigned-b fraction, Pythia | Assigned-b fraction, Herwig |
|---|---:|---:|---:|
| 20–40 | 1.01366 ± 0.00121 | 0.36669 ± 0.00035 | 0.34170 ± 0.00046 |
| 40–60 | 1.06303 ± 0.00155 | 0.56530 ± 0.00042 | 0.55541 ± 0.00059 |
| 60–140 | 1.09095 ± 0.00121 | 0.70653 ± 0.00029 | 0.70330 ± 0.00041 |
| 140–400 | 1.12911 ± 0.00281 | 0.76398 ± 0.00059 | 0.76433 ± 0.00085 |

These are selected-candidate transfers, not true leptonic-top-b parent rates. The low-pT assigned-b fraction differs by 2.50 ± 0.06 percentage points; the difference falls to 0.32 ± 0.05 points at 60–140 and is consistent with zero at 140–400. Since the stored parent has no leptonic-top-b origin or correct-assignment coordinate, this cannot distinguish rate/spectrum from assignment migration. No BNF replacement is selected from these rows.

The Sherpa input used here is the retained `SherpaSL + PPy8DL` hybrid. Its assigned-b fractions are 0.36663, 0.57351, 0.71046, and 0.75879 by pT, but it is not a pure Sherpa-SL transfer and its ratio to Pythia has no independent-MC error in this parent. Do not use it as the corrected C2 likelihood transfer.

### W matching and conditional response

For the process-compatible full-Pythia/full-Herwig comparison, aggregate match fractions across the ten ordered W-pair pT cells are:

| Match category | Pythia | Herwig |
|---|---:|---:|
| unknown (`-1`) | 0.37258 ± 0.00024 | 0.47001 ± 0.00035 |
| 0W | 0.00095 ± 0.00002 | 0.00079 ± 0.00002 |
| 1W | 0.03290 ± 0.00010 | 0.02881 ± 0.00012 |
| 2W | 0.59358 ± 0.00025 | 0.50039 ± 0.00035 |

Reweighting Herwig within each pT cell to the Pythia pT-cell distribution leaves the unknown fraction at 0.46549 and 2W at 0.50507. Thus the approximately 9.3-point deficit in 2W is not explained by the reconstructed pT-cell spectrum alone. In the 2W subset, the `ll/lc/cl` fractions are close: Pythia `(0.52138, 0.21454, 0.25895)` and Herwig `(0.52669, 0.21311, 0.25709)`. This points to a matching/assignment transfer in addition to any pair-composition effect; it does not identify a data-applicable nuisance by itself.

Within fixed pT cell, match category, and `ll/lc/cl` pair, the descriptive total-variation distance between Pythia and Herwig, weighted by the smaller source denominator in each stratum, is 0.0056 for joint PCBT rank and 0.0074 for average W-jet SV mass. Sparse strata have large maxima, so these means are not a statistical compatibility test. The fit-template oracle gives a complementary result: for corrected Sherpa C2, the existing pTSplits-only residual reductions are 0.46% from composition-only replacement and 96.5% from conditional tag/observable-response replacement. A separate Herwig screen using the same fit-template aggregation gives 38.2% and 56.1%, respectively. Both oracle screens exclude the profiled SF estimator and cannot alone justify a new R1c coordinate. The supported reading is generator-dependent: conditional response dominates the corrected-Sherpa screen, while both reconstructed composition and conditional response matter for Herwig.

The hybrid Sherpa/Pythia parent has 88.33% unknown and 11.67% 0W, with no 1W/2W entries. Because it does not separate the two source components in the exact parent, this is a provenance/semantics warning rather than a pure-Sherpa matching result. The fit-template oracle identifies conditional mSV shape as the dominant corrected-Sherpa W-response direction, while pair composition remains generator dependent. The explicit common-support conditional-mSV endpoint uses `W_CONDITIONAL_MSV_RESPONSE_COMMON_SUPPORT` on 1,140 histograms (456 regions, 868 likelihood bins). Its Sherpa audit records 3,755 changed bins: 3,673 nominal-positive bins without alternative support, 61 negative signed W-B bins, and 21 nonpositive bins without positive nominal support. Supported positive bins are rescaled per W-pT cell and pair flavour to preserve the alternative pair total (group factors 0.975010–0.999867), and nominal Sumw2 is retained; all changes are recorded in `TTBAR_W_RESPONSE_COMMON_SUPPORT_MASK.csv`. The exact Sherpa fit has status 0/covQual 3 and EDM `1.81e-5`; strategy 1 missed the EDM threshold, then strategy 2 converged after one covariance regularisation warning. Unsupported nominal-positive SumW retained by the support rule is 0.0843% of the alternative pair total. The nuisance `alpha_theta_W_CONDITIONAL_MSV_RESPONSE_COMMON_SUPPORT` fits to `+0.986 ± 0.050`, with maximum absolute SFc correlation 0.061. Fit-error-only direct-truth RMS pulls change from `1.122/1.085/1.103` (b/c/combined) at fixed W to `1.114/1.042/1.079`, while the maximum SFb/SFc error ratio is 1.008 (median 0.995). Its 868-bin Asimov self-check reproduces the saved nominal data exactly; response-only, SFc-only, and joint injections recover the injected coordinates within `0.031σ`, with status 0/covQual 3 in all cases.

The independent Herwig candidate uses the same conditional-response definition on 1,140 histograms; its mask records 2,021 changed bins (1,972 nominal-positive bins without alternative support and 49 negative signed bins), group factors 0.976355–0.999923, and preserved nominal Sumw2 and alternative pair totals. Unsupported nominal-positive SumW retained by the support rule is 0.0529% of the alternative pair total. Its exact fit has status 0/covQual 3, EDM `2.06e-6`, and `alpha=+0.778 ± 0.062`; the maximum absolute SFc correlation is 0.402 at `SFc_pcbt85_20_40`. Fit-error-only direct-truth RMS pulls change from `1.026/1.743/1.430` (b/c/combined) for the fixed-W Herwig baseline to `1.103/0.565/0.877`; median and maximum SF error ratios are 0.994 and 1.023. The largest C77 movement is `2.08σ` at 20–40 GeV and moves the pull from `+2.26σ` to `+0.19σ`. Its separate and joint Asimov injections also recover response and SFc within `0.060σ`, with status 0/covQual 3; maximum EDM is `1.31e-4`. Both generators therefore support a constrained positive conditional-mSV fit direction with no material SF-error inflation, although the fitted response amplitudes differ by about `2.6` quadrature fit errors and no cross-fit covariance is available. This does not yet identify the physical origin: the existing full-process W-match parent screen has a Herwig 2W fraction about 9.3 points below Pythia, while within fixed match/flavour strata the weighted conditional-shape distances are small. The W response remains an unpromoted candidate until event-linked fit-template inputs by 2W/1W/0W category can separate reconstruction/matching from conditional tag or mSV response. Herwig's fit log also records sparse nominal bins for which TREx substitutes `1e-6 ± 1e-6`; this is retained as a fit-template caveat.

The 65/100 raw-GN2 partition was checked directly in each stored `MuonCalibrationRawGN2TruthParent`. For both ordered rank states (W1 rank 6/W2 rank 1 and the reverse), `<6` plus `>=6` closes in SumW and SumW2 for full Pythia, full Herwig, and the corrected Sherpa-SL + fixed Pythia-DL hybrid. Invalid (`-1000`) and out-of-range raw scores have exactly zero SumW2 in all six rows; maximum absolute closure residuals are `1.56e-10` in SumW and `3.39e-10` in SumW2. These parents include the complete fit pT range, so the two-state split has no omitted invalid contribution in the fitted subset. The hybrid result checks category completeness only and is not a pure-Sherpa transfer. See `results/TTBAR_WPROBE_RAW_GN2_PARTITION_AUDIT.csv` and `tools/audit_wprobe_raw_gn2_partition.py`.

The fit-template oracle aggregation is also disjoint: each of the 30 W-pair-pT-cell × `ll/lc/cl` groups has 38 unique fit histogram paths—34 ordinary ordered PCBT-rank pairs plus the four `<6`/`>=6` children replacing the two 65/100 orientations. The 1,140 unique histograms each contribute 80 bins, giving 91,200 oracle rows. This preserves exclusive PCBT rank semantics rather than summing overlapping nested working-point selections.

The Herwig fit-template products are built by `tools/build_herwig_wprobe_oracle.py`, which reuses the maintained W-pair aggregation and writes separate result names. The source ROOT parent diagnostics are `results/TTBAR_BLEP_STAGE_TRANSFER.csv`, `results/TTBAR_WPAIR_MATCHING_TRANSFER.csv`, and `results/TTBAR_WPROBE_CONDITIONAL_SHAPE.csv`; fit-template outputs are `results/TTBAR_HERWIG_WPAIR_FLAVOUR_TRANSFER.csv` and `results/TTBAR_HERWIG_WPROBE_ORACLE_SUMMARY.csv`.

## Reused b-side and A90/X90 mechanism studies

The 2026-10-07 electron BNF audit is a healthy standalone K1 study, not a direct corrected-C2 likelihood estimate. Its exact BNF3 alternative/nominal parent rates are 1.05040 (20–60), 1.11093 (60–140), and 1.26524 (140–400). The covariance response reproduces the healthy truth-oracle SFb movement with vector cosine 0.9996. The oracle lowers median absolute SFb pull from 0.918 to 0.496 and median fractional bias from 1.487% to 0.806%; median fit error changes from 0.02264 to 0.02199, and 11/20 SFb values move closer to truth. The existing 20–60 parent supplies 67.3% of the absolute linear SFb movement.

In those K1 source partitions, the correct leptonic-top-b fraction changes from 74.92% to 71.36%, 83.71% to 73.57%, and 90.15% to 75.24% across the three BNF parents. The ambiguous/unresolved fraction rises from 14.78% to 18.71%, 8.54% to 19.96%, and 7.96% to 22.87%; identified hadronic-top-b misassignment does not rise. Since the ambiguous class also contains unavailable, non-unique, invalid, and unresolved truth matches, this supports a parent-rate and selected-population transfer but does not establish a unique assignment nuisance. A separate event-linked stage study found that pT×absolute-eta×nJets standardization removes the stable bLep/bHad role-specific transfer; it does not supply a corrected-C2 likelihood projection. Retain BNF3 for corrected Sherpa C2 and the tested BNF2 baseline for full-process Herwig; do not add a b-assignment term.

The event-linked K1 A90/X90 screen measures raw odds transfer 0.9591 ± 0.0056. The bLep SF alone predicts 1.0000; adding both ordered W-leg SF/AntiSF factors predicts 0.9178, leaving residual transfer 1.0450 ± 0.0057. In the process-matched single-lepton scope, observed/predicted/residual are 0.9871/0.9178/1.0755. This selected-source reweighting screen is not an exact corrected-C2 fit, but it shows that the AX1 response overcorrects the observed migration. Keep AX0 and do not add AX2.

## Zll stability and the 65-0 limit

The all-WP CvsLight plus HIER3 model remains the candidate for normal working points. Relative to the historical standalone HIER3 model, its fit-error-only RMS pull over the 16 non-65 light SFs is 0.916 versus 1.880, while the median error ratio is 1.006. Existing starts at 1.0, direct truth, and 1.5 are healthy and converge to the same saved vector within 3.75e-4 across 81 floated coordinates. The operational production-start check at 1.0, 0.75, and 1.5 yields a maximum same-workspace observed-data NLL spread of `1.25e-5` and a maximum parameter spread of `3.29e-4`; the 0.75 start is selected deterministically with a negligible objective difference. The stored `minNll` values span 191.394 across separate workspaces and are not a valid ranking.

The isolated normal-WP TREx Asimov injection starts all 20 SFl values at 1.0, injects `SFl_pcbt90_20_40 = 1.009017362`, and recovers 1.009017547 ± 0.005743011 (pull +0.000032). The other 19 normal-WP pulls have maximum absolute value 0.001920. This validates local normal-WP recovery without generator-truth initialization; it does not solve the tail.

The existing tail Asimov tests inject `SFl_pcbt65_20_40` at 0.85×, 1.0×, and 1.15× direct truth, then reset all 20 SFl starts to 1.0 before fitting. The injected values 0.815576, 0.959501, and 1.103426 are recovered as 0.816011±0.322781, 0.959968±0.328202, and 1.102989±0.331426; pulls are +0.00135, +0.00142, and -0.00132. A simultaneous 65+90 injection recovers both coordinates, with SFl65 pull -0.00376. All four fits have status 0 and covQual 3. This establishes local TREx recovery from a non-truth start, while the roughly 0.32 SFl65 errors confirm that the tail remains weakly informative.

The direct GN2v01 20–40 GeV 65–0 parent has 97.60% b, 1.86% c, and 0.535% light by weighted yield. Its most light-sensitive HIER3 child, `RAW_LOW_C_LOW`, is still 84.91% b and 7.04% light. The free direct-GN2 fit has fit-error-only SFl65 pulls `2.379, 2.833, 4.008, 1.139` (RMS 2.786). Fixing SFl65 to truth moves the 16 normal-WP SFl coordinates by 0.098 fit errors RMS, maximum 0.168, so the tail has little measured impact on those controls.

The earlier profiled-information audit retained only 10–44% of conditional SFl65 information after heavy-flavour/rate profiling; its highest-pT profiled uncertainty was 0.901, SFc correlation reached -0.932, and expected-Hessian covQual was 2. Those are design screens, not the accepted current-fit covariance. A source-level Poisson Fisher screen profiles b and c per pT cell and compares inclusive 65–0 with a raw GN2 `<3.5` / `>=3.5` split:

| Common pT [GeV] | GN2v01 profiled I, inclusive → split | Gain | Split σ proxy | GN2Flip profiled I, inclusive → split | Gain | Split σ proxy |
|---|---:|---:|---:|---:|---:|---:|
| 20–40 | 2.833 → 6.803 | 2.40× | 0.383 | 34.853 → 96.143 | 2.76× | 0.102 |
| 40–60 | 2.265 → 4.527 | 2.00× | 0.470 | 117.619 → 213.982 | 1.82× | 0.068 |
| 60–140 | 4.003 → 7.192 | 1.80× | 0.373 | 127.496 → 196.879 | 1.54× | 0.071 |
| 140–400 | 1.296 → 2.194 | 1.69× | 0.675 | 13.046 → 18.539 | 1.42× | 0.232 |

This is a raw-score-only mSV Poisson Fisher screen using MadGraph plus nominal backgrounds as the expected data and the nominal b/c/light templates as derivatives; the sigma column is `1/sqrt(I)`. It has no MC-stat nuisance, CvsLight cross-partition, or shared-jet covariance. GN2Flip has much smaller expected selected yields (2.1–6.4k versus 47.7–266k across these pT bins), so its larger Fisher values are a source-specific sensitivity result, not a transfer significance.

A coarse threshold scan of the raw `all/` parents tested exact score edges 2.5, 3.0, 3.5, 4.0, and 4.5. All 40 tagger/pT/threshold rows passed SumW and SumW2 closure for each configured source and nominal flavour projection. At 3.5, the Fisher values reproduce the earlier `ZLL_SF65_PARTITION_SCAN.csv` within floating-point precision. The table gives the sum of the four pT-cell profiled-information values divided by the corresponding inclusive sum, for one common threshold across pT:

| Tagger | 2.5 | 3.0 | 3.5 | 4.0 | 4.5 |
|---|---:|---:|---:|---:|---:|
| GN2v01 | 1.000 | 1.541 | 1.993 | 1.897 | 1.762 |
| GN2Flip | invalid at 20–40 | 1.890 | 1.794 | 1.677 | 1.596 |

For GN2v01, threshold 2.5 has no nominal support in its low child and reproduces the inclusive result. For GN2Flip, threshold 2.5 gives valid gains of 2.014, 1.604, and 1.543 in the last three pT cells, but the 20–40 cell has a non-zero nominal derivative in a zero expected bin and is rejected. The best valid per-cell thresholds are 3.5, 3.5, 3.5, and 4.0 for GN2v01, and 3.0, 2.5, 2.5, and 2.5 for GN2Flip. Thus 3.5 is the best common threshold in this screen for GN2v01; 3.0 is the best valid common threshold for GN2Flip. These remain Fisher screens with no MC-stat nuisance or shared-jet covariance.

The corrected common-pT truth table gives the following exclusive 65–0 efficiencies (nominal → alternative) across the four pT bins. These are interval yield divided by the sum of the six exhaustive PCBT intervals, using the configured Zll primary-plus-background composition:

| Tagger | Flavour | Nominal efficiency range | Alternative efficiency range |
|---|---|---:|---:|
| GN2v01 | light | 0.0201–0.0475% | 0.0186–0.0461% |
| GN2v01 | charm | 0.931–0.974% | 1.039–1.076% |
| GN2v01 | bottom | 56.6–70.4% | 57.4–70.9% |
| GN2Flip | light | 0.0100–0.0165% | 0.00875–0.0172% |
| GN2Flip | charm | 0.0556–0.0977% | 0.0654–0.1267% |
| GN2Flip | bottom | 0.939–2.795% | 0.999–2.809% |

The nominal 65–0 light purity by common pT is 0.535%, 0.367%, 0.435%, and 1.029% for GN2v01, versus 15.36%, 13.85%, 7.43%, and 5.61% for GN2Flip. Flip therefore trades a much smaller selected tail for substantially higher light purity. The direct-versus-Flip truth-SF ratios remain central-only because the stored products lack covariance for the same jets.

One standalone GN2Flip raw-GN2-only fit was run with free SFl65 and b/c fixed to canonical truth. It has status 0, covQual 3, EDM `1.81e-5`, and 55 floating parameters. Over native pT bins 20–50, 50–100, 100–150, 150–300, the fitted SFl65 values are `0.9544±0.1004`, `0.8710±0.0618`, `0.9090±0.1399`, and `1.1162±0.1884`; direct union truth values are `1.0102`, `0.8714`, `0.8948`, and `0.9351`. Fit-error-only pulls are `-0.555, -0.008, +0.101, +0.961` (RMS 0.557). This is one default-start closure fit, not a multistart or injected-SFl65 recovery.

The next standalone model applies a binary CvsLight 0.90 split at all five PCBT intervals and a raw nominal-GN2 `<3.5` / `>=3.5` split inside PCBT65's 65–0 tail. The first exact preflight used `invalid=separate` and correctly failed because it requested absent invalid-child histograms. The diagnostic settings now use the 16_10 production `omit_if_zero` policy; the projection code checks each omitted invalid category has exactly zero SumW and SumW2. Config generation then audited 1,344 exact histogram references, all passing.

This all-WP fit used rounded alternative-MC pseudo-data, with b/c fixed to canonical truth and light SFs free. XML and workspace totals both equal 10,768,262. The fit has status 0, covQual 3, EDM `2.49e-5`, and 83 floating parameters. For pT bins 20–50, 50–100, 100–150, 150–300, fitted SFl65 is `0.9619±0.1002`, `0.8611±0.0620`, `0.8790±0.1403`, and `1.0479±0.1890`, against direct union truth `1.0102`, `0.8714`, `0.8948`, and `0.9351`. Fit-error-only SFl65 pulls are `-0.481, -0.167, -0.113, +0.596` (RMS 0.396). The 16 normal-WP SFl pulls have RMS 0.869 and maximum absolute pull 1.998. This is one default-start rounded-MC closure fit, not an injection or multistart study.

The 3.0 GN2Flip threshold was then tested in the same all-WP model. Its nine Run 3 inputs were projected into a separate Postprocess output root; all files passed full ROOT and parent-closure validation, with 1,472 histograms and 400 closure checks per MC input. The new config audited 1,344 exact histogram references. Rounded MadGraph pseudo-data had matching XML and workspace totals of 10,768,262 (48 data references and 48 ROOT inputs). The fit has status 0, covQual 3, EDM `2.56e-5`, and 83 floating parameters.

| Native pT [GeV] | SFl65 fit at 3.0 | Pull | SFl65 fit at 3.5 | Pull |
|---|---:|---:|---:|---:|
| 20–50 | 0.9442 ± 0.0983 | -0.672 | 0.9619 ± 0.1002 | -0.481 |
| 50–100 | 0.8498 ± 0.0612 | -0.353 | 0.8611 ± 0.0620 | -0.167 |
| 100–150 | 0.8694 ± 0.1388 | -0.183 | 0.8790 ± 0.1403 | -0.113 |
| 150–300 | 1.0649 ± 0.1882 | +0.689 | 1.0479 ± 0.1890 | +0.596 |

The fit-error-only SFl65 pull RMS is 0.521 at 3.0 versus 0.396 at 3.5. The 3.0 tail errors are a median 0.988 of the 3.5 errors, while the 16 normal-WP pulls and uncertainties are unchanged at the quoted precision (pull RMS 0.8693 and maximum absolute pull 1.998). Thus the source-level Fisher gain at 3.0 does not improve this rounded-MC generator closure. Retain 3.5 as the tested GN2Flip reference threshold; keep 3.0 as a screened alternate, not a promoted model. This is one default-start fit and has no Flip injection or multistart validation.

These all-WP results support GN2Flip as a promising standalone tail candidate, but do not replace the current GN2v01 CvsLight-plus-HIER3 model: no current Flip×HIER3 joint templates were fitted, and the fits have no multistart or injected-SFl65 recovery. The available joint source has a raw b-discriminant, not a CvsB probability axis; no producer-backed CvsB or eta split is available. The direct-versus-Flip truth-SF ratios remain central-only because stored products lack covariance for the shared jets. No external SFl65 prior is justified, and SFl65 remains untied from SFl70.

## Common-pT topology and tagger check

`Postprocess/diagnostics/tagger_process_sf.py` receives explicit ttbar sample blocks rendered from its supplied settings. Its common-pT output has 288 truth rows, 72 direct/Flip transfer rows, and 144 process-transfer rows over four common pT bins, six exclusive PCBT intervals, three flavours, and the bLep/W probes. During this audit, its Zll pass/fail tuple was normalized to the same `(pass, fail, SumW2_pass, SumW2_fail)` order as the ttbar helper. The corrected `tagger_process_sf_points.csv` now satisfies `efficiency = pass/(pass+fail)` exactly for all 288 rows; the separately computed tagger and process SF transfer tables are byte-identical to the earlier outputs. All transfer values remain central-only because the stored products do not provide joint covariance for shared Zll jets, shared backgrounds, or topology ratios.

The configured 16_10 Sherpa and MadGraph `all/` paths are symlinks to the 1_10 ROOT files. The resolved sources contain `NOSYS/ZllCalibrationTaggerTruth` and `NOSYS/ZllCalibrationTaggerRawTruth` as seven-dimensional `THnSparse` parents. Their axes include probe pT, GN2Flip and GN2v01 PCBT ranks, and either CvsLight or raw GN2 score, plus SV mass, probability-status, and fit-flavour labels. These resolved parents do not include probe eta or a producer-validated q/g label, so they support this 1D common-pT comparison but not the higher-dimensional universality test.

For Zll GN2Flip/GN2v01 at PCBT interval 100-90, the four pT-bin transfer ranges are 0.9990–0.9997 (light), 1.0071–1.0166 (charm), and 1.0642–1.0771 (bottom). In the 65-0 interval the light transfer ranges from 0.825 to 1.243, consistent with the poor light support in this tail; it is not a transfer-significance test.

For the configured full-process ttbar Herwig-to-Pythia source pair (both `all/` paths resolve to 1_10) divided by the Zll MadGraph-to-Sherpa pair, the 100-90 central transfer spans 0.9969–0.9982 (bLep light), 1.0149–1.0269 (bLep charm), 0.9894–1.0387 (bLep bottom), 0.9980–0.9984 (W light), 1.0136–1.0280 (W charm), and 1.0442–1.1785 (W bottom). These are generator-pair and probe-dependent source ratios, not a pure topology transfer or a fit-level universality test. The fit-facing parents do not supply a validated common pT×eta×multiplicity sequence or producer-validated q/g class. The Powheg source has now passed full `NOSYS` normalization, 200-shard event production, final shard audit, merging, full Postprocess validation, and a standalone generator fit.

## Powheg+Pythia standalone generator fit

The comparison uses the selected MadGraph HIER3 fit from the common-objective multistart selection (SFl65 start 0.75) and the Powheg fit from the configured default SFl65 start 1.0. Both use the same Sherpa nominal model, backgrounds, GN2v01 CvsLight-plus-HIER3 regions, pT bins, and floated SFl parameters. Each fit has 81 floating parameters.

| Alternative MC | SFl65 start | `fit_status` | `covQual` | EDM | NLL |
|---|---:|---:|---:|---:|---:|
| MadGraph | 0.75 | 0 | 3 | 2.29e-5 | -41037.958 |
| Powheg+Pythia8 | 1.0 | 0 | 3 | 5.34e-5 | -60161.291 |

The table above contains only fit-status/NLL provenance. The old WP pull columns measured `(SFl - 1) / fitted error`, which is transfer from unity, not generator closure; those columns are removed from the decision report and replaced in the retained CSV by direct-truth pulls. No fit was rerun.

The corrected target is the canonical alternative/nominal direct truth SF from `config_tools.truth_reference`: exclusive PCBT intervals at WPs 90, 85, 77, and 70; the exact 70+65 interval union for the shared SFl65 parameter. The coordinate table contains 20 fitted light-SF values per generator (16 normal-WP and four SFl65), fit errors, direct truth and its independent MC statistical error, and closure pulls with and without that truth error.

| Alternative MC | Normal-WP 16-coordinate RMS, fit-only | Normal-WP RMS, fit+truth stat | WP90 RMS, fit-only / combined | WP85 RMS, fit-only / combined | WP77 RMS, fit-only / combined | WP70 RMS, fit-only / combined | SFl65 RMS, fit-only / combined | All-coordinate RMS, fit-only / combined | Max / median absolute fit-only pull |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MadGraph+Pythia8 | 0.916 | 0.686 | 0.810 / 0.618 | 1.167 / 0.765 | 0.875 / 0.649 | 0.758 / 0.702 | 2.791 / 2.759 | 1.493 / 1.378 | 4.008 / 0.954 |
| Powheg+Pythia8 | 2.880 | 2.325 | 3.833 / 2.979 | 3.785 / 3.108 | 1.934 / 1.652 | 0.643 / 0.597 | 2.609 / 2.587 | 2.828 / 2.379 | 5.939 / 2.468 |

**Observation:** MadGraph has no normal-WP coordinate above 2 in either pull convention. Its SFl65 fit-only pulls are +2.40, +2.83, +4.01, and +1.10 from low to high pT; the first three remain above 2 after adding direct-truth MC statistics. Powheg has a coherent positive residual at WP85 in all four pT bins, at WP90 in three bins after truth statistics are included, and at WP77 60–140 GeV. WP70 remains below 1 RMS. The largest Powheg fit-only pull is +5.94 at WP90 60–140 GeV. These per-coordinate pulls are diagnostics; they are not a global hypothesis test and ignore fit-coordinate correlations.

**Interpretation and decision:** at the tested likelihood and one selected fit per alternative, MadGraph closes substantially better than Powheg once the correct truth target is used. The prior unity-based result that Powheg was better is withdrawn. The Powheg normal-WP residual is not a common all-WP failure: it is concentrated at the 85/90 operating points, while 70 closes. Keep the current Zll architecture as the standalone reference, but do not describe it as generator robust across both alternatives. Do not redesign it from this fit comparison alone; the fixed-origin q/g/kinematic decomposition is the needed discriminator. Powheg has one fit start, so this comparison has no Powheg start-stability check. NLLs are recorded for provenance and are not compared across different alternative-MC samples.

The corrected coordinate and summary tables are `ZLL_POWHEG_MADGRAPH_DIRECT_TRUTH_CLOSURE.csv` and `ZLL_POWHEG_MADGRAPH_DIRECT_TRUTH_SUMMARY.csv`. `POWHEG_MADGRAPH_HIER3_SFL_PULLS.csv` and `POWHEG_MADGRAPH_HIER3_FIT_SUMMARY.csv` have also been updated to the same direct-truth values so their former unity-pull columns cannot be mistaken for closure.

`LIGHT_TOPOLOGY_UNIVERSALITY.csv` adds a descriptive U0/U1 comparison for GN2v01 light jets. U0 integrates the four common-pT bins with each source's own nominal spectrum. U1 applies the same pT weights to ttbar and Zll; for each probe those weights are the average of the two normalized nominal light-jet spectra. At PCBT 100-90, the bLep transfer is 0.997679 (U0) and 0.998080 (U1); the W transfer is 0.998385 and 0.998649. At 65-0, bLep is 1.057509 and 1.136309, while W is 0.882936 and 0.936164. pT equalization moves most intermediate-WP transfers closer to unity—for example, bLep 90-85 changes 1.101876→1.073284 and 77-70 changes 1.032839→0.998538—but it does not remove the tail dependence; the bLep tail transfer moves farther from unity. These are coarse four-bin central values with no shared-event or background covariance. U2 and U3 remain unavailable because the sparse source has no probe-eta or producer-validated q/g axis.

## Focused BNF and W-response screening

The fit-facing BNF source screen compares selected bLep bottom-candidate pT yields for corrected-Sherpa-hybrid → Pythia and full-Herwig → Pythia. It uses the four common pT bins and SumW2 shape GLS; it is not a true-parent or assignment-stage comparison and is not an exact likelihood fit.

| Source pair | B0 rate only χ²/dof (p) | B1 rate + tilt χ²/dof (p) | B2 rate + tilt + curvature χ²/dof (p) |
|---|---:|---:|---:|
| Corrected Sherpa → Pythia | 366.898/3 (`3.27e-79`) | 49.382/2 (`1.89e-11`) | 2.282/1 (`0.1309`) |
| Full Herwig → Pythia | 159.071/3 (`2.91e-34`) | 45.031/2 (`1.67e-10`) | 4.055/1 (`0.0440`) |

The separate historical `TTBAR_BNF_RESPONSE_SCREEN.csv` uses 7 October Sherpa→Powheg+Pythia selected bottom-flavour parent yields. Its B0/B1/B2 shape tests are 737.744/3, 102.948/2, and 4.574/1 (`p=0.0325` for B2), with B2 coefficients `beta=0.04781` and `gamma=0.02043`. Its projected SFb shifts use the 7 October K1 covariance derivative with truth-fixed SFl. This is historical source GLS evidence; the corrected-C2 fit-facing projection remains unavailable.

B0 and B1 fail both fit-facing source screens. B1 was nevertheless exact-fitted as the minimum rate-plus-tilt candidate. Its Sherpa pseudo-data/workspace checks passed (456 XML references, 456 ROOT files, and equal XML/workspace weighted totals of 1,939,946); the fit was healthy (status 0, covQual 3, EDM 6.26e-6), but direct-truth SFb RMS worsened to 1.927 from 1.122 for the retained BNF3 reference. Including independent truth statistics, SFb RMS was 1.569 versus 0.864. SFc RMS stayed at 1.082 versus 1.085, while the combined b/c RMS worsened to 1.563 from 1.103 fit-only and 1.296 from 0.906 with truth statistics. The median SFb fit error fell to 0.884 of baseline. The fitted rate and slope were 0.95890 ± 0.00314 and 0.04673 ± 0.00304; the largest BNF–SFb/SFc correlation was 0.8095, between the slope and SFb 65 at 20–40 GeV. The B1 Herwig workspace also passed XML/workspace closure, but all three minimizer strategies were invalid; the final EDM was 0.0007337 against the configured 0.0001 tolerance and no RooFitResult was written. Both B1 TREx commands exited with status 0, so the minimizer status and presence of RooFitResult—not the wrapper status—determine fit health.

The more flexible B2 candidate remains invalid on both sources. Seeded B2 pseudo-data and workspace validation passed for both: 456 XML references, 912 histograms, 868 populated cells, and equal XML/workspace weighted totals of 1,939,946. The corrected-Sherpa B2 fit produced a transient strategy-1 status-0 point that failed TREx EDM/covariance quality checks; strategies 2 and 3 were invalid. Its final EDM was 0.004059 against the configured 0.0001 tolerance, and no RooFitResult was written. The full-Herwig B2 fit failed all three strategies (strategy EDMs 0.000748, 0.030395, and 0.030306). An earlier unseeded Sherpa B2 attempt also failed. No BNF candidate passes the direct-truth closure and fit-health gates, so no BNF injection/recovery was run and the existing Sherpa BNF3 / Herwig BNF2 baselines remain.

The K0–K3 kinematic-standardisation product uses the aligned mc23e source subset (4,437 valid files) and does not establish an exact corrected-C2 likelihood projection. Its quantitative results are:

| Stage | Observation | Scope and limit |
|---|---|---|
| K0 raw selected-b yield | Pythia/reference transfer is 1.051, 1.050, 1.111, and 1.265 in 20–40, 40–60, 60–140, and 140–400 GeV | Selected b-flavour parent yields; the increasing high-pT transfer is descriptive |
| K1 pT standardisation | E1/E0 retention transfer is 0.8516; accepted-yield transfer moves from the unweighted 0.9135 to 0.9747, removing 70.8% of the accepted-yield discrepancy | Truth bLep pT standardisation; it improves accepted-yield agreement while a retention difference remains |
| K2 pT×|eta| standardisation | E1/E0 retention transfer is 0.8453; accepted-yield transfer is 0.9675 and removes 62.4% of the accepted-yield discrepancy | Sparse support: minimum source effective count 1.515 and maximum reweight 1.736 |
| K3 pT×|eta|×nJets | Pythia/Sherpa assignment ratios are 0.953, 0.982, 1.012, and 1.023 across the four pT bins; conditional tag ratios span 1.005–1.057 | Selected-sample assignment/tag response after common-support reweighting; not parent acceptance |

**Interpretation:** pT standardisation removes much of the selected-yield discrepancy, while K3 leaves modest assignment and conditional-tag differences. This is compatible with a parent-population/acceptance contribution and a smaller selected-response contribution. The standardisation is a source-level diagnostic, so it does not establish which direction a corrected-C2 fit can constrain. No assignment nuisance is justified from these stages alone.

The W decomposition separates tag-state fractions from conditional mSV shape in the pTSplits oracle. Tag-state-only replacement reduces the residual by 17.445% for Sherpa and 46.956% for Herwig; conditional-mSV-shape-only replacement reduces it by 91.444% and 95.856%; replacing both closes the oracle by construction. The separate source-level profile screen finds that existing SF and W-rate directions absorb 12.184% of Sherpa and 57.353% of Herwig W-B residuals; adding SFc absorbs only another 1.176% and 1.466% of the no-SFc residual. The maximum partial SFc correlations are 0.071 and 0.054, with maximum SFc error inflations 1.0025 and 1.0015. These are diagonal Sumw2 Fisher screens without backgrounds, gamma-stat terms, or full-fit covariance; common support is 377/1,140 Sherpa and 519/1,140 Herwig states.

An earlier one-sided W conditional-mSV endpoint was rejected at preflight. In `CL_ENHANCED_PCBT90_PCBT90_2040_2040`, it removed a nominally positive mSV bin (0.02734 → 0), which would invoke TREx's silent floor; that endpoint was not fit. The later common-support construction described below is separate: it retains unsupported nominal bins, preserves the alternative pair totals and nominal Sumw2, and has been exact-fit for Sherpa and Herwig. Keep fixed/shared `lcl` as the production reference while that common-support candidate remains unpromoted pending event-linked W-match decomposition.

### Truth-role input status and smoke evidence

The earlier statement that the target truth-ID inputs lacked `jet_PartonTruthLabelID` is superseded by the 17 October `1LS_MCMC` schema audit. Four representative raw DAOD files were inspected. The PP8, Herwig, and Sherpa samples contain direct `jet_PartonTruthLabelID` and `jet_TruthFlavour` branches plus all six scalar top-role match indices and candidate counts. The role-index/count sanity checks and jet-vector alignment checks passed; `-1` remains an unavailable index and is not assigned a flavour. Unique top-b role matches agree strongly with `PartonTruthLabelID`/`TruthFlavour == 5`.

The maintained matcher now uses the complete six-role scalar schema for supported top-pair samples, rejects a partial schema, and retains vector matching when that schema is present. It was rebuilt under `/data/leet/FF/campaign_outputs/topology_qg_17_10/custom_build_truth_roles_20261017` and installed to `/data/leet/FF/campaign_outputs/topology_qg_17_10/custom_install_truth_roles_20261017`. One-file mc23a FastFrames smokes then completed for PP8 DSID 601229, Herwig DSID 601414, and Sherpa DSID 700809. The electron-channel bLep stage outputs contain nonzero parent, pretag, and selected entries:

| Sample | Parent entries | Pretag entries | Selected entries | Selected correct leptonic-b sumW fraction | Selected W-daughter sumW fraction | Selected ambiguous sumW fraction |
|---|---:|---:|---:|---:|---:|---:|
| PP8 | 59,233 | 13,416 | 4,391 | 51.5% | 11.0% | 30.1% |
| Herwig | 19,907 | 4,394 | 1,389 | 46.5% | 10.0% | 35.6% |
| Sherpa | 28,009 | 5,130 | 1,699 | 48.2% | 20.9% | 23.8% |

The origin fractions are weighted sums within each single-file smoke, using origin codes 0 (correct leptonic-top b), 2 (W daughter), and 6 (ambiguous); the other origin codes make up the remainder. They show that selected bLep candidates include sizeable non-leptonic or ambiguous truth assignments, with a larger W-daughter fraction in this Sherpa file. This is an observation for the sampled files, not a full-sample generator transfer or a causal BNF result.

The event-linked W smoke reads 2,936 PP8, 894 Herwig, and 908 Sherpa selected-pair events. The event-cluster weighted match-class probabilities close to unity:

| Sample | 2W | 1W | 0W | Both top sides ambiguous | Nonunique match ambiguous |
|---|---:|---:|---:|---:|---:|
| PP8 | 64.16% | 27.65% | 5.33% | 2.69% | 0.18% |
| Herwig | 55.15% | 31.40% | 10.36% | 2.72% | 0.38% |
| Sherpa | 60.48% | 30.42% | 3.86% | 5.08% | 0.17% |

The same ntuples provide conditional PCBT-rank and mSV-bin tables, and the summarizer checks the pair, tag, and mSV partitions for closure. Their conditional cells are sparse at this scope. The figures above use one mc23a input file per generator and establish matcher operation on those files; they do not establish a full-sample matching transfer.

#### Direct truth-parent pT and match-side follow-up

The raw MCMC `reco` trees also contain the after-FSR truth b pT/eta fields and both W daughters' PDG IDs. Over all entries in the three exact smoke files, the W IDs classify every event as exactly one hadronic and one leptonic top: PP8 has 29,580 top-leptonic and 29,653 antitop-leptonic events; Herwig has 9,973 and 9,934; this Sherpa DSID 700809 file has 28,009 antitop-leptonic events. Truth b pT/eta are finite in every event and pT is positive. The pT input is MeV and the new FastFrames output is GeV.

The old `parton_truth_lep_b_index_NOSYS` infers the leptonic side from which W daughters have matched reco jets. That inference is incomplete for events with no W match or matches on both sides, and it can select a different valid b index. The new direct-side `parton_truth_lep_b_match_index_NOSYS` instead selects role 0 or 3 from the W daughter PDG IDs and checks that role's six-role match count/index pair. In these smokes, the old index is unavailable while the direct index is unique in 3,588 PP8, 2,608 Herwig, and 1,777 Sherpa events; the old index is present without a direct unique leptonic-b match in 12, 10, and 10 events; and both are valid but disagree in 51, 73, and 39 events. These are direct index comparisons, not an estimate of a fit shift.

The rebuilt `TtbarBlepStageStudy` now writes both direct truth b pT/eta and the distinct matched-reco-jet pT. Its event ntuples retain the direct leptonic side and match index, six-role counts, raw and fit-category bLep truth flavour, selection flags, good-jet multiplicity, and event weights. The stage summary uses the following explicit definitions: truth-b fiducial means after-FSR truth pT ≥20 GeV and |eta|<2.5; reconstructed means at least one direct-side truth-jet match; correct assignment means a unique match whose index equals the HyPER bLep index; selected probe means the standard electron or muon pretag selection, the existing bHad 65 tag, and a valid bLep candidate. This is a one-file mc23a smoke per source, not a full-sample rate comparison.

| Sample | Input events | Truth-b fiducial / parent | Reco matched / fiducial | Unique / matched | Correct bLep / unique | Selected probe / parent | Selected probe truth l/c/b |
|---|---:|---:|---:|---:|---:|---:|---:|
| PP8 | 59,233 | 87.05% | 94.75% | 99.96% | 61.37% | 15.79% | 36.99% / 4.34% / 58.66% |
| Herwig | 19,907 | 87.05% | 94.22% | 99.95% | 59.87% | 14.54% | 38.86% / 4.74% / 56.40% |
| Sherpa 700809 | 28,009 | 92.54% | 86.63% | 99.54% | 56.98% | 16.67% | 39.85% / 8.98% / 51.16% |

Fractions use within-source weighted sums; the table's last column is conditional on a selected bLep probe. The selected raw truth labels in these files are all 0/4/5, with no other category. The conditional reco-match ratio relative to PP8 is 0.726, 0.886, 0.942, and 0.987 for Sherpa in truth pT bins 20–40, 40–60, 60–140, and 140–400 GeV; Herwig is 0.985, 0.994, 0.998, and 0.998. Conditional correct-assignment ratios are closer to unity than Sherpa's 20–40 reco-match ratio. This locates a possible source-level reconstruction difference before assignment; it does not show that this difference causes the fitted SFb residual.

The existing origin diagnostic is also side-inference dependent: among selected probes, `jet_bLep_top_origin_NOSYS == 0` misses direct-index-correct assignments in 246/9,233 PP8, 152/2,893 Herwig, and 96/3,247 Sherpa events; false positives are 1, 0, and 0. The direct event-stage result uses index equality rather than that origin code. No rate, assignment, or wrong-object counterfactual was evaluated on these one-file inputs, and no nuisance is promoted.

The exact Rucio source status audit refreshed at 17:59 UTC on 17 October found
all 12 intended CNF_1LS_MCMC_7d7cf1c_output containers still open and
AVAILABLE, with 34 child DIDs across the twelve containers. The timestamped
snapshot is ../2026-10-17-topology-qg/results/ttbar_source_status_20261017_1759UTC.csv;
the current mirror is ../2026-10-17-topology-qg/results/ttbar_source_status_20261017.csv
and the external record is
/data/leet/FF/campaign_outputs/topology_qg_17_10/audit/ttbar_source_status.csv.
All three copies were verified byte-identical. An exact list-content snapshot
at 14:15 UTC contained 4,188 ROOT file DIDs, 255,236,755 input events, and
330,477,185,872 bytes; every DID had nonzero events, size, GUID/checksum
metadata, and an available WAN replica. All twelve DSID×campaign cells were
populated. The frozen records are
/data/leet/FF/campaign_outputs/topology_qg_17_10/audit/ttbar_files_open_snapshot_20261017_1415UTC.csv
and
/data/leet/FF/campaign_outputs/topology_qg_17_10/inputs/ttbar_filelist_open_snapshot_20261017_1415UTC.txt.
They capture the open-source snapshot only. The older audit/ttbar_files.csv
remains a 64-file snapshot and must not be treated as the completed production
inventory; the closed-source catalog gate still refuses to replace it while
any parent is open.

The 17:58 UTC PanDA run/finished queries listed ten target MCMC tasks active:
four with task status running and six pending; two other target tasks are
done. Progress ranges from 31% to 99%; all twelve reported zero failed output
files. The 17:57 UTC Condor snapshot showed 342 Zll_QG jobs, all with JobStatus 2:
337 Sherpa and five MadGraph jobs.

The 17:59 UTC inventory contained 434 weighted shards (200 Powheg, 198
MadGraph, and 36 Sherpa) and 421 unit-weight shards (200 Powheg, 197 MadGraph,
and 24 Sherpa). Powheg had all 200 matched indices, MadGraph had 196, and
Sherpa had 18. MadGraph weighted-only indices were 128 and 139; count-only
index 105 remained. Sherpa weighted-only indices were 2, 7, 14, 22, 52, 55,
64, 71, 81, 84, 107, 114, 164, 177, 179, 185, 193, and 197; count-only
indices 48, 59, 70, 117, 154, and 186 remained. All 855 indexed files were
nonzero. The snapshot is
../2026-10-17-topology-qg/results/ZLL_QG_LIVE_SHARD_AUDIT_20261017_1759UTC.csv.

The 17:59 UTC cumulative strict pair audit passed all 414 currently matched
pairs: 200 Powheg, 196 MadGraph, and 18 Sherpa. The 386 earlier validated
pairs remain unchanged. Eleven additional MadGraph pairs (indices 29, 49, 95,
99, 110, 141, 145, 159, 160, 164, and 189) and seventeen Sherpa pairs
(indices 3, 4, 9, 16, 32, 33, 40, 54, 74, 82, 108, 111, 129, 147, 153, 168,
and 195) passed ROOT class/axis, finite SumW/SumW2, count-integrality/closure,
entry-total, and parton-origin checks. Sherpa index 11 was revalidated at
17:27 UTC and remains part of the earlier baseline. Detail records are in
../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1720UTC.csv,
../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1724UTC.csv,
../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1727UTC.csv,
../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1729UTC.csv,
../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1730UTC.csv,
../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1733UTC.csv,
../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1734UTC.csv,
../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1735UTC.csv,
../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1736UTC.csv,
../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1737UTC.csv,
../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1740UTC.csv,
../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1742UTC.csv,
../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1749UTC.csv,
../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1750UTC.csv,
../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1751UTC.csv,
../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1755UTC.csv,
../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1756UTC.csv,
../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1758UTC.csv,
and ../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1759UTC.csv.
The passing pairs contain 25,052,013 Powheg, 104,327,658 MadGraph, and
30,970,176 Sherpa raw probes (160,349,847 total). The single-shard repair
(Condor cluster 3572322) completed normally. Its count parent passed against
the weighted Powheg index 28 with 125,744 selected entries and 981 populated
count cells. The validated replacement is now the canonical count shard; the
original failed file is preserved under
/data/leet/FF/campaign_outputs/topology_qg_17_10/retries/powheg_count_shard28_repair/original_bad/.
The production merge remains gated.

A bounded ttbar preflight then ran FastFrames on one exact median-index source
file per DSID×campaign cell from the 14:15 snapshot. The config is
`../2026-10-17-topology-qg/configs/ttbar_qg_open_snapshot_preflight_20261017_1415UTC.yml`;
the exact ntuple manifest is
`../2026-10-17-topology-qg/inputs/ttbar_open_snapshot_preflight_20261017_1415UTC.csv`.
FastFrames completed all twelve cells. The existing adapter scanned 28,263
selected events and filled 56,526 W probes; it found zero out-of-axis probes,
nonzero valid-rank light probes in every source cell, and no channel, event,
W-index, selected-mask, jet-vector, or event-weight consistency errors. The
three weighted and unit-count outputs are finite, nonempty six-dimensional
`THnSparse` parents under
`/data/leet/FF/campaign_outputs/topology_qg_17_10/open_snapshot_preflight_20261017_1415UTC/aggregate_preflight/`.
This establishes file access, schema compatibility, and adapter operation on
the open snapshot. One input per cell does not establish a generator transfer,
truth-topology universality, or a model-selection result.

The selected Qmul replica for Sherpa 700809 mc23e stalled during remote
reading. FastFrames completed that cell using the alternate FAX replica after
its copied input passed the Rucio Adler32 check (`7a6e140f`). The incomplete
121 KB output from the stalled attempt was excluded from the manifest and
removed. No duplicate PanDA or Condor production was submitted. The upstream
DAOD jobs remain active, so full-sample truth-parent, assignment/wrong-object,
generator-complete W-matching/conditional-response, and higher-dimensional
topology-universality results remain unavailable. No combined shared-SF fit is
supported.

The exact missing truth-ID inputs are the twelve open `CNF_1LS_MCMC_7d7cf1c_output`
containers listed in `../2026-10-17-topology-qg/results/ttbar_source_status_20261017_1759UTC.csv`
(four DSIDs across mc23a/d/e; 34 child DIDs total). Once those inputs close and
the exact file lists are validated, the minimum follow-up is to run the existing
truth-role adapter over the full samples, produce the bLep parent/reconstruction/
assignment/selected-flavour stages and rate/assignment/wrong-object oracles,
and repeat W conditional-response measurements by 2W/1W/0W on event-linked
fit-template inputs. In parallel, finish the existing Zll q/g jobs to 200
matched weighted/count pairs for each generator, then compare fixed-origin
transfers on the common pT×|eta| grid and six exclusive PCBT intervals. Those
results determine whether the BNF and W hypotheses have a supported physical
interpretation and whether a shared-SF fit is justified; no duplicate truth-ID
production is needed.

Exact JEDI task IDs and file counters from direct PanDA run/finished queries at
17:58 UTC:

| Generator | DSID | Campaign | JEDI task ID | Task status | Files done / failed / total |
|---|---:|---|---:|---|---:|
| PP8 | 601229 | mc23a | 53115227 | running | 3,988 / 0 / 4,018 |
| PP8 | 601229 | mc23d | 53115224 | pending | 434 / 0 / 844 |
| PP8 | 601229 | mc23e | 53115228 | running | 3,603 / 0 / 4,692 |
| Herwig | 601414 | mc23a | 53115238 | done | 2,981 / 0 / 2,981 |
| Herwig | 601414 | mc23d | 53115236 | done | 857 / 0 / 857 |
| Herwig | 601414 | mc23e | 53115240 | pending | 1,837 / 0 / 1,874 |
| Sherpa | 700809 | mc23a | 53115256 | pending | 803 / 0 / 978 |
| Sherpa | 700809 | mc23d | 53115254 | pending | 191 / 0 / 441 |
| Sherpa | 700809 | mc23e | 53115257 | pending | 2,851 / 0 / 3,711 |
| Sherpa | 700810 | mc23a | 53115260 | pending | 301 / 0 / 977 |
| Sherpa | 700810 | mc23d | 53115259 | running | 485 / 0 / 566 |
| Sherpa | 700810 | mc23e | 53115263 | running | 2,783 / 0 / 3,540 |

## Current standalone model decision

| Topology / effect | Current decision | Remaining limit |
|---|---|---|
| ttbar b-side | Retain corrected Sherpa C2 BNF3 and full-process Herwig BNF2; no added assignment nuisance | B1 is healthy for Sherpa but worsens direct-truth SFb closure; Herwig B1 and both B2 candidates have no valid RooFitResult. The new truth-role results cover one file per generator and do not yet provide a full corrected-C2 projection |
| ttbar W probe | Keep fixed/shared `lcl` as the production reference; retain the common-support conditional-mSV model as an unpromoted Sherpa/Herwig exact-fit candidate | Both generators pass separate and joint Asimov recovery with stable errors, but full 2W/1W/0W truth inputs are needed to distinguish conditional response from the observed reconstruction/matching transfer |
| ttbar A90/X90 | AX0 | AX1 ordered-W response overcorrects the event-linked K1 transfer |
| Zll normal WPs | Retain the GN2v01 CvsLight-plus-HIER3 reference as the standalone model; do not claim generator robustness across MadGraph and Powheg | MadGraph normal-WP direct-truth RMS is 0.916 fit-only; Powheg is 2.880, concentrated at WP85/90. Fixed-origin q/g/kinematic decomposition is still required before deciding whether the model needs a change. |
| Zll 65-0 | Keep the GN2v01 HIER3 reference; retain GN2Flip CvsLight-plus-raw-GN2 at 3.5 as a diagnostic alternate | The 3.0 Flip threshold has more source-level Fisher information but worse tail pull RMS (0.521 vs 0.396); neither Flip threshold has multistart or injection, and no Flip×HIER3 templates or shared-jet covariance are available |
| Shared-SF universality | Not established | Only 1D common-pT central checks and single-file ttbar truth-role smokes are available. The Zll q/g production is running; all 12 ttbar `1LS_MCMC` containers remain open, so no fit-level pT×eta/q/g universality result is available |

## Evidence and inference

| Category | Finding |
|---|---|
| Observation | The maintained ttbar fits are healthy; the corrected Sherpa and Herwig source comparisons support different b-side bridge choices. The B1 Sherpa exact fit is healthy but its SFb direct-truth RMS is 1.927 and the combined b/c RMS is 1.563; the B1 Herwig fit has no valid RooFitResult after three invalid strategies. B2 also has no valid exact-fit result for either source. The common-support W model fits both generators with status 0/covQual 3: `alpha=+0.986±0.050` for corrected Sherpa and `+0.778±0.062` for Herwig. Fit-error-only direct-truth b/c/combined RMS changes from `1.122/1.085/1.103` to `1.114/1.042/1.079` for Sherpa and from `1.026/1.743/1.430` to `1.103/0.565/0.877` for Herwig. Both workspaces pass separate and joint 868-bin Asimov recovery, with all injected-coordinate pulls below `0.060σ`, max other-SF pull below `0.020σ`, and covariance quality 3. The six-role truth matcher and the new direct-side truth-pT/match variables build and run on one-file PP8, Herwig, and Sherpa smokes. In those files, truth-b reconstruction after the explicit fiducial cut is 94.75%, 94.22%, and 86.63%, while correct HyPER assignment after a unique match is 61.37%, 59.87%, and 56.98%; selected probe truth composition is nonzero in b/c/light. The prior W-pair 2W probabilities are 55.1–64.2%. Direct W-decay IDs also expose old match-side inference disagreements and selected-origin false negatives. All 12 full-sample ttbar Rucio containers remain open. TREx Asimov injections recover SFl65 from all-1.0 starts but with about 0.32 fit uncertainty. The Zll common-workspace 3-start selector returns healthy fits and a maximum same-objective spread of `1.25e-5`; its selected 0.75 start differs by at most `3.29e-4` across saved parameters. The corrected Zll comparison gives normal-WP direct-truth RMS 0.916 for MadGraph and 2.880 for Powheg (fit-error-only). GN2Flip all-WP fits at 3.5 and 3.0 both have status 0/covQual 3; the 3.0 run has matching XML/workspace totals and SFl65 pull RMS 0.521. |
| Interpretation | The B1 exact fit shows that a healthy minimum is insufficient: it worsens direct-truth SFb closure and remains inconsistent with the four-bin source transfer screen; the Herwig fit is numerically invalid. B2 improves the Sherpa source-only shape screen but cannot produce valid fit results. Neither smooth candidate supports a common, identifiable replacement, and no injection/recovery or nuisance promotion is warranted. The K1/K2/K3 and one-file truth-stage pattern still makes parent-population/acceptance the leading BNF mechanism hypothesis, but does not determine a corrected-C2 likelihood direction. The event-linked A90/X90 screen disfavors AX1. The W conditional-mSV nuisance passes the exact fit, uncertainty, local identifiability, and separate/joint recovery checks in both generators; it modestly improves Sherpa closure and strongly improves Herwig SFc closure without inflating errors. However, the process-level W-match screen shows a generator difference in the 2W fraction, while the conditional tag/mSV distances within fixed match/flavour strata are small. Treat the fitted mSV coordinate as a viable response direction, not yet the established physical origin; keep it unpromoted pending event-linked fit-template inputs by 2W/1W/0W category. The new direct b truth shows a reconstruction-efficiency difference in these selected files, while the direct assignment ratios are closer; this is not a causal or fit-profiled BNF result. The older side-inferred origin diagnostic is incomplete for those files, so the event-stage result uses direct W decay IDs and index equality. Single-file support cannot establish that either difference explains fitted SFb transfer. The corrected Zll result is generator dependent at the tested level, with the Powheg residual concentrated at WP85/90; the pending fixed-origin decomposition is needed to distinguish source composition from conditional response. The 3.0 Flip edge increases source-level Fisher information, but gives slightly worse generator closure at nearly unchanged uncertainties. The 0.75-start NLL edge is numerically negligible and does not imply a distinct minimum. |
| Hypothesis | The K1/K2/K3 pattern makes a parent-population or acceptance contribution the leading BNF mechanism hypothesis; the one-file truth-role differences leave assignment as a possible contributor. Test both on the completed truth-ID grid and require an identifiable exact fit before promoting a shared model. Separately, GN2Flip's raw score may improve light sensitivity in the 65–0 tail; confirm that in a matched joint-template fit with multistart and injected-SFl65 recovery, including MC-stat and shared-jet effects. |
| Conclusion | Keep the tested standalone ttbar baseline and current GN2v01 CvsLight-plus-HIER3 Zll reference pending source-level diagnosis. Do not promote B1 or B2. The W conditional-mSV candidate passes separate/joint Asimov recovery and independent Herwig exact-fit checks, but remains unpromoted because the event-linked W matching evidence leaves the physical level unresolved; retain fixed/shared `lcl` as the production reference. Keep GN2Flip at 3.5 as a diagnostic alternate; do not promote 3.0, add an SFl65 prior, or run the final shared-SF fit until the tail, fixed-origin generator comparison, and higher-dimensional universality inputs are resolved. The truth-role smoke confirms that the matcher and stage observables operate on the sampled files; full-sample transfer decisions remain gated by the open Rucio containers. |

No final shared-SF ttbar+Zll fit or configuration refactor is supported by this evidence. The standalone ttbar baseline and Zll CvsLight-plus-HIER3 architecture remain the references, but the Zll direct-truth result is not generator robust across the tested Powheg and MadGraph alternatives. The fixed/shared-`lcl` W-probe model remains the production reference; the exact common-support conditional-mSV candidate passes fit and injection gates for Sherpa and Herwig but remains unpromoted until event-linked fit-template W-match categories distinguish a tagging response from reconstruction transfer. GN2Flip has a promising but incomplete tail closure. Higher-dimensional fixed-origin universality remains untested because the Zll q/g production is still active and the complete ttbar truth-ID DAOD inventories remain open upstream.

## Source products

- `FIT_MANIFEST.csv`
- `TTBAR_MODEL_COMPARISON.csv`
- `WPROBE_COMPOSITION_FITS.csv`
- `TTBAR_WPAIR_FLAVOUR_TRANSFER.csv`
- `TTBAR_BLEP_STAGE_TRANSFER.csv`, `TTBAR_WPAIR_MATCHING_TRANSFER.csv`, `TTBAR_WPROBE_CONDITIONAL_SHAPE.csv`, and `TTBAR_WPROBE_RAW_GN2_PARTITION_AUDIT.csv`
- `TTBAR_WPROBE_ORACLE_BINS.csv` and `TTBAR_WPROBE_ORACLE_SUMMARY.csv`
- `TTBAR_HERWIG_WPAIR_FLAVOUR_TRANSFER.csv` and `TTBAR_HERWIG_WPROBE_ORACLE_SUMMARY.csv`
- `ZLL_MODEL_COMPARISON.csv`
- `ZLL_FIT_START_SENSITIVITY.csv`
- `ZLL_INJECTION_RECOVERY.csv` and `ZLL_INJECTION_RECOVERY_SUMMARY.csv`
- `ZLL_NORMAL_WP_INJECTION.csv` and `ZLL_NORMAL_WP_INJECTION_SUMMARY.csv` (source output for the normal-WP-only recovery)
- `ZLL_MULTISTART_SUMMARY.csv` and `ZLL_MULTISTART_PRODUCTION_STRATEGY.csv`
- `ZLL_HIER3_FLAVOUR_INFORMATION.csv` and `ZLL_SF65_CORRELATIONS.csv`
- `ZLL_SF65_PARTITION_SCAN.csv`, `ZLL_SF65_RAW_GN2_THRESHOLD_SCAN.csv`, `ZLL_GN2FLIP_RAW_ONLY_FIT.csv`, `ZLL_GN2FLIP_ALLWP_FIT.csv`, and `ZLL_GN2FLIP_ALLWP_RAWGN2_3P0_FIT.csv`
- `ZLL_REFERENCE_INPUT_EQUIVALENCE.csv` and `ZLL_INPUT_CAPABILITY.csv`
- `tools/run_zll_sfl65_start_check.py`, `tools/evaluate_zll_start_minima.py`, and `fits/zll_sherpa_madgraph_cvslall_hier3_sf65_start_0p75/` (operational third non-truth start and common-objective selector inputs/results)
- `../2026-10-16-new-ntuples-topology/INPUT_AUDIT.md` and `/data/leet/ntuples/sim_cali_ttbarSL_Zjets/sample_manifest.csv` (preproduction Powheg source coverage and representative input schema)
- `inputs/powheg_2loszl/{files.csv,filelist.txt,pfns.txt,sum_of_weights.txt,official_schema_subset.sumweights.txt,official_schema_subset.filelist.txt,retry_159_replica_filelist.txt}`, `results/POWHEG_INPUT_SCHEMA.csv`, `results/POWHEG_NOSYS_PER_FILE.csv`, `results/POWHEG_SUMWEIGHTS_AUDIT.json`, `results/POWHEG_INITIAL_SHARD_AUDIT.json`, `results/POWHEG_RETRY_159_REPLICA_INPUTS.csv`, and `results/POWHEG_FINAL_SHARD_AUDIT.csv/.json` (catalog, normalization, retry provenance, and final 200-shard schema/closure audit)
- `results/POWHEG_MADGRAPH_HIER3_FIT_SUMMARY.csv` and `results/POWHEG_MADGRAPH_HIER3_SFL_PULLS.csv` (standalone fit diagnostics and all fitted SFl values, uncertainties, and pulls)
- `configs/ZllCalibrationGN2NominalPowheg.yml`, `configs/ZllCalibrationGN2NominalPowhegSmoke.yml`, `configs/batch_powheg_2loszl.yml`, `logs/powheg_nominal_smoke.log`, and `/home/leet/FF/BatchSubmission_1792203091/log/runFF.3570464.log` (six-file parent smoke and full-production Condor submission)
- `/home/leet/FF/output_histograms_sim_cali_Zll_Powheg_16_10/` (shared NFS destination for all 200 audited production shards)
- `logs/zll_powheg_2loszl_one_file_smoke.log` and `/tmp/zll_powheg_smoke_20261016/{ZllCalibration.yml,filelist.txt,sum_of_weights.txt}` (isolated DSID 601189, one-file FastFrames smoke; sumweights succeeded, histogram production failed on missing GN2Flip probability inputs)
- `LIGHT_TOPOLOGY_UNIVERSALITY.csv` (four-bin central U0/U1 pT comparison; U2/U3 inputs unavailable)
- `TTBAR_BNF_RESPONSE_SCREEN.csv` (historical Sherpa→Powheg selected-bottom source GLS and 7 October K1 covariance projection), `TTBAR_BNF_FIT_PAIR_SOURCE_SCREEN.csv`, `TTBAR_BNF_KINEMATIC_STANDARDISATION.csv`, `TTBAR_W_CONDITIONAL_RESPONSE_DECOMPOSITION.csv`, and `TTBAR_W_RESPONSE_PROFILE_SCREEN.csv` (source-level screens; the historical K1 projection is not a corrected-C2 fit result)
- `TTBAR_BNF_PHYSICAL_MODEL_COMPARISON.csv`; B1 settings are `settings/matched_ttbar_ladder/ttbar_sherpa_pythia_bnf_rate_tilt_lcl.ini` and `settings/ttbar_herwig_pythia_bnf_rate_tilt_lcl.ini`, with generated B1 configs and fit results under `/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/ttbar_{sherpa,herwig}_pythia_bnf_rate_tilt_lcl/trex/`. Sherpa has a valid RooFitResult; Herwig has no RooFitResult. The corresponding `generate_bnf_b1_{sherpa,herwig}.log`, `ttbar_{sherpa,herwig}_bnf_b1_{h,w,f}.log`, and Sherpa pseudo-data log are under `results/logs/`.
- The B2 settings remain `settings/matched_ttbar_ladder/ttbar_sherpa_pythia_bnf_rate_tilt_curvature_lcl.ini` and `settings/ttbar_herwig_pythia_bnf_rate_tilt_curvature_lcl.ini`; `results/logs/ttbar_{sherpa,herwig}_bnf_b2_seeded_{h,f,w,pseudodata,validate}.log` document the failed fits and the B2 output trees contain no valid RooFitResult.
- `tools/prepare_w_conditional_msv_profile.py` (default Sherpa and `--study herwig`), `results/TTBAR_W_RESPONSE_COMMON_SUPPORT_MASK.csv`, `results/TTBAR_W_RESPONSE_HERWIG_COMMON_SUPPORT_MASK.csv`, `results/logs/ttbar_sherpa_wconditional_common_support_{h,w,f}.log`, and `results/logs/ttbar_herwig_wconditional_common_support_{exact,prepare}.log`; exact Sherpa and Herwig configs, workspaces, and fit ROOTs are under `/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/ttbar_{sherpa_pythia_bnf3_lcl,herwig_pythia_bnf2_lcl}_wconditional_msv_common_support_exact/trex/` (both h/w/f complete; both RooFitResults status 0/covQual 3)
- `tools/run_w_response_injection_recovery.py` (default Sherpa, `--study herwig`), `TTBAR_W_RESPONSE_INJECTION_RECOVERY{,_PARAMETERS}.csv/.root`, `TTBAR_W_RESPONSE_HERWIG_INJECTION_RECOVERY{,_PARAMETERS}.csv/.root`, and `results/logs/ttbar_{sherpa,herwig}_w_response_injection_recovery.log` (separate response, separate SFc, and joint injections for both exact workspaces; all fits status 0/covQual 3)
- `../2026-10-17-topology-qg/tools/summarize_ttbar_wpair_smoke.py`, `../2026-10-17-topology-qg/inputs/ttbar_qg_truth_roles_smoke_ntuple_sources.csv`, the `smoke_ttbar_qg_truth_roles_{pp8,herwig,sherpa}.yml` configs, and `../2026-10-17-topology-qg/results/ttbar_truth_roles_smoke/TTBAR_WPAIR_{MATCHING,TAG_RESPONSE,MSV_SHAPE}_SMOKE.csv` (single mc23a file per generator; matcher and partition-closure smoke)
- `../2026-10-17-topology-qg/configs/ttbar_blep_truth_stage_smoke_{pp8,herwig,sherpa}.yml` and `/data/leet/FF/campaign_outputs/topology_qg_17_10/truth_roles_smoke/blep_stage/` (electron-channel single-file bLep parent, pretag, and selected stage histograms)
- `../2026-10-17-topology-qg/tools/summarize_ttbar_blep_truth_stages.py`, `../2026-10-17-topology-qg/inputs/ttbar_blep_truth_stage_smoke_ntuple_sources.csv`, `../2026-10-17-topology-qg/results/ttbar_truth_roles_smoke/TTBAR_BLEP_STAGE_TRANSFER_SMOKE.csv`, and `/data/leet/FF/campaign_outputs/topology_qg_17_10/truth_roles_smoke/blep_stage_truth_parent/` (direct truth b pT/eta, match index, event-level parent→reconstruction→assignment→selected-flavour stage smoke, single file per generator)
- `/data/leet/FF/campaign_outputs/topology_qg_17_10/truth_roles_smoke/logs/blep_stage_{pp8,herwig,sherpa}.log`, `/data/leet/FF/campaign_outputs/topology_qg_17_10/truth_roles_smoke_w_response/logs/`, and the truth-role ntuples listed in `../2026-10-17-topology-qg/inputs/ttbar_qg_truth_roles_smoke_ntuple_sources.csv`
- `/data/leet/FF/campaign_outputs/topology_qg_17_10/custom_build_truth_roles_20261017/` and `/data/leet/FF/campaign_outputs/topology_qg_17_10/custom_install_truth_roles_20261017/` (six-role matcher build) and `/data/leet/FF/campaign_outputs/topology_qg_17_10/custom_build_truth_parent_20261017/` plus `/data/leet/FF/campaign_outputs/topology_qg_17_10/custom_install_truth_parent_20261017/` (direct truth-parent pT/eta and leptonic-b match-index build)
- `/data/leet/FF/campaign_outputs/topology_qg_17_10/audit/ttbar_files.csv` (stale 64-file catalogue), `/data/leet/FF/campaign_outputs/topology_qg_17_10/audit/ttbar_files_open_snapshot_20261017_1415UTC.csv` and `/data/leet/FF/campaign_outputs/topology_qg_17_10/inputs/ttbar_filelist_open_snapshot_20261017_1415UTC.txt` (frozen 4,188-file open-source snapshot), and `/data/leet/FF/campaign_outputs/topology_qg_17_10/audit/ttbar_source_status.csv` (17:19 exact audit: all 12 parent containers still open and available, 34 child DIDs)
- `../2026-10-17-topology-qg/results/ZLL_QG_LIVE_SHARD_AUDIT_20261017_1720UTC.csv` and `../2026-10-17-topology-qg/results/ZLL_QG_STRICT_PAIR_DETAIL_20261017_1720UTC.csv` (17:20 inventory and seven newly validated MadGraph pairs; 393 cumulative strict-passed pairs total)
- `../2026-10-17-topology-qg/configs/ttbar_qg_open_snapshot_preflight_20261017_1415UTC.yml`, `../2026-10-17-topology-qg/inputs/ttbar_open_snapshot_preflight_20261017_1415UTC.csv`, and `/data/leet/FF/campaign_outputs/topology_qg_17_10/open_snapshot_preflight_20261017_1415UTC/aggregate_preflight/` (one-file-per-cell FastFrames and full ntuple-adapter preflight; schema/consistency only, not a generator-transfer result)
- `tools/build_bnf_fit_pair_source_screen.py`, `tools/prepare_bnf_rate_tilt_curvature_config.py`, `tools/build_bnf_physical_model_comparison.py`, and `tools/prepare_w_conditional_msv_profile.py`; exact-fit and W-preflight logs are under `results/logs/`
- `JOINT65_RECO_TRUTH_CLOSURE.csv` and `JOINT65_TRUTH_PARENT_CLOSURE.csv` (source closure only; not a current-fit information result)
- `light_topology_u0_gn2flip/` (corrected GN2v01/GN2Flip common-pT source-efficiency and central-transfer tables)
- `light_topology_u0_gn2flip_ttbar_herwig/` (16_10 full Herwig/Pythia versus Zll MadGraph/Sherpa common-pT central comparison)
- `settings/zll_gn2flip_rawgn2_only.ini`, `settings/zll_gn2flip_allwp_invalid_omitzero.ini`, `settings/zll_gn2flip_allwp_rawgn2_3p0_invalid_omitzero.ini`, `settings/postprocess_zll_rawgn2_3p0.yml`, `tools/scan_zll_sf65_partition.py`, `tools/scan_zll_sf65_raw_gn2_thresholds.py`, `tools/collect_zll_gn2flip_fit.py`, `tools/collect_zll_gn2flip_allwp_fit.py`, and `tools/build_light_topology_universality.py`
- `fits/zll_gn2flip_rawgn2_only/`, `fits/zll_gn2flip_allwp_invalid_omitzero/`, and `fits/zll_gn2flip_allwp_rawgn2_3p0_invalid_omitzero/` (standalone fit products in `/data/leet/FF/campaign_outputs/sim_cali_fit_16_10`)
- `logs/zll_gn2flip_allwp_invalid_omitzero_fit_plot.log` and `logs/zll_gn2flip_allwp_rawgn2_3p0_fit_plot.log`
- Raw threshold scan log: `logs/zll_sf65_raw_gn2_threshold_scan.log`
- Isolated 3.0 fit inputs: `/data/leet/FFTutorial/sim_cali_postprocess_16_10_zll_rawgn2_3p0/` (`all/` links to the exact existing source directory; `splitByPt/` contains the separately validated 3.0 projections)
- Isolated 3.0 TREx config and fit products: `/data/leet/FF/campaign_outputs/sim_cali_fit_16_10/zll_gn2flip_allwp_rawgn2_3p0_invalid_omitzero/trex/`
- Herwig execution log: `../logs/ttbar_herwig_pythia_alt_1c_fit_plot.log`
