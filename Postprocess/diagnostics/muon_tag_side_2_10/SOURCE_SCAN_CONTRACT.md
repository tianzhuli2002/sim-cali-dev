# Tag-side source scan

`scan_tag_side.py` reads three exact MC ROOT paths and no Fit settings. It validates the named Core and Reconstruction pre-tag truth parents through the maintained schema. It uses the same central tag-rank selection catalogue as downstream Postprocess. No data/background source is necessary for this signal-only scan.

T0=current85/77; T1=77/77; T2=85/70; T3=85/65; T4=70/70; T5=65/65. The exact bHad77–65 and bLep85–77 control shells are retained. `PRETAG_all` is the common uncut tag-side reference. Both probes must lie in the fitted half-open pT range20–400GeV; ordered pT cells and exclusive physical PCBT ranks remain separate. Retained fractions are reported against both T0 and the common pre-tag reference. Histogram flows in SV and reconstruction observables are retained.

The compiled aggregator traverses each sparse parent once and accumulates SumW/SumW2 without materialising all sparse coordinates in Python. It retains net-negative filled-cell content for support diagnostics, never clips it, and leaves unsupported signed source efficiencies/ratios explicitly marked. This is not a positive/negative-event count because input histograms have already aggregated events.

`TAG_SELECTION_TRUTH_COMPOSITION.csv` reports every truth pair for inclusive, ordered pT, ordered PCBT and joint pT×PCBT scopes. Consequently C65 contamination and C77 composition can be inspected in their exact orientations. `TAG_SELECTION_ASSIGNED_TAG_FLAVOUR.csv` preserves assigned bLep/bHad flavours separately from W truth flavours. W daughter-match availability is explicit; -1 is unavailable, not bad matching. The two-match fraction conditions on available matching only. Sherpa's current upstream matching remains unavailable.

`TAG_SELECTION_RECO_QUALITY.csv` retains exact source-bin intervals and flows for mjj, mult3 and m_bHadjj. It does not approximate a continuous cut or mean from bin centres. Each observable's contents and SumW2 must reproduce the same selected Core population. Both control partitions also close in contents and SumW2 against T0.

`TAG_SELECTION_DIRECT_EFFICIENCY.csv` defines the truth denominator explicitly: all jets of a given truth flavour/probe pT after a tag-side selection, with both probes in the fitted W-pair pT domain. The numerator is one exclusive physical PCBT interval. Efficiencies are reported independently for W1, W2, and pooled W1+W2. This is a conditional muon population reference, not a silent replacement of the maintained electron/global closure reference.

Pooled jets are correlated because one event may contribute both probes to the same flavour/pT bin. The aggregator uses multiplicity-squared event SumW2 and stores the numerator/complement covariance. Efficiency variance is `(F²V_N+N²V_F−2NF Cov(N,F))/(N+F)^4`, preserving that covariance. Independent generator efficiencies form Sherpa→PP and PP→PH truth-SF ratios. Differences and ratios versus T0 retain exact overlap covariance: the narrower selection supplies the pass/fail intersection event moments. The efficiency gradients propagate that covariance into generator SF covariance; the ratio/difference source uncertainties and source z-values therefore include the shared events. Unsupported efficiency coordinates remain explicit. T0 compared with itself must give ratio one and difference/uncertainty zero.

The completed tiny scan is in `pilot/` and every input is labelled LOWSTAT_PILOT. No retained candidate is frozen from it. It validates transport, exact shell/marginal closure, signed support and nontrivial direct-efficiency calculations only. The pilot generator periods/luminosities differ, so absolute yield transfers are not full Run3 acceptance measurements.

Once all three merged full-stat signal files exist, run:

```bash
PYTHONPATH=.:Postprocess:Fit/src:$PYTHONPATH PYTHONDONTWRITEBYTECODE=1 \
python3 Postprocess/diagnostics/muon_tag_side_2_10/scan_tag_side.py \
  --sherpa /data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10/all/ttbar_nonallhad_Sherpa_run3.root \
  --pp /data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10/all/ttbar_nonallhad_run3.root \
  --ph /data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10/all/ttbar_nonallhad_Herwig_run3.root \
  --output Postprocess/diagnostics/muon_tag_side_2_10
```

Run in the native FastFrames ROOT environment documented in PREFLIGHT_VALIDATION.md. Missing exact paths fail; no input auto-discovery occurs. Full-stat output remains UNRESOLVED until a physicist comparison of purity, support, reconstruction, transfers and conditional truth response retains at most two candidates. The scanner never launches or recommends background production automatically.

The full-stat population includes declared -1 tag-rank sentinels that were absent in the tiny pilot. TAG_SELECTION_EXCLUDED_ACCOUNTING.csv explicitly records their contents/SumW2, invalid W-probe ranks, and entries outside the fitted ordered pT domain. PRETAG_all is the common parent with valid physical ranks and fitted pT support; raw invalid occupancy is preserved separately. Unknown zero/other encodings fail.
