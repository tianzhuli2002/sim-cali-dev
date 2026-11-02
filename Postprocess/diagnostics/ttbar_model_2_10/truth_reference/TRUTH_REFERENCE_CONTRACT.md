# Truth-reference contract (current 1_10)

The maintained closure reference is alternative / nominal **exclusive PCBT interval efficiency**, not a cumulative working-point efficiency. The primary signal orientation is Powheg+Pythia / Sherpa. The maintained reference also adds the same configured nominal backgrounds to BOTH generator pools (`samples_utils._ttbar_yield_source_samples`); thus its canonical ratio is a ttbar-plus-background effective probe response, not a pure ttbar ratio. The CSV retains pure-signal direct muon ratios and separately compares direct pooled muon ratios with the canonical scopes. The physical pT intervals are [20,40), [40,60), [60,140), [140,400). PCBT100 is the untagged interval; PCBT90/85/77/70/65 are the successive exclusive ranks 2/3/4/5/6.

`Fit/src/config_tools/truth_reference.py` defaults to `global_ttbar`. `line_filler.py` fixed-truth SFs and maintained plotting callers use that default. Live `effmc_utils._ttbar_scope_pass_fail_point` pools electron bLep and both selected muon W probes before forming the efficiency. It does **not** simply inherit an electron-only efficiency. However, the pooled efficiency remains distinct from the conditional muon efficiency.

- `electron_blep`: exact generated electron templates. When `blep_tagging_reference_category` is set (the corrected complement baseline uses A90), only electron Sample names ending in that category contribute. X90 is then excluded from the tagging reference even when fitted.
- `muon_wprobe`: exact generated W Sample identities, physical pair/pT/PCBT coordinates and their HistoNames. Both matching probe roles contribute; same-flavour pairs can contribute twice. Alternative source names are supplied explicitly rather than inferred from nominal HistoFiles. Omitted regions, selected auxiliary children and fitted pT acceptance can alter this population.
- `global_ttbar`: electron + muon signed pass/fail yields are added before efficiency formation. It is not the arithmetic average of channel SF ratios.

Supplying `sample_blocks=model.samples` binds the audit to the actual resolved baseline. Without it the maintained helper generates blocks from settings. The metadata string in `ttbar_truth_sf_point` still labels muon sources as `efficiencyInputs W1/W2 marginal`, but the live numerical route reads fitted W Sample HistoNames. This audit follows the numerical implementation.

The direct audit independently projects `all/<sample>.root::NOSYS/MuonCalibrationTruthParent` with its exact six-axis schema: SV mass, W1 pT, W2 pT, W1 rank, W2 rank, ordered pair flavour. The existing parent was filled after bLep85 and bHad77 selection; alternative tag-side selections cannot be reconstructed from this parent. Both probe pT axes are restricted to [20,400) to match the physical fitted pair acceptance. SV underflow and regular bins contribute, matching the Fit integral convention; overflow does not. Signed contents are retained, with no clipping.

For disjoint pass/fail sums P,F and their SumW2 VP,VF, the audit uses e=P/(P+F) and variance=(F² VP+P² VF)/(P+F)^4. The independent-generator ratio uncertainty is propagated from both efficiencies. The canonical helper error retains its maintained marginal convention: a same-flavour event contributing to both probes contributes two squared weights. The direct main uncertainty now additionally recovers exact same-event covariance from the six-axis joint source cells: VP=ΣmP²w², VF=ΣmF²w², CovPF=ΣmPmFw², where each event has zero, one or two matching probe roles. Its efficiency variance is (F²VP+P²VF−2PF CovPF)/(P+F)⁴. Marginal errors remain in explicit separate columns. The pooled direct ratio also includes cross-generator-pool covariance from identical nominal background histograms occurring in both source lists; the canonical helper error is unchanged. Event multiplicity and covariance diagnostics are explicit CSV fields. This is weighted delta-method propagation, not a binomial interval or a bootstrap.

A difference between direct selected muon SF and the global reference is a population-definition difference, not automatically likelihood bias. The direct-parent population also includes cells omitted from an actual fit; agreement with `muon_wprobe` therefore needs to be checked against the exact resolved baseline before judging SF pulls. Canonical-minus-direct fields use the like-for-like pooled direct muon ratio; `direct_muon_sf` remains signal-only. No reference is redefined by this audit.

Run from Fit after environment setup:

```bash
source setup.sh
PYTHONPATH="src:..:../Postprocess:$PYTHONPATH" python ../Postprocess/diagnostics/ttbar_model_2_10/truth_reference/audit_truth_reference.py \
  --merged-root /data/leet/FFTutorial/sim_cali_postprocess_1_10/all \
  --settings /exact/path/to/current/baseline.ini
```

Omitting `--settings` produces direct response and support only, with `BASELINE_MODEL_NOT_SUPPLIED` explicitly recorded and canonical fields left empty. A missing baseline is not treated as unity or an electron-only reference.

Direct source run completed successfully on both exact merged Run-3 signals: 72 finite flavour/pT/exclusive-PCBT coordinates. Nominal denominator effective statistics are at least 1280.6 (b), 7377.9 (c), and 22596.6 (light). Selected-muon SFc in PCBT77 is 1.232±0.041, 1.191±0.045, 1.082±0.034, 1.094±0.079 in ascending pT; PCBT65 is 1.184±0.085, 0.996±0.078, 0.926±0.054, 0.988±0.138. These are source-population ratios, not fit results.

## Exact canonical W00 comparison

The resolved `Fit/2026-10-02-ttbar-model-campaign/settings/W00_baseline_sharedW.ini` audit completed: all 72 rows now have `ACTUAL_RESOLVED_MODEL`. Direct pooled muon efficiencies from merged parents and the actual fitted `muon_wprobe` reference agree to 8.0×10⁻¹⁴ in SF (all b/c/light intervals), independently confirming the selected-population route. Maximum absolute global-minus-pooled-muon SF differences are 0.18256 (b), 0.03114 (c), 0.35628 (light). These maxima include all six exclusive intervals and all four pT bins.

For SFc PCBT77 at 20–40 GeV the signal-only direct muon ratio is 1.23218; adding the canonical backgrounds gives 1.21940; the current global reference gives 1.19180; the electron-only reference gives 1.03142. At PCBT65 the corresponding values are 1.18425, 1.17570, 1.15341, and 1.03542. Thus the current global reference is close to, but not identical to, the selected-muon response. It is not an electron-only reference. Quantitative fitted residuals must separate channel/pool-definition differences from likelihood response before declaring failure. No closure-reference definition was changed.

The independent marginal direct pooled uncertainty matches the canonical muon helper to 1.3×10⁻¹⁴ (floating summation order). Direct main uncertainties are now event-covariance complete; canonical errors remain unchanged. The largest channel-definition mismatches are b PCBT70 at 40–60 GeV (muon 1.19902, global 1.01646), c PCBT70 at 40–60 GeV (muon 1.04541, global 1.07655), and light PCBT70 at 140–400 GeV (muon 1.48909, global 1.13281). These scope comparisons share events, so their errors must not be added as independent samples to assign a discrepancy significance.

The final covariance-aware 72-coordinate real-input run passed. The SFc event-covariance corrections are small for these existing selected W probes: PCBT77 at 20–40 GeV has error 0.0408014 versus marginal 0.0408162; PCBT65 at 140–400 GeV has error 0.1375923 versus marginal 0.1376485. Direct central values agree with the earlier independent-projection calculation within floating summation precision. Four targeted covariance numerical tests pass.


## Global–muon difference significance

`summarize_truth_reference.py` supplements all 72 rows with covariance-aware global/muon sigmas, ratio covariance, difference, sigma of the difference, and pointwise signed significance. The original canonical helper uncertainties remain separate and unchanged. Its primitive variables are pass/fail yields for each exact source file and lepton channel. Global and direct-muon ratios share muon primitives; nominal/alternative source pools share background primitives. Each ratio differentiates through both pooled efficiencies, and the difference uses the difference of those gradients before variance propagation. Electron and muon channels are assumed exclusive under upstream pass_ejets/pass_mujets single-lepton routing; channel overlap cannot be measured from these separate histogram parents. The summary explicitly conditions the covariance calculation on that assumption.

Run after Fit/setup.sh:

```bash
PYTHONPATH="src:..:../Postprocess:$PYTHONPATH" python ../Postprocess/diagnostics/ttbar_model_2_10/truth_reference/summarize_truth_reference.py --settings 2026-10-02-ttbar-model-campaign/settings/W00_baseline_sharedW.ini --merged-root /data/leet/FFTutorial/sim_cali_postprocess_1_10/all
```
