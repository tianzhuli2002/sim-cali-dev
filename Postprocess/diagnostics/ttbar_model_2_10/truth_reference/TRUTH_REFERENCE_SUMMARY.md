# Truth-reference statistical comparison

Exact resolved settings: `Fit/2026-10-02-ttbar-model-campaign/settings/W00_baseline_sharedW.ini`. Signal orientation: ttbar_nonallhad_run3 / ttbar_nonallhad_Sherpa_run3. All 72 exclusive-PCBT/flavour/pT coordinates are compared without replacing any fit reference.

The primary comparison is the maintained global central value against the selected muon population with the **same nominal background pool**. `global_event_sigma` and `muon_event_sigma` are covariance-aware MC statistical errors; the original `global_ttbar_error` and `muon_wprobe_error` remain unchanged in the CSV. The difference uncertainty includes shared muon events and shared background histograms across nominal/alternative pools. Pure-signal muon comparisons are also explicit (`global_signal_muon_*`); they include both channel and background-definition differences.

The calculation treats each source/channel pass/fail sum as a primitive. Muon pass/fail covariance includes both probes from the same event; electron A90 has one assigned bLep probe. Ratio gradients include each common background file once with its summed nominal/alternative derivative. Difference gradients yield the variance directly. Electron and muon channel samples are assumed mutually exclusive under the upstream `pass_ejets`/`pass_mujets` single-lepton routing. Their mutual-exclusion definition is upstream of this repository; these summaries are conditional on that explicit physics assumption. No channel-overlap covariance can be recovered from separate histogram parents.

## Compatibility and largest differences

Pointwise |difference/sigma|: maximum 7.884; 15/72 coordinates exceed 2; 6/72 exceed 3. These correlated, multiple-coordinate diagnostics are not a global chi-square or a trials-corrected discovery significance.

| Flavour | pT [GeV] | Exclusive PCBT | Global | Pooled muon | Difference | sigma difference | z |
|---|---|---|---:|---:|---:|---:|---:|
| l | [20,40) | 100 | 0.99037 | 0.98839 | +0.00198 | 0.00025 | +7.884 |
| l | [20,40) | 90 | 1.17144 | 1.22693 | -0.05549 | 0.00957 | -5.796 |
| l | [40,60) | 90 | 1.10128 | 1.14619 | -0.04491 | 0.01228 | -3.657 |
| l | [20,40) | 85 | 1.31206 | 1.37670 | -0.06463 | 0.01816 | -3.558 |
| l | [20,40) | 77 | 1.49582 | 1.70127 | -0.20545 | 0.05944 | -3.456 |
| l | [40,60) | 100 | 0.99758 | 0.99688 | +0.00070 | 0.00022 | +3.181 |
| l | [60,140) | 65 | 0.95454 | 0.88327 | +0.07127 | 0.02509 | +2.840 |
| l | [140,400) | 70 | 1.13281 | 1.48909 | -0.35628 | 0.13380 | -2.663 |
| c | [60,140) | 70 | 1.04375 | 1.02270 | +0.02106 | 0.00809 | +2.604 |
| b | [140,400) | 65 | 0.99168 | 0.95774 | +0.03395 | 0.01437 | +2.362 |
| c | [20,40) | 90 | 1.00808 | 0.99962 | +0.00847 | 0.00376 | +2.249 |
| c | [40,60) | 70 | 1.07655 | 1.04541 | +0.03114 | 0.01429 | +2.179 |

The two populations are **not statistically interchangeable across all coordinates** under the stated channel-exclusivity assumption.
The largest tagged-interval discrepancy is l PCBT90 at [20,40) GeV: 5.796 sigma. PCBT100 entries are untagged response/AntiSF-denominator diagnostics, not independently fitted tagged SFs.

Largest absolute shifts by flavour:
- b PCBT70 at [40,60) GeV: -0.18256 ±0.08485 (-2.152 sigma).
- c PCBT70 at [40,60) GeV: +0.03114 ±0.01429 (+2.179 sigma).
- l PCBT70 at [140,400) GeV: -0.35628 ±0.13380 (-2.663 sigma).

## Historically problematic charm coordinates

| Flavour | pT [GeV] | Exclusive PCBT | Global | Pooled muon | Difference | sigma difference | z |
|---|---|---|---:|---:|---:|---:|---:|
| c | [20,40) | 77 | 1.19180 | 1.21940 | -0.02760 | 0.01303 | -2.118 |
| c | [20,40) | 65 | 1.15341 | 1.17570 | -0.02228 | 0.02731 | -0.816 |
| c | [40,60) | 77 | 1.16930 | 1.18415 | -0.01485 | 0.01210 | -1.227 |
| c | [40,60) | 65 | 1.01101 | 0.99586 | +0.01514 | 0.01716 | +0.882 |
| c | [60,140) | 77 | 1.07967 | 1.07879 | +0.00088 | 0.00639 | +0.137 |
| c | [60,140) | 65 | 0.93442 | 0.92873 | +0.00569 | 0.01349 | +0.422 |
| c | [140,400) | 77 | 1.06733 | 1.08748 | -0.02015 | 0.01848 | -1.090 |
| c | [140,400) | 65 | 0.97742 | 0.98673 | -0.00931 | 0.01941 | -0.480 |

Among the eight C77/C65 coordinates, 1 exceed 2 sigma in the matched pooled comparison. The maximum C65 |z| is 0.882.
Global versus **signal-only** muon at PCBT77 low pT: -0.04038 ±0.01449 (-2.786 sigma).
Global versus **signal-only** muon at PCBT65 low pT: -0.03084 ±0.02983 (-1.034 sigma).

For this orientation, a modest C77 low-pT residual can plausibly contain a reference-definition contribution of about 0.03–0.04; this audit gives no evidence that a large C65 failure is primarily explained by reference mismatch. Matched fit residuals are needed to decide dominance.

A reference-definition difference is a real conditional response difference when statistically resolved. It does not establish likelihood bias. Whether a historical fitted residual was dominated by that mismatch requires the matched historical fitted value/error and the historical population definition; this source audit alone cannot attribute such a failure. Compare the residual magnitude and sign with the listed reference shift before calling a likelihood model failure.

## Reference to use in subsequent comparisons

- Maintained combined ttbar closure, matched baseline/complement and model-trial comparisons: retain the declared `global_ttbar` reference and unchanged canonical policy, ensuring both trials use exactly the same reference. Report conditional channel residuals alongside it.
- Muon-only W-probe response or tag-side selection source comparisons: use the direct selected **signal-only** muon ratio with event covariance. For the actual fitted muon population including backgrounds, use the explicit pooled-muon ratio instead. Recompute for each selection; do not substitute the current85/77 response for a tighter selection.
- Electron bLep channel diagnostics: use `electron_blep` with the actual declared A90 tagging-reference category and background pool. X90 must be treated as a separate conditional population when testing response compatibility.
- Nominal injection/recovery: use the known injected physical SF values rather than generator-transfer truth ratios.

No maintained truth reference or uncertainty was changed. The covariance-aware errors are diagnostic additions, not a silent fit-policy replacement.
