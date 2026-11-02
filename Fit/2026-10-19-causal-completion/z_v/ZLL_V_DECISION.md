# Corrected Zll V response decision

## Observation

The earlier common V-logit test is invalid. It wrote the Up/Down endpoint histograms only to the Sherpa Z+jets ROOT file, while each aggregate Zll b/c/light sample summed seven HistoFiles. The generated config retained `HistoChecks: NOCRASH`, and the old histogram log contains `Cannot find histogram` errors. Its closure result must not be used.

This continuation builds the same bounded usable-SV odds direction on the Sherpa Z+jets component and writes exact nominal Up/Down endpoints into all six common HistoFiles. A candidate-level parser aborts on `Cannot find histogram` after every TREx stage. The exact overlay audit found 1,680 endpoint histograms across the seven contributing files; all six common-file endpoint pairs equal nominal SumW and Sumw2. There were zero missing-histogram diagnostics in candidate logs.

The nuisance preserves the normal-WP C-child parent total and the conditional usable-SV mass shape by construction. Candidate endpoint SumW/Sumw2 was checked against the analytic factors. The workspace scan covered theta = -1, -0.5, 0, +0.5, +1 in 90–85 and 85–77, both C children, 60–140 GeV (24 rows). It passed per-bin monotonicity, endpoint agreement, and parent-total preservation. The sign follows the signed source mode and is not hard-coded globally.

## Exact fits

Both closure fits and all four injections completed with fit status 0 and covQual 3. Workspace XML/data validation passed.

| Test | Result |
|---|---:|
| MG normal-WP SFl pull RMS | 0.916 → 1.047 |
| Powheg normal-WP SFl pull RMS | 2.878 → 2.634 |
| Fitted V amplitude, MG | 1.091 ± 0.031 |
| Source-derived amplitude, MG | 1.058 |
| Fitted V amplitude, Powheg | 0.832 ± 0.033 |
| Source-derived amplitude, Powheg | 0.942 |
| Maximum normal-WP |ρ(V,SFl)| | 0.042 MG; 0.047 Powheg |
| Median / maximum normal-WP SFl error ratio | 1.003 / 1.025 MG; 1.002 / 1.021 Powheg |

The fitted-minus-source amplitude differences are +0.033 (1.1 fit errors) for
MadGraph and −0.111 (3.4 fit errors) for Powheg. The Powheg fit therefore
prefers a substantially smaller V shift than the source-derived endpoint
predicts, in addition to the weak improvement in its dominant SF pulls.

At 60–140 GeV, Powheg WP85 moves from +4.594σ to +3.921σ and WP90 from +5.940σ to +5.187σ. MG WP85 moves from −0.182σ to −1.311σ and WP90 from +0.248σ to −0.941σ.

The four injected amplitudes (−1, −0.5, +0.5, +1) were recovered within 0.13σ. Injected-SFl pull RMS is at most 0.019, with fit status 0/covQual 3.

## Interpretation and decision

The corrected V mode is bounded, monotonic, identifiable in the likelihood, and its injected amplitude is recovered. However, it worsens already-good MadGraph closure and only modestly reduces the Powheg residual; the two fitted generator amplitudes also do not match the common source amplitude equally well. Therefore this V mode is **not promoted** as a common Zll correction and does not explain the Powheg SFl failure. Retain the existing GN2v01 normal-WP CvsLight children, SV-state structure, and HIER3 65–0 baseline. The invalid old V test is superseded by this valid but non-promotable result.

## Reproduction and artifacts

Run from `Fit/` after `source setup.sh`:

```bash
python 2026-10-19-causal-completion/z_v/scripts/run_corrected_v_odds_validated.py
python 2026-10-19-causal-completion/z_v/scripts/finalize_corrected_v_outputs.py
```

The finalizer reconstructs the fit-status table directly from the six RooFitResult ROOT files, validates endpoint presence/neutrality, and checks candidate logs for missing histograms. The original candidate writer emitted the fit products but failed while serializing heterogeneous status dictionaries; the resulting partial status CSV is retained with a `.partial_writer_error.csv` suffix as provenance.

Key files:

- `scripts/run_corrected_v_odds.py`: initial attempt; its workspace gate assumed a single global direction and correctly stopped when the source mode had the opposite sign at the inspected region.
- `scripts/run_corrected_v_odds_validated.py`: corrected isolated candidate builder, fail-fast log parser, workspace scan and exact closure/injection runner.
- `scripts/finalize_corrected_v_outputs.py`: endpoint, log and fit-status finalizer.
- `validated_candidate/results/ZLL_V_LOGIT_COMMON_MODE_WORKSPACE_SCAN.csv`
- `validated_candidate/results/ZLL_V_LOGIT_COMMON_MODE_EXACT_CLOSURE.csv`
- `validated_candidate/results/ZLL_V_LOGIT_COMMON_MODE_EXACT_SUMMARY.csv`
- `validated_candidate/results/ZLL_V_LOGIT_COMMON_MODE_EXACT_INJECTIONS.csv`
- `validated_candidate/results/ZLL_V_LOGIT_COMMON_MODE_EXACT_INJECTION_COORDINATES.csv`
- `validated_candidate/results/ZLL_V_LOGIT_COMMON_MODE_EXACT_FIT_STATUS.csv`
- `validated_candidate/results/ZLL_V_LOGIT_COMMON_MODE_EXACT_PROVENANCE.json`
- `validated_candidate/logs/`
- `validated_candidate/exact_fits/`
- `validated_candidate/inputs/model/`

No maintained Fit file or prior campaign product was modified.
