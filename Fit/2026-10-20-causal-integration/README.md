> **Current continuation:** The detailed candidate ranking and reproduction list below are historical. Use [`CURRENT_STATE.md`](CURRENT_STATE.md), [`FINAL_REPORT.md`](FINAL_REPORT.md), [`FINAL_MODEL.md`](FINAL_MODEL.md), and [`combined/UNIVERSALITY_DECISION.md`](combined/UNIVERSALITY_DECISION.md) for current exact simultaneous evidence. The old `tt_hw_sv` 0.565 closure is invalid; one parent-preserving Z charm C×V mode is validated standalone; no complete simultaneous POI-sharing architecture is approved. Do not invoke historical full-campaign commands below while the W-B exact jobs remain active.

# Causal integration, 20 October 2026

Continuation of the 16–19 October campaigns. It answers which empirical fit directions
close the Herwig W and Powheg Zll failures, what physical source produces them, and what
the final model should contain. Start with [`CURRENT_STATE.md`](CURRENT_STATE.md); the
machine-readable summary is [`DECISION_MATRIX.csv`](DECISION_MATRIX.csv).

Nothing in `Fit/reference/current/` or earlier campaigns was modified. New fit outputs
are under `/data/leet/FF/campaign_outputs/causal_integration_20_10/`.

## Historical causal-study notes: linearised likelihood projection

`tools/linear_projection.py` loads a saved TREx workspace and its RooFitResult, builds the
Jacobian of all likelihood-bin yields at the best fit and the Fisher matrix
`J^T W J + K`, and then:

* projects any template perturbation onto the fitted parameters (`project`);
* adds one or more new nuisance directions at the exact baseline optimum and returns the
  profiled amplitudes, SF shifts, SF covariance and correlations (`profile`);
* gives the part of a direction the baseline cannot absorb (`likelihood_direction`).

Historical projector checks (the `tt_hw_sv` row is invalid quantitative
closure evidence and is retained only to document the historical shift-vector
correlation):

| check | exact | linearised |
|---|---|---|
| Herwig BNF2 SF errors | fit covariance | median ratio 1.003, max 1.037 |
| Herwig free1c SFc RMS / Ratio_W_1c(20–40) | 0.786 / 1.094 | 0.741 / 1.091 |
| Herwig R1c SFc RMS / Ratio_W_1c | 0.953 / 1.075±0.010 | 0.930 / 1.073 |
| Herwig tt_hw_sv SF-shift vector | — | correlation 0.989 |
| Sherpa free1c SFc RMS | 1.423 | 1.425 |
| Zll Powheg bounded V: SFl RMS / α | 2.634 / 0.832±0.033 | 2.634 / 0.813±0.032 |
| Zll MG bounded V: SFl RMS / α | 1.047 / 1.091±0.031 | 1.045 / 1.067±0.031 |

`tools/ttbar_closure.py` computes fit-error-only closure pulls directly from a
RooFitResult against the validated truth in
`2026-10-16-corrected-sherpa-closure/results/TTBAR_MODEL_COMPARISON.csv`.

## Layout

| path | content |
|---|---|
| `w/scan_w_role_source.py` | full MC23E W source pass: direct M, per-leg truth role, ordered pair, pT cells, PCBT ranks, fit SV state, hadronic-W charm flag |
| `w/source/`, `w/source_v1/` | pass outputs (v2 adds `had_W_has_charm`; counts, SumW, Sumw2 close exactly to the validated provenance) |
| `w/w_m_decomposition.py` | exact M-mixture / within-M decomposition, replacement split, daughter-label map |
| `w/w_likelihood_directions.py` | free1c, R1c, W-B (and its composition / SV-shape / artefact parts) in the BNF2 and BNF3 likelihoods |
| `w/w_source_directions.py` | M-mixture, within-M and net source composition projected into the likelihood |
| `w/w_sherpa_noharm.py` | portability and no-harm on the corrected Sherpa reference |
| `w/w_shape_by_pair.py` | which pairs carry the data-visible W-B shape |
| `w/prepare_wb_bnf3_candidate.py`, `w/validate_wb_histograms.py` | corrected W-B exact candidate (all five HistoFiles) and its fail-fast audit |
| `light/qg_composition_standardisation.py` | common-composition q/g counterfactual for ttbar ↔ Zll light transfer |
| `z/zll_cv_analysis.py` | Zll q/g linearity test and C / V\|C / interaction / flavour decomposition in both Zll likelihoods |
| `z/validate_projector_vlogit.py` | Zll projector validation against the exact bounded-V fits |
| `generator/TTBAR_SHOWER_ISOLATION.csv` | Powheg+Herwig7 vs Powheg+Pythia8 vs Sherpa per-origin efficiencies (ttbar) |
| `tools/plot_decisions.py`, `plots/` | five decision figures |
| `tools/run_trex_candidate.sh` | h → pseudo-data rounding → audit → w → validation → f |

## Reproduction

From `Fit/` after `source setup.sh`:

```bash
cd 2026-10-20-causal-integration
for s in PythiaSL HerwigSL SherpaSL; do python w/scan_w_role_source.py --source $s; done   # ~15 min each, I/O bound
python w/w_m_decomposition.py
python w/w_likelihood_directions.py
python w/w_source_directions.py
python w/w_sherpa_noharm.py
python w/w_shape_by_pair.py
python light/qg_composition_standardisation.py
python z/zll_cv_analysis.py
python z/validate_projector_vlogit.py
python w/prepare_wb_bnf3_candidate.py --name tt_hw_bnf3_wb
python w/prepare_wb_bnf3_candidate.py --name tt_hw_bnf3_r1c_wb --with-r1c
bash logs/run_w_exact.sh            # the two exact fits, with the endpoint audit after h
python w/build_herwig_scoreboard.py
MPLCONFIGDIR=/tmp/matplotlib python tools/plot_decisions.py
```

These commands describe the earlier causal-study campaign, not the current
minimal reproduction. For current products, use the exact commands in
[`FINAL_REPORT.md`](FINAL_REPORT.md). The scan scripts refuse to overwrite
existing outputs. Use `--step-size` in entries; the uproot memory-size step
resolved to an unusable chunk on these files.
