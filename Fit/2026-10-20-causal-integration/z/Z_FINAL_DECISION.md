# Zll charm response: exact validation

## Decision

Use one additional, source-tied `Zll_CharmCV_PowhegLogit` mode for the Zll charm background. It redistributes the CvsLight × SV child probabilities within each truth-charm × pT × PCBT parent. The parent total is preserved. No second generator-difference mode is selected.

The mode is **additional** in the validated closure configs: each has exactly one `Systematic:` block, `Zll_CharmCV_PowhegLogit`. No broader Zll generator-response systematic is active in these fits. The candidate is distinct from SFl and existing normalization factors.

## Exact results

Both candidate fits are `EXACT`, with fit status 0 and covQual 3. The fitted coefficient has the workspace constraint `RooGaussian(alpha_Zll_CharmCV_PowhegLogitConstraint)`, mean 0 and sigma 1.

| Stress | α ± error | Fit-only SFl pull RMS | Fit + direct-truth-error RMS | Worst fit-only pull | Max SFl error ratio | max |corr(α,SFl)| |
|---|---:|---:|---:|---|---:|---:|
| Powheg | 1.0097 ± 0.0862 | 0.4624 | 0.3890 | −0.937 (`SFl_pcbt90_40_60`) | 1.148 | 0.477 |
| MadGraph | 0.3230 ± 0.0810 | 0.9909 | 0.8018 | −1.753 (`SFl_pcbt85_60_140`) | 1.143 | 0.479 |

The exact baseline fit-only RMS values are 2.8784 for Powheg and 0.9159 for MadGraph. With direct truth errors added independently in quadrature, the baseline RMS values are 2.3231 and 0.6857. No paired fit/truth covariance is available, so the combined-error values are independent-error diagnostics, not correlated pulls. The modest MadGraph RMS change is not evidence of a significant loss; its worst independent-error pull is −1.467.

## Parent and endpoint validation

The source endpoint audit covers all seven HistoFiles with zero missing systematic histograms. The candidate settings explicitly set `SystPruningNorm: 0` and `SystPruningShape: 0`.

The full serialized workspace was checked using each charm child `_shapes` integral multiplied by its `_scaleFactors`. All 20 truth-charm × pT × PCBT parents were checked at α = −1, −0.5, 0, +0.5, +1, for both generator stresses: 200 rows pass, with maximum relative parent-sum deviation `5.55e-16`. The workspace clone changed only the 40 candidate rate morph interpolation codes to piecewise-linear code 0; shape morph codes remain unchanged. The complete source ROOT keys, including the HistFactory `Measurement`, were preserved. TRExFitter ROOT 6.36.10 reopened and fitted the clones successfully after they were written with ROOT 6.37.01.

## Interpretation

The exact source-aligned Powheg stress fits α consistent with its source amplitude of 1 and reduces the Powheg closure RMS substantially. The same Powheg-derived mode remains compatible with MadGraph closure, though its fitted amplitude there is smaller. These results support a charm auxiliary-response correction as a useful Zll model direction; they do not establish a unique generator mechanism. Charm normalization alone and the component projections remain linearized comparisons in `ZLL_CANDIDATE_SCOREBOARD.csv`; the selected mode is the only new exact nuisance tested here.

## Provenance

- Candidate endpoint construction: [`prepare_charm_cv_powheg_logit.py`](prepare_charm_cv_powheg_logit.py)
- Projector scoreboard: [`ZLL_CANDIDATE_SCOREBOARD.csv`](ZLL_CANDIDATE_SCOREBOARD.csv)
- Exact fit and direct-truth-error summary: [`ZLL_EXACT_CHARM_CV_VALIDATION.csv`](results/ZLL_EXACT_CHARM_CV_VALIDATION.csv)
- Endpoint audit: [`ZLL_CHARM_POWHEG_LOGIT_ENDPOINT_AUDIT.csv`](results/ZLL_CHARM_POWHEG_LOGIT_ENDPOINT_AUDIT.csv)
- Source parent audit: [`ZLL_CHARM_POWHEG_LOGIT_PARENT_AUDIT.csv`](results/ZLL_CHARM_POWHEG_LOGIT_PARENT_AUDIT.csv)
- Serialized workspace parent audit: [`ZLL_CHARM_POWHEG_LOGIT_WORKSPACE_PARENT_ROOT637_COPY2_AUDIT.csv`](results/ZLL_CHARM_POWHEG_LOGIT_WORKSPACE_PARENT_ROOT637_COPY2_AUDIT.csv)
- Clone key inventory: [`ZLL_CHARM_POWHEG_LOGIT_ROOT637_COPY2_CLONE_KEYS.csv`](results/ZLL_CHARM_POWHEG_LOGIT_ROOT637_COPY2_CLONE_KEYS.csv)
- Exact configs: `/data/leet/FF/campaign_outputs/causal_integration_20_10/z_charm_cv_powheg_logit/exact_{madgraph,powheg}_rate_linear_root637_copy2/trex/configs/`
- Exact fit logs: `/data/leet/FF/campaign_outputs/causal_integration_20_10/z_charm_cv_powheg_logit/logs/{madgraph,powheg}_root637copy2_exact_fit.log`

The exact-fit command was `./trex-fit.sh <candidate-config> f`, run from `Fit/` with the pinned TRExFitter ROOT 6.36.10 runtime. The full endpoints and workspace rebuild are reproducible with the preparation and clone/audit scripts listed above; the existing source fit products were reused, so no histogram-production rerun was needed.
