# Physics status

> This table is the 5 October standalone-campaign snapshot. The later
> 20 October simultaneous product-likelihood stress tests supersede its
> `COMBINED_COMMON_SF_STATUS` entry: those tests were run, but did not validate
> a final SF-sharing architecture. See
> [`../2026-10-20-causal-integration/FINAL_REPORT.md`](../2026-10-20-causal-integration/FINAL_REPORT.md).

```text
C77_STATUS=FROZEN_HEALTHY
BHAD_SHELL_CONTROL=NOT_INFORMATIVE
BLEP_SHELL_CONTROL=NOT_INFORMATIVE
BL_LB_ORIGIN=TOP_B_LEAKAGE_DOMINANT
SHERPA_ORIGIN_LABEL_STATUS=BUG_FIXABLE
POWHEG_PYTHIA_ORIGIN=COMPLETE_SOURCE_AUDIT
CHILD_SFC_TRUTH=INVALID
GENERIC_BL_LB_MSV_SHAPE=A1_REJECTED
LIKELIHOOD_BIAS_MODEL=ADEQUATE_FOR_RANKING
CVSLIGHT090=INFORMATIVE_FOR_SFC_BIAS
CVSLIGHT090_CANDIDATE=FIT_HEALTH_PASS_CLOSURE_FAIL
ACTIVE_CVSB=UNAVAILABLE
BL_LB_CHILD_MIGRATION=DOMINANT
BL_LB_CHILD_MIGRATION_CANDIDATE=FIT_HEALTH_PASS_CLOSURE_FAIL
CONDITIONAL_B_TRANSFER=INCONCLUSIVE
C65_PRIMARY_MECHANISM=UNRESOLVED
C65_FINAL_STATUS=STRUCTURALLY_LIMITED
TTBAR_MODEL_STATUS=NOT_FROZEN
ZLL70_65_STATUS=FROZEN
ZLL65_STATUS=NEW_MEASUREMENT_DESIGN_REQUIRED
ZLL_MODEL_STATUS=NOT_FROZEN
COMMON_SF_TRUTH_COMPATIBILITY=NOT_EVALUATED_INCOMPATIBLE_PT_GRIDS
COMBINED_COMMON_SF_STATUS=PRODUCT_LIKELIHOOD_TESTED_NO_ARCHITECTURE_APPROVED
```

The terminal active-b child-migration candidate has a valid FitStrategy0
RooFitResult (status 0, covQual 3, EDM `1.3908611e-5`). The population-matched
`global_ttbar` C65 pulls are +2.819, +2.465, +3.700, and +1.171; none of its
central values is closer to truth than K1. The active-b result remains a
mechanism test and is not promoted. Its exact C65 comparison and protection
tables supersede older direct-muon-truth pull summaries; see
[`2026-10-05-global-closure-identifiability/FINAL_PHYSICS_DECISION.md`](../2026-10-05-global-closure-identifiability/FINAL_PHYSICS_DECISION.md).

K1 remains the unchanged ttbar baseline. Against population-matched
`global_ttbar` truth, its C65 SFc pulls are +2.78, +2.43, +3.64, and +1.14;
its fit is healthy, and C77 remains healthy. The local
likelihood projector predicts the alternative-MC C65 SFc shift direction
with cosine `0.99789` and relative L2 difference `0.27448`, adequate for
ranking but 20–43% high in magnitude. Active raw-GN2 child migration is the
largest `bl/lb`-internal SFc projection in both tested decomposition orders
and all four bins. The full tables, validation, and plots are in
`../2026-10-04-c65-resolution-campaign/diagnostics/c65/likelihood_bias/`.

The exact active-probe CvsLight 0.90 source split closes 1,357 cells and has
opposite low/high contributions along the SFc response in both generators.
Both it and the active-b child-migration candidate initially stopped at
Minuit status 3. Controlled fit-only `FitStrategy: 0` reruns used byte-identical
copied workspaces and produced valid `RooFitResult`s (status 0, covQual 3;
EDMs `1.91436e-5` and `1.39086e-5`). With population-matched truth, CvsLight
has 1/4 C65 pulls within 2 and 60–140 pull `+3.928`; active-b migration has
1/4 and `+3.700`. No active-b C65 central value is closer to truth than K1.
Median errors are `0.994×` and
`1.006×` K1, so error inflation does not explain the result. The migration
nuisance is `-0.2184 ± 0.5008` and its largest C65 SFc correlation is `0.0629`.
The one-parameter migration correction is insufficient for closure; neither
candidate is promoted. Full tables and fit paths are recorded in the
resolution-campaign candidate decision files and `FITSTRATEGY0_*` CSVs.

The bHad/bLep shells remain below their predeclared enrichment gate, and
child-specific SFc remains invalid. Sherpa and Powheg+Pythia truth-origin
source audits are complete. Both identify top-b as the largest fitted-range
bl/lb origin, with 21% versus 35% ambiguous/inconsistent fractions; the
difference is not interpreted physically because the upstream link
representations differ. The conditional standard-b to misassigned-active-
top-b transfer is inconclusive because the matched Sherpa code-2/3
denominator is absent. Exact active-probe CvsB and equivalent probabilities
are unavailable. The new origin-conditioned child audit closes to the active-b
K1 source cells (`bl` in 65x100 and `lb` in 100x65) within `3.85e-9` SumW and
`3.69e-9` SumW2. Integrated
known-top-b `P(lt6)` changes by `+0.88±0.78` percentage points (`1.12σ`),
with a localized `+8.09±2.03` point (`3.98σ`) change for 100×65 `lb` at
60–140 GeV. The grouped likelihood projection finds positive top-b child
terms in each C65 pT bin, but the other-origin contribution and decomposition
order matter; top-b child migration is a contributor, not an exclusive cause.
See the origin-conditioned summary in the resolution campaign diagnostics.

The Zll expected-information audit includes the current 70 floating nuisance
parameters and 96 gamma-stat constraints. Only 10–44% of conditional SFl65
information remains after profiling, with profiled errors 0.316–0.901 and
SFc correlations as low as -0.932. Its local Hessian has covQual 2, so the
uncertainties are indicative. This supports `ZLL65_STATUS=NEW_MEASUREMENT_DESIGN_REQUIRED`;
no external transfer or tie to SFl70 is implemented.

The original standalone combined-fit truth gate was unresolved because K1 and Z3 use different C65
pT grids and Z3 has no b/c truth coordinates. See
`results/COMMON_SF_TRUTH_COMPATIBILITY.md`. Combined common-SF injection and
systematics were unrun in that earlier campaign. The later product-likelihood
stress tests are recorded in `../2026-10-20-causal-integration/FINAL_REPORT.md`;
they test generator transfer but still do not approve a final shared or
topology-split POI architecture.
