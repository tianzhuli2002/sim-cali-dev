# lb/bl normalisation source audit

LB_BL_SOURCE_AUDIT=PASS
LB_BL_REDUCED_MODEL_PROPOSAL=NONE_RETAIN_CURRENT_ORDERED_CELL_FACTORS
LB_BL_REDUCED_MODEL_FIT=NOT_RUN_SOURCE_RESIDUALS_AND_LOW_CORRELATION_DO_NOT_JUSTIFY

This uses the established full-stat 1_10 selected muon source extraction from
`wprobe_fullstat_1_10/generator_transfer/r1c_by_pt_pcbt.csv`, with all 36 ordered
PCBT pairs per each of ten native ordered pT cells, separately for Sherpa,
Powheg+Pythia and Powheg+Herwig. These are the current bLep85/bHad77 selected
parents, not a new pre-tag selection. Every inspected lb/bl/cb/bc/bb rank-cell
sumW and SumW2 closes to the extracted native marginal; native sums also close
to inclusive marginals at relative 1e-10 / absolute 1e-8 tolerance. The audit
reuses this existing exact source extraction rather than reprocessing ROOT.

`ORDERED_PT_PCBT_TRANSFERS.csv` preserves every pair, ordered pT and PCBT class,
signed sumW, SumW2, effective count, transfer and independent-generator source
error. For lb/cb the bottom pT is W2; for bl/bc it is W1. bb explicitly contains
both pT roles. The 3600 pair/coordinate/orientation records have 781 PASS,
1882 low-effective-count warnings and 937 nonpositive signed-component flags.
A component flag is not a failed aggregate likelihood bin. No component is
clipped or replaced. Raw PCBT-conditioned yield transfers can include physical
tagging response; they are not by themselves evidence for a new PCBT-specific NF.

Two simple reduced scopes were tested separately for lb and bl, never merged:

1. One inclusive rate per ordered flavour pair (2 total parameters).
2. Four bottom-pT rates per ordered flavour pair (8 total parameters).

The current model has ten ordered-pT-cell rates for each of lb and bl (20 total).
A scope transfer is its exact aggregate alternative/nominal yield ratio.
`REDUCED_SCOPE_RESIDUALS.csv` compares each native cell to that prediction before
probe SF fitting. Its residual uncertainty explicitly includes correlation
between the cell and the scope transfer estimated from the same cells:
for q=N_i/N_total and t=A_total/N_total,
Var(A_i-t*N_i)=(1-2q)*Var(A_i)+q²*Var(A_total)
+t²*((1-2q)*Var(N_i)+q²*Var(N_total)).
Pulls are descriptive individual residuals, not an independent chi-square or
likelihood significance. A one-cell scope has identically zero residual and
zero residual uncertainty. Source uncertainties treat different generators as
independent and retain the stored SumW2 for signed samples.

| Orientation | Scope | Pair | Max absolute correlated residual pull | Cells above 3 | Max relative residual |
| --- | --- | --- | --- | --- | --- |
| Sherpa→PP | Inclusive | lb | 3.92 | 4 | 27.8% |
| Sherpa→PP | Inclusive | bl | 3.94 | 2 | 18.2% |
| Sherpa→PP | Bottom pT | lb | 3.79 | 4 | 16.3% |
| Sherpa→PP | Bottom pT | bl | 3.59 | 2 | 12.0% |
| PP→PH | Inclusive | lb | 4.88 | 1 | 24.2% |
| PP→PH | Inclusive | bl | 5.62 | 7 | 20.7% |
| PP→PH | Bottom pT | lb | 4.12 | 2 | 12.2% |
| PP→PH | Bottom pT | bl | 6.45 | 4 | 11.2% |

Thus bottom-pT-only rates remove some amplitude variation but leave measurable
ordered companion-pT dependence in both orientations. Neither reduction is a
source-supported replacement for the maintained independent ordered-cell rates.
The evidence does not prove all 20 fit parameters identifiable; actual likelihood
information can prefer a lower-rank approximation despite source residuals.
Such an approximation would need a precise new source model and explicit
likelihood cost, not an assertion that the existing flexibility is redundant.
No reduced fit or Gaussian prior is introduced by this audit. The completed M0–M3 likelihood ladder does not show a useful lb/bl reduction direction: baseline SFc65–lb/bl correlations are at most 0.052, and the raw-GN2 fit maximum is 0.371. The full-stat tag-selection source scan shows only modest b-contamination reduction at the two surviving candidates, not the large removal that would motivate a reduced NF model. Retain the current ordered-cell rates for this campaign; revisit only if a matched tag-side fit reveals a concrete identifiability problem.

Inclusive signal yield transfers also differ by bottom ordering: Sherpa→PP
lb=1.33292±0.02241 and bl=1.39894±0.01888; PP→PH lb=0.92943±0.00615 and
bl=0.98510±0.00471. cb/bc/bb are retained as separate contamination diagnostics:
Sherpa→PP 0.93454±0.03137 / 0.96161±0.03205 / 2.04899±0.10690;
PP→PH 0.92259±0.01622 / 0.91007±0.01550 / 0.97903±0.01528.
These are signal-only source transfers. The live W fit Sample blocks aggregate
primary ttbar and backgrounds; those source values are not silently assigned
as the exact truth of an aggregate W normalisation.

Reproduce with:

```bash
python3 Postprocess/diagnostics/ttbar_model_2_10/lb_bl/source_audit.py
```

No fit-model files were changed. Next action for this branch: retain current
lb/bl ownership while evaluating the controlled M0–M3 likelihood matrix.
