# Total-preserving R1c implementation

The initial M2 candidate uses one global odds multiplier `Ratio_W_1c`, shared
across all current tag-selected native ordered W1/W2 pT cells. This is the
coarsest low-rank candidate. It does not implement three charm-pT parameters.

For each native cell the nominal complete W template mixture (primary ttbar plus configured backgrounds) supplies
`L=N_ll` and `C=N_lc+N_cl`. Each source marginal includes all 36 exclusive
PCBT rank pairs, using ordinary parent histograms retained in `splitByPt`.
Thus observation replacement children and omitted likelihood regions cannot
change the denominator. This population is selected by the current tag-side
requirements, before fitted probe SF factors; it is not the new pre-tag parent.

The primitive multiplier attaches to lc/cl only. Every ll/lc/cl sample in the
cell receives the common expression `1/(1-f+r*f)`, with `f=C/(L+C)` stored at
17-digit precision. Hence weights are exactly `(L+C)/(L+r*C)` for ll and
`r*(L+C)/(L+r*C)` for lc/cl. Complete-cell total and nominal lc:cl ratio are
preserved. Existing reconstructed-pair rates remain independent; cc and every
bottom-containing pair receive no R1c factor. The current lb/bl rates remain.
Conservation holds before independent physical SF response; it does not assert
conservation after distinct tagging SF changes.

The semantic settings are:

```ini
[ttbar.wprobe]
enabled = true
rate_model = per_pt_pair
composition_model = total_preserving_r1c
pt_bins = [20, 40, 60, 140, 400]
rate_policy = float
bottom_pair_policy = float

[ttbar.wprobe.one_charm]
policy = float
grouping = inclusive
```

The existing primitive bounds `[0.3,2]` are retained. No Gaussian prior is
allowed for this R1c study. Nonfinite or nonpositive L/C/r fail; no signed
component is clipped. Physical SFs, AntiSF and background factors are unchanged.
M1 remains `one_charm_ratio` with its historical multiplicative implementation.
M3 can use semantic `rate_model=per_flavour_pair`, `composition_model=fixed`.

Three charm-pT groups `[20,40,140,400]` are ambiguous for cells whose lc charm
is in W2 and cl charm is in W1 with different groups. Assigning separate r
values breaks lc:cl preservation. A multi-group implementation requires an
explicit ll allocation or an explicitly different physical scope, then source
support and likelihood tests; silently labeling ordered-pair groups as charm
pT is forbidden. The global-r source residual must be assessed before retaining
this candidate. An inclusive alternative/nominal odds summary is descriptive
when native-cell generator odds transfers differ, not an exact truth vector.

Source-only tests verify numerical conservation, independent rate scaling,
lc:cl preservation, exclusions, source-parent rank enumeration and semantic
settings. They do not prove likelihood identifiability or injection recovery.
Nominal RooFit I0–I6 recovery and rate/SFc/SFl correlations remain required.

## Established-source adequacy

`../R1C_PARAMETERISATION_SOURCE.csv` derives both orientations from the existing
full-stat inclusive and native ordered-pT source tables, without redefining the
source sample. Sherpa→PP inclusive odds transfer is 0.820956 while native-cell
transfers range from 0.676074 to 0.894700. PP→PH inclusive is 0.942674 and native
transfers range from 0.890187 to 0.972179. Thus a single global r is not an exact
description of generator-dependent cell composition. It is a controlled
identifiability pilot. These residuals must be confronted with source errors
and eventual likelihood information; nominal injection success alone cannot
justify selecting it as the final generator-transfer model. The table labels
native cells honestly rather than assigning their ll populations to fictitious
charm-pT bins. No three-group source odds are reported without that allocation.

## Actual factor ownership

The existing W Sample blocks aggregate the nominal primary ttbar and configured
backgrounds. M2 preserves this sample and parent-rate contract across M0–M3.
Therefore its L,C denominator includes every configured nominal source in that
aggregate. The R1c weights act on that aggregate; they are not a ttbar-only
transfer. Complete-cell nominal aggregate ll+lc+cl is conserved exactly.
Alternative truth summaries likewise include the configured alternative primary
and backgrounds. The established-source CSV remains explicitly a signal-only
composition diagnostic and must not be equated with the aggregate parameter
truth. Process-separating W templates is a different architecture change and
is not introduced here.

## Aggregate truth uncertainty

Nominal and alternative template pools share configured background files.
The new M2 total-rate and inclusive-odds summaries include covariance from
exactly shared source filenames and exactly identical ordinary-parent records.
Their stored SumW2 contributes to cross-pool covariance. Disjoint truth flavours
and native cells are summed independently. For a ratio A/N the relative variance
is V_A/A²+V_N/N²−2Cov(A,N)/(A*N); the R1c odds summary adds this expression
separately for one-charm and ll. This leaves exactly zero uncertainty for exactly
identical source pools. Independent primary-only pools retain the independent
source formula. Only cancellation-sized negative variance roundoff is set to
zero; invalid covariance-derived variance fails. Legacy model reference errors
are unchanged. Focused tests cover all three ownership/covariance cases.

## Resumed source-granularity definition

The 2026-10-02 resume explicitly defines M2b with charm-W2 r_j for lc,
charm-W1 r_i for cl and one common denominator L+r_j*lc+r_i*cl. That
definition supersedes the earlier ll-allocation ambiguity discussed above.
No M2b implementation is authorized before M2a injection passes. The current
source-law assessment is R1C_PARAMETERISATION_DECISION.md, with paired
lc/ll–cl/ll source covariance in R1C_PARAMETERISATION_SOURCE.csv here.
Global and two/three charm-pT laws all leave statistically resolved source
residuals; a preferred fit law is not established by those tables.
