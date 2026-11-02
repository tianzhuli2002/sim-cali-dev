# Final factorised ttbar response decision — 22 October 2026

**Decision. Retain BNF3 + m_lb + AX0/A90–X90 + existing bLep c/light controls
+ existing per-cell Norm_W_lcl. Retain Herwig and corrected Sherpa as external
alternative-model refits with full correlated SF shifts.** No common W nuisance
passes the projector gate. No new exact fit, forward workspace, or production
nuisance is warranted. Zll remains frozen.

This decision is about the tested, source-supported compact architecture. It is
not a theorem excluding every possible parametrisation of generator dependence.
The prescribed stopping point has been reached; further free flavour rates or
SV parameters are not justified by these results.

## 1. Live state

**Observation.** Branch `refactor/p2-full-architecture` contains extensive
pre-existing modified/untracked work. It was preserved. `Fit/reference/current`
points to `2026-10-20`; its corrected-Sherpa reference explicitly uses Sherpa SL
plus fixed Pythia DL. See `CURRENT_STATE.md`.

Two saved BNF3 likelihoods were read: 868 bins each, 784/884 floating coordinates
(Herwig/Sherpa), baseline status 0 and covQual 3. The exact reference RMSb/RMSc
are approximately 0.934/1.749 and 1.122/1.085. New projector scores use its Fisher
covariance and October 22 truth loader, giving 0.915/1.745 and 1.106/1.105.
These small scorer/covariance differences must not be interpreted as a new fit.

## 2. Evidence reused

- `Fit/reference/current/FITS.csv` and its explicit settings/config pointers.
- `2026-10-16-corrected-sherpa-closure/results/TTBAR_MODEL_COMPARISON.csv`:
  exact free1c/R1c and their corrected routing.
- October 20 `w/source/W_ROLE_SOURCE_{Pythia,Herwig,Sherpa}SL.csv` (v2), provenance,
  `w/results/W_MIXTURE_WITHINM_DECOMPOSITION.csv`, and
  `w/results/W_COMPOSITION_SHAPE_PORTABILITY.csv`.
- October 16 conditional-response code and exact Run-3 `pTSplits` histograms;
  October 20 validated `tools/linear_projection.py`.
- October 22 `ttbar/w_residual_space.py`, saved BNF3 likelihoods, source/truth
  loader, previous projector validation and generator-systematic vectors.

No event rescan, new ntuples, Zll fit, BNF scan, AX scan or quality split was run.

## 3. Historical exact1c audit

**Observation.** `ttbar/ONE_CHARM_HISTORY_AUDIT.csv` audits 28 retained settings:
19 healthy historical Herwig results, one pre-correction Sherpa result, and eight
without an exact output at their configured path. Four October exact free1c/R1c
results are added as separate rows. Missing scores remain missing, never zero.
The audit records paths, fitted parameters, priors, correlations and scope.

`exact1c` is the observed score
`(1-c1)c2+c1(1-c2)` for per-leg CvsLight scores. `exact1c_vs_ll` divides it by
that score plus `(1-c1)(1-c2)`. Splitting at e.g. 0.625 supplies score×SV
observation information; it is not a total-preserving 1c nuisance.

Recovered Herwig score configurations can have good historical closure, e.g.
RMSb/RMSc 0.581/0.657 for the two ordered parents. Their underlying one-charm
normalisation correlations with SFc reach ~0.85. Those September scores use a
different baseline/orientation and cannot be substituted for October BNF3.

The retained `ttbar_sherpa_blep_source_one_charm.ini` result predates corrected
Sherpa-SL/fixed-DL routing. It is labelled `EXACT_UNCORRECTED_SHERPA`, not scored
against Herwig truth and not accepted as corrected-Sherpa evidence. No genuinely
distinct exact1c result improving **corrected** Sherpa was recovered from the
specified October settings/configs and retained configured outputs.

**Decision.** There is no overlooked successful corrected-Sherpa exact1c result
to resurrect. Historical output absence is not evidence that an unrun score
partition must fail. The pure inclusive composition branch is rejected by its
actual corrected October fits, not by this absence.

## 4. Algebraic classes

See `ttbar/ONE_CHARM_MODEL_EQUIVALENCE.md` for equations and code ownership.

1. Shared parent: fixed ll:lc:cl, existing Norm_W_lcl.
2. Factorised/free1c: multiply lc/cl by charm-leg-pT R; ll unchanged at fixed
   parent B; lc/cl tied by the charm leg. Historical three groups and modern four
   groups differ in scope.
3. Inclusive R1c/C1: ll weight `1/(1-f+r f)`, lc/cl weight `r/(1-f+r f)`;
   exact native pair-pT parent conservation, global r=exp(theta).
4. D1c migration: low/high odds inside each fixed flavour/pT/PCBT sample; invalid
   child unchanged; global or per-PCBT-parent amplitude and explicit priors.
5. exact1c/max-D1c score observation splits: no new response parameter by
   themselves. Truth/fixed/prior changes do not define new mechanisms.

**Interpretation.** A single global multiplicative R with a completely free
per-cell parent is algebraically equivalent to total-preserving R1c after
redefining the parent. pT-dependent R, different attachments and constraints
can break that equivalence. D1c migration is a conditional observation response,
not inclusive ll↔1c migration. No extra algebraic R1c rerun was performed.

## 5. Explicit source factorisation

For each native pT-pair parent, the exact source decomposition is

`C_ks = N [P_Py(k)-P_G(k)] P_G(s|k)`

`Q_ks = N P_Py(k) [P_Py(s|k)-P_G(s|k)]`.

Thus C+Q reproduces the finite source difference at fixed lcl total. C includes
the full measured ll/lc/cl composition (including any orientation difference).
The tested C1 is its restricted tied lc+cl versus ll contrast. For C2 we further
condition on ordered PCBT/raw child, so **no PCBT parent probability changes**.
A free within-pair PCBT response would otherwise reproduce tagging-SF freedom.

**Observation.** In `ttbar/SOURCE_FACTORIZATION.csv`, after the baseline likelihood
projection, source-response norm-squared decomposes as:

| generator | composition norm² | conditional norm² | cross term | total norm² | additive C / Q shares |
|---|---:|---:|---:|---:|---:|
| Herwig | 24.60 | 342.89 | +21.36 | 388.84 | 9.1% / 90.9% |
| corrected Sherpa | 17.35 | 189.49 | +72.58 | 279.42 | 19.2% / 80.8% |

The shares use `<C,C+Q>/||C+Q||²` and its Q counterpart, assigning half the
cross term to each. These are **source-response shares in this metric**, not
independent variance fractions or fractions of the remaining SF bias. Q includes
PCBT response; it cannot all be promoted to an auxiliary nuisance.

Primary Run-3 source C1 amplitudes, weighted over native cells, are
Herwig +0.05536 ±0.00189 and Sherpa −0.03489 ±0.00463. These are log-odds in the
current alternative-model→Pythia-data orientation. The cell ranges are
[+0.0282,+0.1163] and [−0.0699,+0.0413]. The uncertainties hold averaging weights
fixed; the CSV retains the individual cell values.

## 6. Conditional portability and finite MC

Two independent resolutions were used; neither changes the likelihood:

- Full Run-3 fitted observable bins: exact source histogram edges and errors,
  background/DL routing explicit. Conditional shapes preserve each
  pair×native-pT×ordered-PCBT/raw-child source total. Common-support exclusions
  are recorded in `CONDITIONAL_SOURCE_SUPPORT.csv`.
- Matched **SL-only** role tables: pool native pT cells within low×low,
  low×high and high×high, holding pair and ordered PCBT fixed. SV states map to
  fitted bins `(none, both, W1only+W2only)`. Raw-GN2 children share their source
  parent's conditional response; that missing conditioning is explicit.
  The shape is an exponential tilt normalized inside each actual primary
  ttbar sample. Backgrounds and fixed DL receive no response.

**Observation.** Fine-bin raw conditional cosines are only +0.064/+0.101 in the
Herwig/Sherpa profiled Fisher metrics, but much of the norm is source-MC noise.
For example Herwig-metric norm²/noise are 50.4/38.3 (H) and 270.9/203.0 (S).
Noise-subtracted subgroup estimates can exceed [-1,1] or become undefined;
these are explicitly retained as unstable estimates, not clipped into evidence.
See `FULL_TEMPLATE_CONDITIONAL_PORTABILITY.csv` and `CONDITIONAL_MC_NOISE.csv`.

The decisive matched-SL, pT-pooled conditional results are:

| group | cosine in H metric | cosine in S metric |
|---|---:|---:|
| low×low | −0.376 | −0.741 |
| low×high | −0.362 | −0.764 |
| high×high | +0.172 | +0.213 |
| global | −0.252 | −0.562 |

`CONDITIONAL_RESPONSE_PORTABILITY.csv` includes flavour subgroups, norms,
effective counts and dominant likelihood bins. Common support covers 99.360%
(H) / 99.355% (S) of fitted auxiliary primary yield. The omitted ~0.65% has
explicit zero/signed or insufficient source support, not a unity physics
substitution. It is held outside this **screen**, not accepted as a production
endpoint prescription. The smallest retained coarse parent Neff is 26.1.

**Interpretation.** There is a substantial conditional component outside a
single common direction. Opposite nuisance signs remain allowed: a negative
cosine alone is not rejection. Even the sign-oriented common direction leaves
about 40% of each generator's raw source conditional norm² orthogonal in the
Sherpa metric. The earlier +0.997/+0.972/−0.778 result was a different joint
SV×charm-PCBT statistic without this conditioning. Its high×high reversal is
real for that statistic; it does not establish a pure-SV high-pT mechanism.
Fine-bin Herwig high×high signal is too weak after noise subtraction to make
that stronger claim.

**Decision.** A high-pT extension is not justified solely by the old sign flip.
Test the joint common-mode likelihood before interpreting amplitudes.

## 7. Joint projector: the decisive test

**Hypothesis tested.** One primary-lcl composition contrast plus one common
conditional auxiliary response can recover both generator sources with the same
nuisance definitions.

C1 uses primary-source pretag fractions and acts only on primary ttbar.
C2 uses the same SL-source-defined tilt function for both generator models,
normalized inside each primary source sample. The source basis is fixed before
profiling. Source-normalized equal-weight sum and difference orientations were
both screened, allowing opposite generator amplitudes. There is still only
**one** C2 parameter in each candidate; this is not a per-generator free shape.

**Observation.** All entries below are linearised Fisher scores, not new exact fits.

| candidate | H RMSb | H RMSc | S RMSb | S RMSc |
|---|---:|---:|---:|---:|
| BNF3 | 0.915 | 1.745 | 1.106 | 1.105 |
| C1 only | 1.070 | 0.959 | 1.001 | 1.767 |
| C2 common sum only | 0.915 | 1.743 | 1.103 | 1.111 |
| C1 + C2 common sum | 1.085 | 1.023 | 1.000 | 1.746 |
| C1 + C2 common difference | 1.025 | 0.876 | 0.996 | 1.803 |
| C1 + **own-generator** conditional oracle | 1.009 | 0.941 | 1.092 | 0.989 |

The oracle row uses different full-bin C2 shapes for H and S. It is an
optimistic mechanism diagnostic, **not a universal candidate**.

For the common difference basis (best Herwig charm result):

| quantity | Herwig fitted | Herwig source | Sherpa fitted | Sherpa source |
|---|---:|---:|---:|---:|
| theta_comp | +0.0543 ±0.0127 | +0.0554 ±0.0019 | −0.1429 ±0.0175 | −0.0349 ±0.0046 |
| theta_cond | +0.594 ±0.210 | +0.917 ±0.147 | +0.156 ±0.342 | −2.371 ±0.393 |

Source C2 errors propagate Sumw2 with the measured common basis held fixed.
They do not include basis-construction uncertainty. Shared source/fit MC means
these are not independent errors for a formal significance calculation. The
Sherpa C1 estimate is also beyond **every** native-cell source amplitude,
so changing source averaging weights cannot explain it.

H/S comp–cond correlations are −0.641/−0.778. Maximum SF correlations are
0.528/0.425 for C1 and 0.383/0.360 for C2. Median SF error ratios are
1.0012/1.0015, maxima 1.180/1.106. Worst SF pulls are 2.146/2.917;
residual Poisson quadratic scores are 404.7/864.4 (baseline 475.6/1001.5).
These scores are diagnostics, not calibrated goodness-of-fit p-values.

The common sum fails too: Sherpa theta_comp −0.134±0.011 and RMSc 1.746.
Its apparently reasonable positive conditional amplitude cannot repair closure.

**Observation.** With each generator's own full-bin C2, the joint fitted
(theta_comp,theta_cond) are H (+0.0507±0.0104,1.042±0.137) and
S (−0.0361±0.0142,1.071±0.096), compatible with their source values.
This explicitly resolves the omitted-variable concern: judging C1 in isolation
was misleading. It does not establish a common source response.

**Decision.** Both common orientations fail the simultaneous physics/closure
gate. A reduced RMS for one generator cannot authorize an exact campaign.
See `JOINT_COMP_COND_PROJECTION.csv`, `UNIVERSAL_CONFIG_SCOREBOARD.csv` and
`DECISION_MATRIX.csv` for all errors, correlations, source amplitudes and pulls.

## 8. Exact results and implementation audit

No new exact candidate passes the gate, so **zero new exact fits** were run.
The exact BNF3 and October historical fits were reused. No new TREx Systematic
block or endpoint file was produced; therefore endpoint completeness, pruning,
Hesse or bound saturation cannot be claimed for a nonexistent candidate.
The source calculations enforce explicit axes, finite contents/errors,
disjoint full−DL Sumw2 subtraction, and C2 conservation. All common-mode
linearised total predictions remain positive. Source C2 conservation is
better than 8×10⁻¹⁷ relative.

## 9. Final forward direction

Not run: no universal architecture survives to approval. Current-workspace
screening uses alternative model→Pythia data. It cannot be advertised as final
Pythia model→Herwig/corrected-Sherpa pseudo-data closure. That limitation does
not turn a rejected candidate into an approved architecture.

## 10. Final ttbar configuration

**Decision.** Freeze the stated BNF3 architecture and its existing normalisation,
m_lb, complement and bLep controls. No generator-specific free ll/lc/cl rates,
new BNF bins, complement mode or arbitrary SV parameter is added. Existing
reference settings remain authoritative. No production source/config was edited.

## 11. Rejected and conditional branches

- Pure C1/free1c/R1c: corrected Sherpa deterioration already exact; this audit
  adds no distinct portable exact1c loophole.
- Common C1+C2: fails Sherpa closure and independent source-amplitude checks,
  including when opposite conditional signs are permitted.
- Generator-specific C2 oracle: demonstrates factorisation but has different
  response definitions; cannot serve as the eventual common data nuisance.
- pT extension: not licensed, because the global mode is not physically
  successful for Sherpa and failure is not isolated to high×high.
- lc/cl orientation and b leakage: **not established as required**. Their
  conditional gate was not reached; no extra freedom is introduced.
- M/association, W quality, old partial-HistoFile SV result, corrected
  Herwig-derived W-B transport, AX/BNF scans: previous rejections retained.

There is no claim that every possible observation partition, lc/cl response
or b-leakage model has been independently excluded. None has evidence sufficient
to override the specified stopping rule.

## 12. Modelling-systematic fallback

Use two alternative-model data refits and retain the full correlated SF shifts,
across flavour×pT×PCBT. Do not replace them by independent per-bin uncertainties.
Existing expected MC/MC bias vectors and fit correlations are in
`../2026-10-22-final-mcmc-closure/ttbar/GENERATOR_SYSTEMATIC_VECTORS.csv` and
`GENERATOR_SYSTEMATIC_CORRELATION_{herwig,sherpa}.csv`.
Those are closure-derived expected sizes, **not completed data-refit shifts**.
Actual data refits, nominal MC/MC correction and final uncertainty packaging
remain the established downstream modelling workflow. No vectors are fabricated
or copied into another large output tree here.

## 13. Code and output paths

All new material is under `Fit/2026-10-22-ttbar-final-factorised-response/`:

- `ttbar/history_audit.py`: retained settings/exact-output recovery.
- `ttbar/factorised_screen.py`: full-template source decomposition, primary C1,
  conditional response, source-MC noise and own-generator joint diagnostics.
- `ttbar/sl_source_screen.py`: matched-SL conditional tilt, common source bases,
  simultaneous projector, conservation and positivity diagnostics.
- `ttbar/finalise.py`: combined decision tables, validation summary, three plots.
- Named audit/source/projection tables and `VALIDATION.json` are the numeric record.
- `plots/conditional_portability.png`, `closure_and_source_amplitudes.png`,
  `SF_pulls.png` are the only new decision plots.

Files removed: none. Existing physics validations and production interfaces are
retained. Zll definitions, selections, efficiencies, binning and normalisation
choices were not changed.

## 14. Reproduction and validation

From Fit, initialise the required environment, then use exact paths:

```bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export MPLCONFIGDIR=/tmp/matplotlib
TTBAR_CAMPAIGN=/home/leet/FF/sim_cali_test/Fit/2026-10-22-ttbar-final-factorised-response
python "$TTBAR_CAMPAIGN/ttbar/history_audit.py"
python "$TTBAR_CAMPAIGN/ttbar/factorised_screen.py"
python "$TTBAR_CAMPAIGN/ttbar/sl_source_screen.py"
python "$TTBAR_CAMPAIGN/ttbar/finalise.py"
```

All four scripts were executed on real retained inputs. Source files, classes,
exact axes, finite Sumw/Sumw2 and shapes are checked; baseline status/covQual,
nontrivial finite scores, positive common-mode linear predictions, >99% source
support and machine-precision conservation passed. The scripts and output schemas
were inspected, Python compilation passed (with bytecode directed to `/tmp`),
and `git -C /home/leet/FF/sim_cali_test diff --check` passed.
The reproduction is deterministic; it updates this campaign's derived CSV/plots
and does not modify ROOT inputs, old campaigns or production settings.

## 15. Genuine limitations

- The fine-bin full-template portability comparison uses the existing H-full
  versus S-SL likelihood populations and is MC-noise dominated. It is diagnostic,
  not the sole rejection argument. Matched SL tables supply the separate screen.
- Source tables are MC23E; likelihood histograms are Run 3. No campaign-transfer
  uncertainty or new conditioning inside raw-GN2 children was inferred.
- SV availability is resolved by the SL tables; mass within an SV state is not.
  Full-template own-generator oracles include that extra information but are not
  a portable data nuisance. The two tests are not numerically identical.
- About 0.65% of auxiliary primary yield lacks supported conditional source
  probabilities. No production endpoint is prescribed for it.
- Source weighting/basis errors and fit errors share MC. Reported uncertainties
  are diagnostic, not a full joint sampling model. No formal exclusion theorem
  for every possible low-dimensional architecture follows from two generators.
- No new exact/forward fit or actual data modelling refit was needed or performed.

**Final decision.** The physical decomposition is useful and the joint oracle
check succeeds. The evidence does not support replacing the generator alternatives
by one compact, source-identified common W nuisance architecture. Freeze BNF3 and
propagate the external Herwig/corrected-Sherpa modelling refits.
