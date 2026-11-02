# Current state of the simultaneous calibration, 20 October 2026

Labels: **O** observation, **I** interpretation, **H** hypothesis, **D** decision.
"Linearised" results come from the validated likelihood projector (see README); "exact"
results are TREx fits. All closure numbers are fit-error-only pull RMS, as in the
reference package.

## Continuation audit, 20 October (live recovery)

**O:** Four reference jobs were completed manually after the earlier report:
`/data/leet/FF/campaign_outputs/sim_cali_reference_2026_10_20/`
contains fitted `tt_sh_bnf3`, `tt_hw_bnf2`, `tt_hw_bnf3`, and `z_mg_base`.
The recovered Herwig RooFitResults reproduce the canonical numbers exactly
(status 0, covQual 3). See `w/HERWIG_W_CANDIDATE_SCOREBOARD.csv`.
The corrected `tt_hw_bnf3_wb` workspace job is still running; the queued
`tt_hw_bnf3_r1c_wb` result does not yet exist. Neither is counted as completed.

**D:** The former provisional L2 selection below is withdrawn pending the
simultaneous bias-transfer test. Raw topology comparisons do not settle
universality. No final architecture is frozen by the earlier ranking.
The W-B composition/auxiliary tie and the charm-only Z response must pass
portability and exact validation before selection.

**O:** The Powheg charm-only 0.47 result is LINEARISED, not an exact fit.
The old common+difference result below used all-flavour response directions;
it does not establish that two charm-only modes are needed.

## 1. Validated model state

The reference fits in `Fit/reference/current/` stand unchanged: `tt_sh_bnf3`,
`tt_hw_bnf3` (with `tt_hw_bnf2` historical) and `z_mg_base` / `z_pw_base`, all status 0 and
covQual 3. BNF3 + bLep c/l norms + m_lb split + AX0 remains the common b-side model. Nothing
here touches the b side. In the Herwig linearised projections every W candidate behaves the
same on BNF2 and BNF3; the b-side choice does not interact with the W problem.

## 2. Corrections to the previous interpretation

1. **`tt_hw_sv` is technically invalid.** **O:** its systematic named a single ttbar-only
   `HistoFileUp/Down`, so TREx built both endpoints from one of the five summed
   HistoFiles. Down is not nominal (total −5.9%). For `ll` in CL_90_85_2040_2040 the
   numbers are nominal 30.38, Down 27.41 (ttbar only) and Up 27.22, and the workspace
   OverallSys is High 0.896, Low 0.902. 648 of 1140 samples have Down ≠ nominal. No
   "Cannot find histogram" message is produced, so log checks cannot catch this.
   **O:** the artefact carries about 28% of the candidate's low-pT SFc shift (linearised
   decomposition reproduces the exact shift vector at correlation 0.989).
   **D:** retire the 0.565 number; the corrected candidate is below.
2. **"Conditional-SV" is not an SV mechanism.** **O:** its +1 endpoint sets every (W-pT
   cell, ordered pair) template to the alternative-generator total and only then imposes the
   alternative SV shape at nominal tag fractions. Split exactly:
   * the composition part alone closes SFc (linearised 0.82, α = 1.32 ± 0.18);
   * the SV-shape part alone does nothing (1.76).

   The shape part is what constrains the amplitude: 64% of it cannot be absorbed by
   baseline parameters, against 0.5% for the composition part. That shape information
   comes from one-charm pairs, not ll.
3. **M is not the physical source variable.** **O:** the exact decomposition gives a large
   M-mixture term cancelled by an opposite within-M term (20–40 cell: −3.71 + 2.14 =
   −1.57 pp one-charm). The within-M term sits almost entirely in 0W pairs, at fixed
   "neither leg matched" replacement. In 0W events the one-charm fraction is 37.7%
   (Herwig) vs 18.7% (Pythia) when the hadronic W decays to charm, but 2.8% vs 4.6% when
   it does not. The Herwig 2W deficit (~10 pp) is the same in every max-HyPER-score and
   m_jj bin. The reconstructed score and m_jj distributions are nearly identical between
   generators (60–100 GeV m_jj: 83.0% vs 84.1%).
   **I:** the Herwig M deficit is largely truth-matching/record behaviour. The W's own
   charm jet is selected, but its after-FSR daughter match fails, so mixture and within-M
   count the same jets twice. **D:** no α_M nuisance and no M×D1c programme.
4. **q/g composition does not drive the Zll Powheg failure.** **O:** light-template C×V
   changes alone do nothing for Powheg (2.88 → 3.01) or MG. In light C×V, MG moves as much
   as Powheg relative to Sherpa (60–140, 100–90: χ² 608 vs 485, cosine 0.98) despite having
   Sherpa's gluon fraction; composition-only is rejected at χ² 559/5 there. **D:** the
   QG→C hypothesis of 19 October is rejected.

## 3. ttbar b side

**D:** BNF3 common, unchanged. No new evidence implicates the b side in any open effect.

## 4. Herwig W / charm

| candidate (Herwig, BNF3 unless stated) | method | SFc RMS | comb. RMS | amplitude | max SF err ratio | max \|ρ(nuis,SF)\| |
|---|---|---|---|---|---|---|
| fixed lcl baseline | exact | 1.749 | 1.402 | — | — | — |
| free1c (BNF2) | exact | 0.786 | 0.970 | 1.067–1.094 | 1.82 | 0.85 |
| R1c (BNF2) | exact | 0.953 | 1.011 | 1.075 ± 0.010 | 1.04 | 0.38 |
| tt_hw_sv as built (BNF2) | exact | 0.565 | 0.877 | θ = 0.78 ± 0.06 | 1.02 | 0.40 | invalid |
| W-B corrected, all five HistoFiles | exact | EXACT_WB_SFC | EXACT_WB_COMB | EXACT_WB_ALPHA | EXACT_WB_ERR | EXACT_WB_RHO |
| R1c + W-B corrected | exact | EXACT_RWB_SFC | EXACT_RWB_COMB | EXACT_RWB_ALPHA | EXACT_RWB_ERR | — |
| free1c / R1c / W-B | linearised | 0.778 / 0.955 / 0.580 | 0.955 / 1.015 / 0.845 | as exact | 1.98 / 1.09 / 1.06 | 0.86 / 0.40 / 0.33 |
| **net source composition, α fixed = 1** | linearised | **0.640** | 0.848 | source | — | — |
| net source composition, free | linearised | 0.621 | 0.848 | **1.12 ± 0.18** | 1.23 | 0.58 |
| M-mixture only, free (α = 1 fixed) | linearised | 1.46 (0.71) | 1.25 | 0.15 ± 0.07 | 1.06 | 0.34 |
| within-M only, free (α = 1 fixed) | linearised | 1.75 (2.02) | 1.39 | 0.03 ± 0.07 | 1.01 | 0.15 |

Full table: `HERWIG_W_CANDIDATE_SCOREBOARD.csv`; directions: `w/results/W_DIRECTION_ALIGNMENT.csv`.

* **O:** free1c, R1c, W-B and the net source composition change are one family. In SF space
  the W-B and net-composition responses have cosine 0.99, R1c 0.87, free1c(20–40) 0.83.
  With W-B present, R1c falls to 0.013 ± 0.012 and free1c to ~0 in every cell, so the 1c
  degrees of freedom are redundant.
* **O:** the net composition change taken from the source with no free parameter closes
  Herwig SFc (1.75 → 0.64). Profiled, it lands at α = 1.12 ± 0.18, consistent with the source.
* **O (physical decomposition, M eliminated):** at 20–40 × 20–40 the net −1.57 pp one-charm
  change is −1.84 pp from W→cX events and −0.16 pp from W→light events.
  P(one-charm | W→cX) is 67.1% in Herwig vs 70.5% in Pythia, shrinking with pT
  (60–140 × 60–140: 85.8 vs 86.3%). Herwig W→c daughters carry a light label 5.6% vs 3.8%
  at 20–40, 1.9% vs 1.8% at 60–140.
* **I:** the Herwig SFc bias is a **response/association/acceptance effect of the genuine W charm leg on W-pair
  composition**. The W's charm jet is less often a selected, c-labelled W leg at low pT;
  the available selected-pair table does not uniquely separate acceptance loss, failed matching,
  label association, and replacement. A quantitative fragmentation attribution is not established.
* **H:** charm fragmentation also moves the SV state of one-charm pairs, which would make
  the W-B composition+shape tie physical. It is untested at fixed truth label.
* **O (no-harm):** on the corrected Sherpa reference, a free Herwig-shape composition
  nuisance is pulled to α = −1.75 ± 0.22 and degrades SFc 1.11 → 1.83 (N(0,1) prior:
  1.79). Sherpa's own source composition at α = 1 also degrades it (1.24).
  **D:** no fitted composition nuisance in the baseline model. The charm-composition
  variation enters as an external (refit) modelling systematic on SFc; see §10.

## 5. Light q/g

`light/results/QG_COMPOSITION_STANDARDISATION*.csv`; figure `plots/light_qg_standardised_residual`.

* **O:** at light 90–85, |η|-integrated, Q−1 [%] nominal → common pooled q/g composition:
  * clean PP8 pairing: 4.4 ± 1.6 → 3.3 (20–40), 5.2 ± 2.4 → 3.2 (40–60),
    3.5 ± 2.1 → 0.5 (60–140); error-weighted χ² 14.8 → 6.8 (4 cells), projected removal 38%;
  * calibration pairing (Zll MG): 8.6 ± 2.0 → 7.9, 4.3 ± 2.6 → 3.6, 3.6 ± 2.2 → 2.7;
    χ² 24.0 → 19.4, projected removal 11%.

  The removal fractions are stable within ±5 points across the pooled/ttbar/Zll reference
  mixtures.
* **I:** q/g composition explains roughly one third of the clean same-generator topology
  residual and about a tenth of the residual in the actual calibration pairing. The rest is
  a topology-dependent response at fixed (PartonTruthLabelID) origin.
* **D:** no q/g nuisance and no SFq/SFg split.

## 6. Zll Powheg / MG C×V

`z/results/ZLL_CV_MODE_DECOMPOSITION.csv`, `ZLL_QG_LINEARITY_TEST.csv`.

| Powheg / MG, linearised normal-WP SFl RMS | Powheg | MG |
|---|---|---|
| baseline | 2.88 | 0.92 |
| C×V of light templates only | 3.01 | 0.76 |
| C×V of b templates only | 2.83 | 1.15 |
| **C×V of c templates only** | **0.47** (α 1.06 ± 0.09, ρ −0.47) | 0.74 |
| C only / V\|C only (all flavours) | 1.48 / 2.70 | 0.87 / 1.04 |
| C + V\|C (two free) | 0.09 (α 1.01, 0.99) | 0.04 |
| full C×V own generator (one free) | 0.14 (α 0.99 ± 0.03) | 0.04 (α 1.00 ± 0.02) |
| other generator's C×V | 2.62 | 2.91 |
| common mode (mean) | 1.47 | 1.52 |
| common + (Powheg − MG) modes | 0.14 | 0.04 |

* **O:** the Powheg failure is carried by the charm-template CvsLight×SV mismatch. C and
  V|C must move together because C alone is partly degenerate with SFl (ρ −0.44, α
  pulled to 0.52). The interaction term is irrelevant. One common mode does not port; a
  common mode plus a Powheg−MG difference mode closes both generators with amplitudes
  ±0.49 ± 0.05.
* **I:** MG and Powheg share the Pythia8 shower and hadronisation, but their charm C×V
  directions differ (MG's charm direction fits α = 0.29 in Powheg). The Powheg-specific
  part cannot be assigned uniquely to hard process, shower, matching, radiation, or heavy-flavour treatment
  from this comparison; these configuration differences are entangled.
  Charm-origin labels show only modest differences (more "other" in Powheg at high pT).

## 7. Generator dependence

`generator/TTBAR_SHOWER_ISOLATION.csv` (ttbar, Powheg ME fixed).

* **O:** light 90–85 and 85–77 mistag: Herwig sits between Pythia and Sherpa, carrying
  40–70% of the Sherpa shift. Charm 77–70: Herwig stays near Pythia (−1 to −4%) while
  Sherpa moves −4 to −18%.
* **I:** for light jets the shower/hadronisation is a major part of the Sherpa difference.
  The charm efficiency difference is Sherpa-specific. For the closures, the Herwig W
  problem (charm composition) and the Powheg Zll problem (charm C×V) are both charm
  response problems, from different generator components.
* **O:** hard-W daughter vs jet label: W→c gives a c label 94–99% of the time, u/d/s gives
  light >99% (Pythia, Herwig). Herwig leaks slightly more at low pT, which is part of §4.

## 8. Candidate ranking

See `DECISION_MATRIX.csv`. In short:

1. Zll charm C×V two-mode response (common + difference), constrained. This is the only
   candidate that closes both Zll generators with error inflation ≤ 1.05 and passes the
   injection-free linear checks. It still needs an exact fit and an injection.
2. ttbar charm-composition variation, as an external systematic only: it closes Herwig at
   its source amplitude but fails Sherpa no-harm as a fitted nuisance.
3. W-B corrected (exact): best empirical closure, but its amplitude constraint relies on an
   assumed composition:shape ratio. Diagnostic only.
4. R1c, free1c: redundant subsets of 2–3; free1c has ×2 error inflation. Rejected.
5. α_M, q/g nuisances, V-only, C-only: rejected (wrong direction, no SF effect,
   non-portable, or degenerate).

## 9. Light universality

**Historical provisional decision (superseded): L2 for the first combined fit.**
The earlier suggestion to separate effective SFl for ttbar and Zll was premature. Light 90–85 Q−1 is 4–9% at low pT in the calibration pairing (2–4σ), and only ~10%
of it is removable by q/g matching. Whether this discrepancy transfers into SFc or survives corrected background responses must be measured
in the simultaneous likelihood. **D:** test L0 first; select L1 or L2 only with combined closure evidence.

## 10. Earlier provisional architecture (not validated or frozen)

* **b:** BNF3, bLep c/l norms, m_lb split, AX0 (unchanged).
* **W:** fixed shared lcl composition with no fitted composition nuisance. The SFc
  modelling systematic comes from a refit with the charm-composition variation (net
  Herwig−Pythia composition per W-pT cell and ordered pair, ε-neutral, applied to all five
  HistoFiles).
* **Zll:** the current `cvsl_all_hier3_65` model plus one constrained charm-template C×V
  response (common mode) and, if the exact test confirms it, the Powheg−MG difference
  mode. Both are parent-preserving within each (pT, PCBT, flavour) parent.
* **Light:** separate effective SFl per topology (L2).
* **Combined fit:** SFb and SFc shared. Run only after the Zll exact two-mode check passes.

## 11. Remaining steps, dependency-ordered

1. Exact Zll fits: charm C×V two-mode response for Powheg and MG, built in all seven
   HistoFiles with Down = nominal by construction, plus ±1 injections. *Blocks the Zll
   decision.*
2. Exact Herwig and Sherpa refits with the charm-composition variation applied as a fixed
   template shift, to size the SFc systematic. *Blocks the W systematic size, not the
   model.*
3. A charm-fragmentation check at fixed truth label: SV state of W c-legs in W→cX events,
   Herwig vs Pythia, from the v2 source table plus a SV-mass axis if needed. *Refinement;
   decides whether the W-B tie is physical.*
4. Combined fit with L2 light and the shared b/c structure; then L1 as a comparison.

## 12. Not to pursue

BNF4+, AX1, α_M / M×D1c, free1c grids, V-only or C-only Zll nuisances, q/g nuisances or
SFq/SFg, light-template C×V modes, more η/pT rebinning, combined fit before step 1, any
reuse of the 0.565 `tt_hw_sv` number.

## 13. Blockers

* D1c cannot be joined to direct M: the MC23E W source trees have no GN2 pc/pu, and the
  compact D1c parents have no M. This no longer blocks anything, because M is not the
  physical variable.
* The origin × C×V Zll joint table would need a FastFrames pass. It is no longer needed,
  because the light C×V has no SFl effect and the composition hypothesis fails the
  three-generator linearity test.
