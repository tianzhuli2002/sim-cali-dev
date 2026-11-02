# Final MC→MC closure: Zll freeze and the ttbar universal-configuration decision

22 October 2026. Continuation of `2026-10-20-causal-integration/` and `2026-10-22-architecture-audit/`.

Evidence classes:

* **EXACT**: RooFit/TREx fits of serialized workspaces.
* **LINEARISED**: one-Newton-step projector, validated against exact fits.
* **SOURCE**: generator truth tables.

Pulls are fit-only unless marked "ind." (fit ⊕ direct-truth MC error, combined independently).

## 1. Recovered live state

* **Branch and jobs:** branch `refactor/p2-full-architecture`; no jobs were running. The dead W-B
  TREx jobs were not relaunched.
* **Latest products:** `2026-10-22-architecture-audit/` (C6/C7 coherent stresses, AZT).
* **Exact Zll references:** exact standalone Zll workspaces
  `causal_integration_20_10/z_charm_cv_powheg_logit/exact_*_rate_linear_root637_copy2`
  (C×V, SFb/SFc fixed at truth).
* **ttbar references:** `sim_cali_reference_2026_10_20/tt_hw_bnf3` and the K1 corrected-Sherpa BNF3
  fit.
* **Prior exact W fits:** exact R1c and one-charm fits for both generators exist in
  `2026-10-16-corrected-sherpa-closure/results/TTBAR_MODEL_COMPARISON.csv`.
* **Live-file finding:** the charm C×V `Regions:` list contains only the five `SCORE_*` intervals.
  HIER3 (65–0) was never in its support.

## 2. Reused vs new

**Reused:**

* exact Z and ttbar workspaces/fits;
* linear projector;
* source tables `W_ROLE_SOURCE_*` and `W_QUALITY_SOURCE_*`;
* truth tables;
* audit scorer;
* exact AZ C6/C7;
* exact R1c/free1c.

**New:**

* HIER3 diagnosis and Z screen;
* 12 exact standalone Z fits;
* 6 exact product fits (C0/C6/C7 × AZB/AZBG);
* ttbar residual rank and physical-mode screen;
* 7 exact ttbar refits (M0 ×2, A, B ×2, fine-B ×2 of which the Sherpa one is invalid);
* W-quality diagnostic;
* plots.

## 3. Zll 65–0 information and parameterisation

* *Observation:* the data-only σ(SFl65) in the oracle-free C0 combination is 0.34, 0.28, 0.15 and
  0.18 (20–40, 40–60, 60–140, 140–400 GeV).

| Option | Outcome |
|---|---|
| Free | Healthy for Powheg; MG 40–60 hits the 0.5 bound in standalone and in C7. |
| Fixed at 1 | Biases up to 3.7σ (truths 0.82–1.02) with zero uncertainty. |
| Log-Gaussian, width 0.2 | Closes both: SFl65 RMS ind. 0.53 Powheg, 0.56 MG. No limits; C0 max error ratio 1.10. |
| Neighbour-tied | Worsens MG (−2.2σ); MG's 70–65 and 65–0 light truths differ by 12%. |

* *Decision:* **Z65-C, log SFl65 ~ N(0, 0.2)**. The width is fixed by the generator spread of
  exclusive 65–0 light truths and is not tuned. 0.1/0.3 were scanned coarsely: 0.1 over-constrains,
  0.3 is equivalent.

Table: `zll/SFL65_COMPARISON.csv`; plot: `plots/zll_sfl65_strategies.png`.

## 4. `SFc_pcbt65_60_140` diagnosis

* *Observation:* released in the exact standalone Zll fit, the coordinate moves +0.279 (Powheg)
  and +0.281 (MG), each 4.4σ.
  * By residual flavour, truth-b gives +0.288/+0.263 (RAW_HIGH and RAW_LOW_C_HIGH), truth-c
    +0.012/−0.043 and truth-light +0.030/+0.056.
  * Pre-fit, the Sherpa b child×SV vector in 65–0 differs coherently from both Py8 samples:
    high-SV-mass is −6%, no-SV is +10…20%, and |z| reaches 22. The b parent rate is unchanged.
* *Interpretation:* a b-template conditional shape response in the b-dominated interval is
  absorbed by the charm (or light) SF of the charm-like child. That explains why the bias appears
  only with Py8 Z data.
* *Hypothesis (not tested):* Sherpa vs Pythia8 b-hadron decay/SV reconstruction.
* *Decision:* add one parent-preserving `Zll_BottomCV65_PowhegLogit` mode. This is a genuinely new,
  specific residual, not a second charm C×V mode.
  * Rejected: charm C×V extension to HIER3 (β = 0.7 ± 0.55), b C×V on all intervals (not portable),
    a parent-rate mode (no rate mismatch), and an MC-stat treatment (|z| ≫ stat).

Table: `zll/HIER3_65_CHARM_DIAGNOSIS.csv`, `HIER3_65_PREFIT.csv`; plot:
`plots/zll_sfc65_60_140_decomposition.png`.

## 5. Final Zll configuration

**AZBG** = Sherpa templates + exact charm C×V + bCV65 + log SFl65 ~ N(0, 0.2).

| Fit | Result | Status |
|---|---|---|
| Standalone (oracle b/c) | Powheg normal SFl 0.374 ind., SFl65 0.53; MG 0.786 / 0.56. β = 0.99 ± 0.04 / 1.07 ± 0.03 | 0/0/3 |
| Oracle-free coherent C6 | tt SFc 1.07, Z SFc 1.17, Z SFl 0.54 (from 1.62 / 1.65 / 0.92 with AZ) | |
| Oracle-free coherent C7 | 1.33 / 1.48 / 1.13 (from 1.94 / 1.88 / 1.30) | |
| C0 | median error ratio 1.004, max 1.10 | 0/0/3 |

* No parameters at limits in any AZBG fit. bCV65 workspace audit: 200 rows, parent sum preserved to
  3e-16, endpoint equals the Powheg shape to 4e-16, all cells positive.
* Answers: C×V retained; Powheg closure kept; MG no-harm kept; **Zll frozen**.
* Remaining Z tension (out of scope, documented): Z SFb (ME-dependent Z b production; SFb comes from
  ttbar), ttbar SFl 1.5 (AZT topic).

## 6. ttbar generator residual space

* *Observation:* the SF-bias vectors after BNF3 have χ² 61 (Herwig) and 79 (Sherpa) in their
  Schur-complement Fisher metric. Their Fisher cosine is −0.05 (charm block −0.23), and the 2×2 Gram
  splits 57% / 43%.
* *Interpretation:* the effective rank is 2. The two alternatives' closure failures point in nearly
  orthogonal SF directions.

Table: `ttbar/GENERATOR_RESIDUAL_RANK.csv`; plot: `plots/ttbar_residual_space_and_modes.png`.

## 7. Physical W-response modes

Both modes use one global log-odds amplitude, conserve the parent total within each W-pT cell, and
are built on each model's own templates.

* **A, c-retention:** selected one-charm (lc+cl) ↔ ll. It is identical to the global R1c and is new
  freedom, because `Norm_W_lcl` scales ll+lc+cl together.
* **B, association:** truth-matched 2W ↔ non-2W, with the model generator's P(pair | M); PCBT and SV
  given the flavour stay nominal.

Code: `ttbar/w_residual_space.py`.

## 8. W-quality result

HyPER max score ≥ 0.5 vs < 0.5 is a genuine assignment-quality handle (Pythia correct-W 0.59 → 0.78).

* The one-charm generator shift is not concentrated at low quality: Herwig −1.08 / −0.70 pp,
  Sherpa +1.06 / +1.86 pp (low / high).
* The m_jj window gives no common pattern either.
* Sherpa's score distribution itself differs by −13 pp in the high-quality fraction. That is a
  reco-level difference, but not a discriminator of the mechanism.
* *Decision:* drop the split; it would also need new production.

Table: `ttbar/W_QUALITY_DIAGNOSTIC.csv`, `W_QUALITY_SHIFT_TESTS.csv`.

## 9. Projector screening

The projector reproduces the exact baseline, +A, +B and free1c to ≤0.05 RMS and ≤0.01 in amplitude.

| Candidate | Herwig SFc | Sherpa SFc | Minimax |
|---|---|---|---|
| BNF3 | 1.75 | 1.11 | 1.75 |
| + A | 0.96 | 1.78 | 1.78 |
| + B | 1.26 | 1.18 | 1.26 |
| + A + B | 1.03 | 1.73 | 1.73 |
| A fixed at its true amplitude | 1.05 | 1.19 | 1.19 (not a fit) |

Table: `ttbar/PHYSICAL_MODE_PROJECTIONS.csv`.

## 10. Exact Herwig/Sherpa comparison

These are RooFit refits of the TREx BNF3 workspaces (M0 reproduces TREx to ≤4e-5), all 0/0/3.

| Candidate | Herwig SFc | Sherpa SFc | Fitted amplitude (H / S) | True generator response (H / S) | Max error ratio |
|---|---|---|---|---|---|
| BNF3 | 1.75 | 1.08 | | | |
| + A | 0.98 | 1.74 (exact TREx R1c) | +0.074 ± 0.009 / −0.129 ± 0.010 | +0.041 / −0.044 | |
| + B | 1.32 | **1.22** | +0.114 ± 0.043 / **−0.384 ± 0.065** | +0.417 / +0.044 | 1.08 / 1.21 |

The fine-granularity B variant hit its positivity limit (sparse Sherpa-SL source). It is invalid and
kept only as a labelled record.

Table: `ttbar/UNIVERSAL_CONFIG_SCOREBOARD.csv`; plot: `plots/ttbar_universal_mode_closure.png`.

## 11. Universal ttbar decision

* *Observation:*
  * A over-pulls 1.8–2.9× and breaks Sherpa.
  * B's fitted amplitude is ~7σ from the true association change, with the wrong sign for Sherpa,
    and it worsens Sherpa.
  * A+B breaks Sherpa.
* *Interpretation:* the residual is rank 2 with near-orthogonal directions, and neither physical mode
  is data-identified at its true amplitude.
* *Decision:* **Outcome B. No universal nuisance model.**
  * BNF3 + B has the best minimax number (1.32), but it is rejected on physical identifiability
    (amplitude incompatibility, Sherpa degradation). Under the stopping rule it is a fit knob, not a
    physical response.
  * Answers to 11–14: one mode is not sufficient, two are not sufficient, and the best balanced
    physical configuration is BNF3 itself.

## 12. Generator-systematic fallback

* Central model: BNF3. Herwig and corrected Sherpa are two separate, correlated alternative-model
  refits.
* `ttbar/GENERATOR_SYSTEMATIC_VECTORS.csv` holds the expected ΔSF = SF_fit − truth.
  * Herwig: RMS 1.27 σ_ind., max |Δ| 0.175 at `SFc_pcbt65_60_140`.
  * Sherpa: RMS 0.91, max 0.34 at `SFc_pcbt65_20_40`.
  * Fit correlations are in `GENERATOR_SYSTEMATIC_CORRELATION_<gen>.csv`.
* Keep the flavour × pT × PCBT correlations; eigen-compress only for CDI.
* Mode A at ± the generator spread is a candidate *interpretation* of the Herwig part, not a fit
  parameter.

## 13. Rejected alternatives

| Alternative | Reason |
|---|---|
| Charm C×V on HIER3 | no effect |
| b C×V on all intervals | not portable |
| SFl65 free / fixed / neighbour-tied | bound pathology / bias / MG degradation |
| Mode A, B, A+B as fitted NPs | see §11 |
| Fine B | MC-stat artefact |
| W-quality region split | not discriminating; needs production |
| pT tilt | failure is sign/scale between generators, not a pT trend |
| free1c | 4 NFs, error ×2, still fails Sherpa (1.42) |
| BNF4+/AX1, W-B relaunch, new SV/q/g scans | out of scope by evidence |

## 14. Configs, scripts, outputs

All under `Fit/2026-10-22-final-mcmc-closure/` unless stated.

| What | Where |
|---|---|
| Zll model code | `tools/zmods.py`, `tools/zcommon.py` |
| Zll diagnosis | `zll/hier3_charm_diagnosis.py` |
| Zll screen | `zll/zll_screen.py` |
| Exact standalone Z | `exact/zll_exact.py` → `exact/zll_standalone/` |
| Combined fits | `2026-10-20-causal-integration/combined/roo_joint_exact_stress.py --architectures AZB,AZBG` → `exact/combined_zfinal/` (scores in `scores_c6c7/`, `C0_UNCERTAINTY_RATIOS.csv`) |
| ttbar | `ttbar/w_residual_space.py`, `ttbar/w_quality_diagnostic.py`, `ttbar/scoreboard_and_systematics.py`, `exact/ttbar_mode_exact.py` → `exact/ttbar_modes/` |
| Plots | `plots/make_decision_plots.py` |

## 15. Reproduction

```bash
cd /home/leet/FF/sim_cali_test/Fit && source setup.sh
C=2026-10-22-final-mcmc-closure
python $C/zll/hier3_charm_diagnosis.py                       # seconds
python $C/zll/zll_screen.py                                  # seconds
python $C/exact/zll_exact.py --generators Powheg,MadGraph --variants M0,B,BF,BG0.1,BG0.2,BG0.3   # ~1 min
for A in AZB AZBG; do                                        # ~6 min per fit
  python 2026-10-20-causal-integration/combined/roo_joint_exact_stress.py --scenarios C6,C7,C0 \
    --architectures $A --output-dir $C/exact/combined_zfinal/$A; done
python $C/tools/score_combined.py $C/exact/combined_zfinal/scores_c6c7 \
  2026-10-22-architecture-audit/coherent/C6/C6_AZ_RooFitResult.root \
  2026-10-22-architecture-audit/coherent/C7/C7_AZ_RooFitResult.root \
  $C/exact/combined_zfinal/AZB/C{6,7}_AZB_RooFitResult.root $C/exact/combined_zfinal/AZBG/C{6,7}_AZBG_RooFitResult.root
python $C/ttbar/w_residual_space.py                          # ~1 min
python $C/ttbar/w_quality_diagnostic.py
for g in herwig sherpa; do for m in M0 B; do python $C/exact/ttbar_mode_exact.py --generator $g --mode $m; done; done
python $C/exact/ttbar_mode_exact.py --generator herwig --mode A
python $C/ttbar/scoreboard_and_systematics.py
MPLCONFIGDIR=/tmp/matplotlib python $C/plots/make_decision_plots.py
```

## 16. Remaining genuine limitations

* **bCV65 source and portability.** bCV65 is derived from Powheg. Its portability is shown only to
  MG, another Py8 sample.
  * For real data it acts as a Sherpa-vs-Py8 shower response with a unit prior.
  * Under the intended data strategy (MG yields mapped onto Sherpa templates) it should be re-derived
    around that reference with the same builder.
* **Exactness of the RooFit-native modes.** bCV65 and the ttbar A/B tests are RooFit-native
  (code-0 linear, per-sample factors), not TREx `Systematic:` blocks.
  * A production TREx implementation must keep linear rate interpolation (as for the charm C×V
    clone) and all seven HistoFiles.
* **ttbar convention.** The closures fit the alternative-generator model to Py8 data. The mirror
  (Py8 model) was not rebuilt; first-order equivalent.
* **Truth definitions.** The combined-fit scorer uses the 70+65 union truth for Zll SFl65; the
  standalone tables use the exclusive interval.
* **Untouched tensions.** Z SFb (ME-dependent), ttbar SFl loose low-pT transfer (AZT), and
  generator-incoherent production reference (audit Q1). None is addressed here.
* **Two-generator limit.** With two generators, the residual rank cannot exceed 2. A third
  alternative would be needed to test whether any two-mode basis is physical.
