# ttbar MC→MC closure: universal-configuration decision (2026-10-22)

**Decision: Outcome B.** No BNF3 + ≤2 physical W-response modes configuration closes both
alternatives with physically identified amplitudes.

* Freeze **BNF3 central** (BNF3 + existing m_lb + AX0 + existing bLep c/l controls).
* Keep Herwig and corrected Sherpa as **external alternative-model refits**, propagated as
  correlated SF shifts.

Convention: both reference closures use the alternative generator as the nominal *model* and
Powheg+Py8 as pseudo-data (`tt_hw_bnf3`, `tt_sh_bnf3`). To first order this mirrors
"Pythia model → alternative data".

## 1. Residual space after BNF3

The closure-relevant residual after all existing freedoms are profiled is the SF bias Δs_g. Its
likelihood weight is the Schur-complement Fisher matrix (`GENERATOR_RESIDUAL_RANK.csv`).

| block | χ²(Herwig) | χ²(Sherpa) | Fisher cosine H·S | mode 1 | mode 2 |
|---|---|---|---|---|---|
| b+c (40) | 61.2 | 79.1 | **−0.05** | 57% | 43% |
| c only | 47.8 | 38.0 | −0.23 | 63% | 37% |
| b only | 9.2 | 45.1 | +0.27 | 85% | 15% |

**Observation:** the two generator biases are almost orthogonal, so the residual has effective rank 2.

**Consequence:** one mode can only close both if its SF-bias pattern is parallel to both biases,
which is impossible here. Two modes need one degree of freedom per generator, and a two-sample
basis cannot test whether such a basis is physical.

## 2. Physical modes (one global log-odds amplitude, parent-preserving, built on each model's own templates)

* **A, c-retention:** selected one-charm (lc+cl) ↔ ll within each W-pT cell. This is identical to
  the global R1c. `Norm_W_lcl` scales ll+lc+cl together, so A is genuinely new freedom.
* **B, association:** truth-matched 2W ↔ non-2W within each W-pT cell, each class keeping the model
  generator's own P(pair | M); PCBT given the pair flavour stays nominal.
  * The finer P(pair, PCBT1, PCBT2 | M) version is MC-stat dominated for Sherpa (|r| up to 9).
    It was rejected as constructed: its exact fit hit the positivity limit.

## 3. Scores (SFc RMS fit-only; exact where marked)

| Candidate | Herwig | Sherpa | minimax | fitted amplitude H / S | true generator response H / S |
|---|---|---|---|---|---|
| BNF3 (exact) | 1.75 | 1.08 | 1.75 | | |
| + A (exact H; exact TREx R1c S) | 0.98 | **1.74** | 1.74 | +0.074 ± 0.009 / −0.129 ± 0.010 | +0.041 / −0.044 |
| + B (exact) | 1.32 | **1.22** (worse than 1.08) | 1.32 | +0.114 ± 0.043 / **−0.384 ± 0.065** | +0.417 / **+0.044** |
| + A + B (projector) | 1.03 | 1.73 | 1.73 | | |
| free1c, 4 NFs (exact 16 Oct) | 0.79 | 1.42 | 1.42 | error ratio up to 1.98 | |
| *A fixed at true amplitude (not a fit)* | *1.05* | *1.19* | *1.19* | | |

The full scoreboard, including SFb, independent-error pulls, error inflation and correlations, is in
`UNIVERSAL_CONFIG_SCOREBOARD.csv`.

* **Projector validation:** the projector reproduces every exact fit (baseline, +A, +B, free1c) to
  ≤0.05 in RMS and ≤0.01 in amplitude.
* **Exact refits:** these are RooFit refits of the TREx BNF3 workspaces. The M0 refit reproduces
  TREx to ≤4e-5.

## 4. Reading

**Mode A**

* *Observation:* A has the correct sign in both generators, but the data pull it 1.8× (Herwig) and
  2.9× (Sherpa) beyond the true one-charm composition change.
* *Observation:* at its true amplitude it closes both reasonably (1.05 / 1.19).
* *Interpretation:* the composition direction is physical. Its data-visible signature, however, is
  confounded with another response, so a free A over-corrects. Sherpa is the clearest case: its own
  true composition shift and its conditional tag/SV response partly cancel in SF space, and a free A
  breaks that cancellation.

**Mode B**

* *Observation:* the fitted B is ~7σ from the true association change in both generators, with the
  wrong sign for Sherpa.
* *Interpretation:* B improves Herwig only as a generic fit direction, and it harms Sherpa.

**W-quality split (HyPER score ≥ 0.5)**

* *Observation:* it is a strong assignment-quality handle (correct-W fraction 0.59 → 0.78), but the
  one-charm generator shift is not concentrated at low quality (Herwig −1.1/−0.7 pp; Sherpa
  +1.1/+1.9 pp) (`W_QUALITY_DIAGNOSTIC.csv`).
* *Interpretation:* it does not discriminate association from charm response, and it would need new
  FastFrames production.
* *Decision:* dropped.

**Smooth pT tilt:** not tried. The failure is a sign/scale inconsistency between generators, not a
pT trend that a smooth term could absorb.

## 5. Generator modelling systematic (fallback)

`GENERATOR_SYSTEMATIC_VECTORS.csv` gives ΔSF_g = SF_fit − SF_truth for the frozen BNF3 closure, per
coordinate. The full fit correlation matrices are in `GENERATOR_SYSTEMATIC_CORRELATION_<gen>.csv`.

| generator | RMS (Δ/σ ind.) | largest |ΔSF| |
|---|---|---|
| Herwig | 1.27 | 0.175 (`SFc_pcbt65_60_140`) |
| Sherpa | 0.91 | 0.34 (`SFc_pcbt65_20_40`) |

* *Recommended data use:* refit data with the Herwig and with the corrected-Sherpa nominal,
  MC/MC-corrected to Powheg+Py8, and take the correlated SF shifts as two separate modelling NPs.
  Keep them correlated across flavour, pT and PCBT; eigen-compress only for CDI packaging.
* *Caveat:* the vectors above are the expected sizes from MC→MC closure, not the data refit itself.

## Not tried, and why

BNF4+/AX1 (b side is not the limit), a third or fourth W mode (stopping rule), per-pT one-charm NFs
(free1c already shows ~2× error inflation and still fails Sherpa), W-B relaunch (Herwig-derived
direction is not portable).
