# Causal decision log

## M composition and the Herwig W SFc residual

- **Question:** Does the direct hard-W 2W/non-2W difference create the
  selected pair-flavour movement that drives the Herwig low-pT SFc bias?
- **Observation:** Independently validated Pythia and Herwig parent fractions
  are P(2W)=66.804% and 57.015%; Sherpa is 65.778%. At fixed exact-2W the
  hard-W charm fractions are approximately equal for Pythia and Herwig. In
  the 20–40 reconstructed diagonal cell, the Pythia-conditional M counterfactual
  predicts `lc+cl` to move −2.94 percentage points while actual Herwig moves
  −1.49 points. At 40–60 the prediction is −2.28 points versus −0.59 actual.
  These are about 5.6 and 5.3 diagonal approximate statistical standard
  deviations apart; cross-category covariance is omitted. A finite-response
  SF proxy predicts source biases +0.068 (WP85) and +0.062 (WP90), reducing
  the baseline +4.287/+4.010 pulls to about −0.87/−0.81. The proxy is aligned
  with the empirical conditional-SV response at weighted cosine 0.968, but
  no exact M→SF Jacobian/Fisher product exists.
- **Interpretation:** M is a plausible leading contributor and has the right
  low-pT sign and scale. The M-only composition vector does not reproduce the
  actual selected pair movement, fails at high pT relative to the free1c fit
  factor, and its SF mapping is only a finite free1c-response proxy. The
  conditional-SV alignment is therefore not causal proof.
- **Decision:** Do not promote an M-only likelihood nuisance. The compact
  `all/` parents contain a data-visible `D1c=max(W1,W2)` CvsLight score, but
  the direct-M source tree has no D1c branch and the compact MC parent carries
  no direct-M label. Its source purity and fit leverage are unknown. The
  max-HyPER-score and m_jj axes measured on MC are absent from candidate
  templates. Complete the corrected Sherpa/m_jj source pass, then defer exact
  alpha_M until a direct-M×D1c (or validated max-score/m_jj) response and
  exact likelihood projection/injection are available.

## Full bLep truth chain and common BNF3

- **Question:** Does full truth-to-reconstruction and assignment evidence
  contradict the common BNF3 b-side model or justify an additional R/A
  parameter?
- **Observation:** The full three-generator stage scan and m_lb table exist;
  the independent direct reco-index bounds pass is complete with zero
  out-of-range positive unique indices in all three generators, and the
  product validator passes. Sherpa's first
  large transfer is truth-to-reco (0.693–0.944 across 20–140 GeV and both
  eta bins), while unique-match and pretag conditional ratios recover toward
  unity. Herwig reconstruction is near unity; the first broad transfer is
  pretag selection (0.952–0.972). m_lb assignment purity is 0.58–0.70 below
  150 GeV and about 0.14–0.19 above 150 GeV, with strong correct/wrong
  assignment separation.
- **Interpretation:** Existing BNF3 pT granularity covers the bLep parent
  transfer and the existing m_lb split carries a physical assignment-purity
  handle. The generator-stage differences are not evidence for an extra free
  assignment nuisance.
- **Decision:** Retain common BNF3, existing bLep c/l norms, the m_lb split,
  and AX0. The validated full chain does not justify a separate R/A nuisance.

## Corrected Zll usable-SV V response

- **Question:** Does a correct bounded V response explain Powheg SFl closure
  and remain portable to MadGraph?
- **Observation:** The corrected candidate covers all seven contributing
  HistoFiles and has zero missing-histogram warnings. The 24-point scan is
  monotonic and parent-preserving. Both generator closure fits and all four
  injections have fit status 0/covQual 3; injection pulls are within 0.13.
  Powheg normal-WP SFl RMS moves 2.878→2.634; MadGraph moves 0.916→1.047.
  The fitted/source amplitude is 0.832±0.033/0.942 for Powheg and
  1.091±0.031/1.058 for MadGraph.
- **Interpretation:** The mode is technically valid and recoverable, but its
  fit response is not portable and does not explain the Powheg residual.
- **Decision:** Reject it as a common correction. Retain the GN2v01
  normal-WP C-child, SV-state, HIER3 65–0 standalone Zll baseline. The old
  missing-histogram V result is invalid and superseded.

## q/g response and cross-topology light universality

- **Question:** Does q/g composition generate Powheg CvsLight×SV migration,
  and is one shared SFl data-constrainable across ttbar W and Zll?
- **Observation:** At 60–140 GeV, parent gluon fractions are 24.54% Sherpa,
  24.03% MadGraph, and 16.99% Powheg. Powheg is quark-richer by 7.55 points
  than Sherpa; MadGraph differs by 0.51 points. The rate-only q/g response is
  near unity where Powheg's inclusive PCBT transfer is about 0.90–0.92. The
  normalized exclusive `p_g-p_q` direction closes to 3.5e-16, but the source
  lacks origin × PCBT × C child × SV joint information. A generator-envelope
  transfer reaches 1.53% (2.29 standalone fit errors) in one 40–60 WP90
  cell; Powheg/Sherpa 60–140 WP90 is 0.26% (0.51 errors).
- **Interpretation:** q/g rate composition alone is insufficient for the
  Powheg failure. The auxiliary-shape pathway is inconclusive, and the
  available envelope is not one demonstrated, data-constrainable low-rank
  nuisance.
- **Decision:** Add no q/g nuisance or extra C-child NFs. Shared SFl is not
  established. Defer the combined fit; if a combined fit becomes mandatory
  before the joint source and likelihood handle exist, use separate effective
  topology SFl parameters as the conservative L2 fallback, not as a physical
  claim of non-universality.

## Combined simultaneous fit

- **Decision:** Do not run it. The exact M mode is not identified by a current
  data handle, the q/g-to-C×V source response and SFl projection are
  unavailable, and the shared-light-SFl choice is unresolved. A combined fit
  now would turn unresolved topology residuals into a result rather than test
  the intended SF universality.
