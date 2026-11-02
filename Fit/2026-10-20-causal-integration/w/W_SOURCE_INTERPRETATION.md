# W source wording supported by retained v2 tables

**Observation:** The selected-pair source table retains generator, direct-M,
primary origin, selected-leg roles and truth labels, ordered-pair flavour,
pT, PCBT, SV state, the event hadronic-W charm flag, counts, SumW and SumW2.
Each source provenance JSON records exact selected-parent closure.

At 20–40 × 20–40 GeV the selected one-charm difference (Herwig minus Pythia) is
−1.5707 percentage points in the campaign convention (Herwig minus Pythia).
The W→c-event contribution is −1.8373 pp, the W→light contribution −0.1607 pp,
and the branching-mixture contribution +0.4273 pp.
The one-charm probability in W→c events is 0.6710 (Herwig) vs 0.7052 (Pythia).
These terms are from `results/W_COMPOSITION_BY_WDECAY.csv`; they must not be
interpreted as disjoint detector mechanisms.

**Interpretation:** A response/association/acceptance difference of the genuine
W charm leg is compatible with the selected-pair composition change. Altered
hard-W charm branching alone is insufficient. The large 0W excess at fixed
W→c motivates this wording without identifying fragmentation specifically.

**Limitation:** The aggregated selected-pair table does not retain every hard
charm daughter and every reconstructed jet, nor a unique cause for an absent
parton-match index. It cannot distinguish a charm jet absent from reconstruction,
a reconstructed jet outside acceptance, a matching-definition failure, and an
alternative selected jet. The daughter/jet-label map conditions on a matched
selected leg; its leakage fractions cannot be subtracted from an unconditional
composition difference to assign a remaining acceptance fraction. The previous
“40% labels, rest acceptance” claim is therefore not established by these tables.
`primary_origin` is an event category and is insufficient to assign a unique
selected-jet g→cc contribution.

## Composition–auxiliary portability

`results/W_COMPOSITION_SHAPE_PORTABILITY.csv` is a **SOURCE-LEVEL** common-support
summary, not an exact likelihood transport. It groups both selected W legs into
20–60 and 60–400 GeV regions, and summarizes the auxiliary state as no SV,
SV with the charm leg below PCBT65, or SV with the charm leg passing PCBT65.
Minimum effective counts in the three auxiliary categories are about 61, 103,
and 38 for the three pT groupings, respectively.

**Observation:** Herwig−Pythia one-charm composition shifts are −1.22, −0.89,
and −0.88 percentage points in low×low, low×high, and high×high groups.
Sherpa−Pythia shifts are +0.61, +1.28, and +1.51 points. Thus even the
composition displacement changes sign between the two alternate generators.
The auxiliary displacement has a Herwig/Sherpa direction cosine of 0.997,
0.972, and −0.778, while its norm per absolute composition shift is 0.56 vs
3.10, 0.745 vs 0.267, and 0.643 vs 0.096. The ratio and, in the high×high
group, the auxiliary direction are not stable across generators.

**Interpretation:** These coarse source tables do not support a universal fixed
composition-to-auxiliary response ratio. They do support distinct observable
information in the auxiliary categories. Because the summary is coarser than
the fitted W-B CvsLight×SV likelihood space, it is a warning against a rigid
tie rather than a definitive likelihood-space incompatibility test.

**Decision:** Do not interpret a free R1c/free1c improvement as a source
nuisance. The common-support portability test has now failed the fixed
composition-to-auxiliary ratio: the generator composition shifts reverse sign,
and the auxiliary direction is not stable across pT groups. Do not float a
Herwig-derived W-B amplitude as a universal simultaneous nuisance. Keep the
source-predicted composition shift as an external generator modelling refit.
An independent auxiliary mode would need a separate source constraint and must
not be added merely to recover closure.

The one-charm SV information being independently visible in the likelihood does
not by itself prove the assumed source amplitude ratio.

No new production is needed to rank the existing candidate directions. A complete
mechanism split would need an event-level all-jet/daughter association study and
is not a prerequisite for the above limited nuisance wording.

The corrected W-B exact TREx job is still active in systematics pruning. Its
completion will refine the exact Herwig-only closure and fit quality, but cannot
reverse the cross-generator source portability result by itself. No W response
coefficient is correlated with the Zll charm C×V nuisance.
