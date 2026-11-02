# Frozen pre-fit observation definitions

No candidate closure fits or truth-profile penalties were used. These are
source-motivated definitions, conditional on template support before any fit.
No transfer or independent child rate is introduced.

Pilot parent scope: 100x77,77x100,100x65,65x100; all ten ordered common-pT
cells [20,40),[40,60),[60,140),[140,400) GeV initially audited. Preserve every
other W parent unsplit. This is an explicit population subset, not a global
truth-category cut. Parents with one PCBT100 probe contain 95–96% of 1c in
the problematic coordinate populations. If a pilot pT cell fails support,
retain its entire original unsplit parent via an explicit pT/PCBT whitelist;
do not drop its events or truth components. The final fit whitelist requires
the actual template/support audit and is not silently selected by this report.

| Trial | Source truth/reco parent | Exact observation | Purpose |
| --- | --- | --- | --- |
| W10_mjj | MuonCalibrationReconstructionTruthParent/Parent | GOOD: 60≤mjj<100 GeV; BAD: all other nonnegative mjj; INVALID: mjj<0 or underflow | exhaustive quality/composition contrast |
| W11_mult3 | same | HIGH: mult3≥0.5; LOW: 0≤mult3<0.5; INVALID: negative/underflow | confidence/composition contrast |
| W20_svState | MuonCalibrationSVPairTruthParent/Parent | NONE, W1_ONLY, W2_ONLY, BOTH, valid individual mSV>0 | recover single-probe SV identity |
| W30_exact1cVsLL | MuonCalibrationRawGN2TruthParent/Parent | LOW:<0.625, HIGH:≥0.625, INVALID: per-probe status nonzero or stored scalar<0 | scalar 1c/ll control |
| W31_orderedCvsLight | same | t=0.7; LL both<t; LH C1<t,C2≥t; HL C1≥t,C2<t; HH both≥t; INVALID if either status nonzero/score invalid | preserve ordered probe-flavour response |

Keep current encoded SV as the within-child observable for W10,W11,W30.
W20 is four ordered-validity COUNTS. W31 is five ordered-CvsLight COUNTS,
replacing the current three-bin SV observation only in its pilot parents.
This tests an observation replacement, not a guaranteed additive-information
gain. It does not create a 15-bin SV×score model as the first trial: that
cross-product has worse signed support. Aggregate current encoded SV over
its existing [-1000,26000) MeV fit support for these counts; retain its current
under/overflow convention. Signal content/SumW2 beyond 26000 are zero, but
background/data support must be checked before asserting equal populations.
All raw source-bin low edges implement half-open categories exactly; t=1
valid endpoint belongs to HIGH/HH. Include overflow in BAD (mjj), HIGH
(mult3/valid scores), or the last valid mass category. Probability-status
invalid states override scalar/primitive category labels. Preserve physical
no-SV separately. Empty invalid populations remain accounted for; do not
introduce free parameters for them.

Every child retains ordered truth ll,lc,lb,cl,cc,cb,bl,bc,bb in MC; data has
the same reco child geometry without truth. No source identity is substituted.
The PCBT mappings remain 100–90,90–85,85–77,77–70,70–65,65–0; pT mapping
and physical SF multiplicities are unchanged. All sources are MC usable;
reco parents are available in the common data-safe production schema.

Optional ordered mass: NOT retained for the first matrix. Two valid bins at
2000 MeV were studied (invalid×[0,2000)×[2000,∞), nine ordered children).
They improve b separation, add negligible 1c/ll or lc/cl information beyond
validity on common support, and worsen rare-component signed support.
The 6000 MeV third-bin tail has zero SumW and SumW2 in all three signals.
No W21 is justified before a separate support treatment is demonstrated.

Support prerequisite: actual nine ordered flavour templates × child × current
SV bin × pT/PCBT must be finite and compatible with the maintained expectation
and documented preprocessing. An empty single component is not an empty total
likelihood bin. An integrated component sign audit does not establish total
likelihood support or justify automatic exclusion.
No clipping, nominal fill, hidden bin deletion, altered MC-stat model or
ad hoc child normalisation is authorised. Retain the whole unsplit cell if the
candidate cannot be supported. Rerun source tests after any support/binning
experiment and label that experiment separately.

W32_orderedMSV_plus_exact1cVsLL is not constructible from these marginal
parents; do not fabricate an event join. W40_bestReco_plus_bestProbe is also
not constructible as a joint observation from the existing source schema.
No tag-side candidate is available from these selected parents.
