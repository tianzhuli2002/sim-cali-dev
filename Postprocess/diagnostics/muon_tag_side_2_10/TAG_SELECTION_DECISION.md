# Full-stat tag-side selection decision

MODE=FULLSTAT_SOURCE
SOURCE_SCAN=PASS
MUON_TAG_SELECTION_DECISION=UNRESOLVED_AFTER_MATCHED_FIT
BASELINE=T0_current85_77
CANDIDATE_1=T1_both77
CANDIDATE_2=T2_bhad70
REJECTED_FOR_FIT=T3_bhad65,T4_both70,T5_both65

The full-stat source scan supports two matched selection tests. In inclusive
Sherpa, Powheg+Pythia and Powheg+Herwig, T1 reduces the b-containing W-pair
fraction from 4.19%, 4.88% and 5.16% to 3.21%, 3.75% and 3.96%, while retaining
89.3%, 89.1% and 88.7% of the T0 effective statistics. T2 reduces those
fractions to 3.44%, 4.08% and 4.32% while retaining 90.5%, 90.2% and 90.0%.
Their conditional truth-SF median relative shifts from T0 are about 1–2%; T2
has no >3 source-z coordinate in either generator orientation. T1 has one such
coordinate in Sherpa-to-Powheg+Pythia and none in Powheg+Pythia-to-Herwig.

T3 improves the b-containing fraction only a further 0.2–0.6 percentage
points relative to T2, at a further 6–7% loss of effective statistics and with
two >3 conditional truth-SF source-z coordinates in Sherpa-to-Powheg+Pythia.
It is therefore not included in the two-candidate fit. T4/T5 have substantially
larger statistical losses. The scan does not show a material reconstruction
quality shift from bHad tightening: the bHad+W mass and multiplicity marginals
move only slightly.

This freezes T1 and T2 as the only non-baseline full-stat fit candidates. The
Postprocess source will retain all T0–T5 definitions in one pre-tag pass, but
the matched fits will first compare only T0, T1 and T2. No candidate is accepted
for the final analysis until those fits establish closure improvement without
precision loss or boundary problems.

Global and charm-pT-only R1c source models improve modestly under tighter
selections but remain inconsistent across ordered source cells. This does not
justify further R1c freedom before the matched fits.
