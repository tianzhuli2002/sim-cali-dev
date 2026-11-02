# Causal closure completion decision log

This result area records decisions for the current causal phase. It keeps the
accepted closure baselines fixed until a source candidate passes the source,
fit-leverage, interpretability, data-control, portability, identifiability and
no-harm gates.

## Zll: common joint C×V mode

- **Question:** Can one physical source mode across CvsLight child and usable-SV
  state remove the MG and Powheg SFl biases without harming either generator?
- **Test and provenance:** Four-cell joint response by truth flavour, probe pT,
  and exclusive-PCBT parent; covariance-weighted decomposition and source-level
  SFl influence projection. Workspace scan at θV = −1, −0.5, 0, +0.5, +1 in
  `../zll/causal_completion/`.
- **Observation:** The source covariance cosine is 0.713; one mode captures
  85.7% of the two-generator matrix, with same-ray amplitudes +37.14 (MG) and
  +39.37 (Powheg). The earlier isolated V component has covariance cosine
  0.870 and one-mode fraction 93.5%; its 20-coordinate SFl-influence
  correction has cosine 0.827 and one-mode fraction 93.5%. The joint first
  mode captures 92.6% of its source-level SFl influence correction, but its
  projection changes MG RMS 1.559→1.865 while Powheg changes 2.516→1.372.
- **Common V-logit follow-up:** A rank-one source mode has MG/Powheg cosine
  0.869, 93.5% source one-mode fraction, positive amplitudes 35.56/31.68, and
  SFl-influence correction cosine 0.873 (94.1% one-mode fraction). The
  source/Fisher screen changes normal-WP SFl RMS 1.559→1.544 (MG) and
  2.516→2.257 (Powheg), with Powheg 60–140 WP90/WP85 pulls 5.65/4.36→4.77/3.54.
  The exact workspace reproduces all 36 saved endpoint values, but its actual
  predictions are non-monotonic across θV=−1,−0.5,0,+0.5,+1. In WP90/C-low,
  both ±1 lower both no-SV and usable-SV totals. The exact fit/injection gate
  therefore failed before profiling.
- **Interpolation/injection:** The old signed V endpoints lie on the same side
  of nominal in the dominant bins and are non-monotonic. V=+1 recovers
  −0.828±0.024; C=+1 recovers +0.993±0.101. This establishes endpoint /
  interpolation geometry as the cause of that wrong-sign V injection. The new
  bounded V-logit endpoint histograms are correct, but source components still
  combine into non-monotonic total predictions. A deeper injection test was
  not reached.
- **Decision:** Reject the old signed C+V nuisance and the common V-logit
  nuisance; the leading joint C×V source direction also harms MG closure.
  Retain the GN2v01 normal-WP CvsLight-child/HIER3 65–0 Zll baseline.
- **Evidence:** `../zll/causal_completion/ZLL_CV_DECISION.md`,
  `../zll/causal_completion/ZLL_V_WORKSPACE_INTERPOLATION_SCAN.csv`,
  `../zll/causal_completion/ZLL_CV_COMMON_MODE_GEOMETRY.csv`,
  `../zll/causal_completion/ZLL_CV_COMMON_MODE_CANDIDATE.csv`,
  `../zll/causal_completion/ZLL_V_LOGIT_COMMON_MODE_GEOMETRY.csv`,
  `../zll/causal_completion/ZLL_V_LOGIT_COMMON_MODE_SF_INFLUENCE.csv`,
  `../zll/causal_completion/ZLL_V_LOGIT_COMMON_MODE_WORKSPACE_SCAN.csv`,
  `../zll/causal_completion/ZLL_V_LOGIT_COMMON_MODE_WORKSPACE_ENDPOINTS.csv`,
  `../zll/results/ZLL_JOINT_RESPONSE_GEOMETRY.csv`.

## Herwig ttbar: hard-W matching state M

- **Question:** Does the direct hard-W selected-pair state explain the failing
  low-pT SFc coordinates, and does it align with the successful conditional-mSV
  response?
- **Source observation:** Selected-parent 2W fractions are 66.804% Pythia,
  57.015% Herwig, and 65.778% Sherpa. Herwig−Pythia changes are −9.789 pp
  (2W), +3.616 pp (1W), +5.976 pp (0W), and +0.196 pp (unknown). Unknown is
  retained separately.
- **Conditioning limitation:** The audited 80-branch reduced tree contains
  after-FSR daughter identities and role-match indices, but not daughter
  pT/eta, W pT or daughter ΔR. The direct M source difference has not been
  standardized on the truth kinematics requested for Gate 1.
- **Fit-facing mapping:** `Postprocess/ttbar_projection.py::_ttbar_w` fills the
  likelihood histogram named `jet_bLep_SV_mass` from the W-pair average-SV
  branch. The saved exact conditional-mSV templates have three populated
  regular bins (no usable SV, both valid, one valid SV) and empty flow bins;
  these are the active direct-M target categories. The legacy match-count
  proxy has negligible known-only leverage and cannot replace direct M.
- **Decision:** Direct M is a real source difference, but its effect on the
  likelihood and its alignment with conditional-mSV are not yet established.
  Keep BNF2/shared-lcl and conditional-mSV as the accepted baseline/reference
  until direct target-cell leverage is measured. Truth-kinematic
  standardisation remains unavailable in the current reduced schema.
- **Evidence:** `../ttbar_w/causal_completion/WORKSTREAM_B_DECISION.md`,
  `../ttbar_w/causal_completion/W_LOWPT_SFC_MSV_REFERENCE_COORDINATES.csv`,
  `../ttbar_w/causal_completion/W_FIT_VISIBLE_SV_AXIS_VALIDATION.csv`,
  and the direct scan outputs when produced.

## bLep reconstruction and assignment R/A

- **Question:** At fixed truth b pT and |eta|, does the first generator
  divergence occur at reconstruction/matching (R), assignment (A), both, or
  neither?
- **Provenance:** The full MC23E scan reads exact existing Pythia, Herwig and
  Sherpa ROOT products; no FastFrames production is part of the scan. The
  analyzer is still active; do not treat representative one-file tables as the
  answer.
- **Validation caveat:** The analyzer currently classifies a match as unique
  when the role count is one and the index is nonnegative. It does not test the
  index against the event's reco-jet vector length. A separate full-production
  bounds validation is required before the unique-match stage can be certified.
- **Decision:** Pending completion of the active scan, index-bounds validation,
  fixed-truth stage ratios and (only if A survives) the m_lb purity result.

## Baselines and deferred scope

The live fit manifest used for these references is
`Fit/2026-10-16-corrected-sherpa-closure/results/FIT_MANIFEST.csv`.
The corrected Sherpa reference is `ttbar_sherpa_pythia_bnf3_lcl`: its
settings and generated config point to the 16_10 postprocessing source, the
model is Sherpa SL plus fixed Pythia DL, and the pseudodata are full Pythia.
The manifest records that the exact split-C2 result was reused from the
previous fit-output area after its source histograms were verified against the
canonical 16_10 histograms. The Herwig `ttbar_herwig_pythia_bnf2_lcl` result
is also reused from the 16_10 fit-output area, but its current settings and
generated config still point to the 1_10 postprocessing tree; the 16_10 tree
does not contain Herwig splitByPt products. I therefore retain the user-set
Herwig BNF2 reference, while treating its source-tree vintage as a provenance
limitation rather than describing it as a corrected 16_10 postprocessing
input. The manifest records status 0 and covQual 3 for both fit results.

The controlled MadGraph Zll baseline is the `zll_sherpa_madgraph_cvslall_hier3_sf65_free_truthseed` row in that manifest (status 0, covQual 3). The current causal campaign's Powheg baseline and all Zll source-mode tests are documented in its own closure and exact-workspace tables; no new Powheg baseline fit was run in this phase.

- Keep corrected Sherpa BNF3/fixed-shared-lcl/AX0 and Herwig
  BNF2/fixed-shared-lcl/AX0 until a physical replacement passes fit-facing
  gates.
- Keep Zll GN2v01, normal-WP CvsLight children, HIER3 65–0.
- Do not rerun broad free1c or W-composition scans. The exact-2W true charm
  fractions and selected charm identity purity already reject a large hard-W
  charm-composition explanation.
- The final ttbar+Zll shared-SFl calibration and q/g universality are deferred.
