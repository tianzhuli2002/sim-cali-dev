# Takeover execution, 3 November 2026

VERIFIED: local and remote snapshot head started at c3ba99f.

VERIFIED: reproduced historical TREx comparison: 86 free parameters, median
uncertainty ratio 1.001228; independent quadratic-fit displacement median
0.052917 sigma, maximum 0.375810 sigma. Full log: /tmp/ftag_takeover_validation.log.

VERIFIED: with other W pair rates free, no external flavour constraints and no
kappa priors, theta sigma is:

| categories | SV retained | SV collapsed |
|---|---:|---:|
| G0 | 0.01756346 | 0.75264111 |
| G012 | 0.00937256 | 0.15046108 |

The G0 information ratio is 1836.4. These are local Fisher calculations,
not generator-portability or coverage validations.

VERIFIED validity limitation: trex_like.fit minimises fixed-variance weighted
quadratic residuals. Historical numerical agreement does not make this an
exact Poisson-likelihood oracle. Corrected misleading docstrings; numerical
behaviour unchanged. Exact estimand implementation remains required.

VERIFIED: bootstrap cluster 4153350 exited 0, read /home and CVMFS and transferred
bootstrap.txt. Old clusters remain held. Real single-shard pilot 4153478
was submitted and observed running; completion is not yet established.

VERIFIED: the provisional combined nominal model has **zero negative means**.
Its sole nonpositive bin is exactly zero:
CL_ENHANCED_PCBT70_PCBT70_140400_140400, bin 1. Every attached contribution
is zero. The historical `negative_mu_bins` field used `(mu <= 0).sum()`;
calling this a negative Poisson mean was incorrect. This does not validate
the signed components, hybrid covariance or source provenance.

Exact-likelihood development: added poisson_profile.py, a Poisson-deviance
kernel with analytically profiled independent Gaussian multiplicative bin
constraints. This is a candidate kernel, NOT yet TREx-equivalent. The assumed
constraint is gamma~N(1,v), gamma>=0; negative means/data/variances fail;
zero expectation with positive observation has infinite deviance.
Validation: after sourcing Fit/setup.sh, ran
`PYTHONDONTWRITEBYTECODE=1 python 2026-11-03-takeover/tools/test_poisson_profile.py`.
Both tests passed, including 36 independent numerical minimisations and
zero-count/support/Asimov checks. Next gate: inspect workspace constraints and
compare objective/profile values against RooFit before using an oracle.

Workspace inspection (inspect_workspace.py after Fit/setup.sh): historical
workspace contains 868 RooGaussian constraints, 456 RooRealSumPdf channel
models, one RooMultiVarGaussian and one RooSimultaneous. Inspected gamma has
range [0,1.2284227484] and nominal 1. Full inventory in
results/WORKSPACE_CONSTRAINTS.json. Finite gamma bounds and the multivariate
constraint still require faithful treatment; the candidate kernel currently
assumes no upper gamma bound and is not yet production-equivalent.

Also corrected the W fitter docstrings: its nonlinear response evaluation is
exact, but the objective is fixed-variance quadratic, not Poisson MLE. No
numerical behaviour changed. Existing Fisher reproduction remains valid as a
local information calculation.

Runtime recovery: worker inspection confirmed pilot 4153478 was still in pip
metadata generation after 25 minutes; held it before launching replacement.
New FastFrames-only runner retains StatAnalysis 0.8.0 and existing physics
configuration, avoids Fit editable install. First replacement 4153829 exited 1
because ALRB requires ATLAS_LOCAL_ROOT_BASE in a clean worker environment.
Added that explicit export; submitted 4153831 and observed it running. No
production-wide release has occurred. This is not yet an event-loop success.

Poisson kernel now supports finite upper gamma bounds (>=1). Three unit tests
pass. validate_poisson_roofit.py also passes nine objective-difference checks
against RooPoisson times RooGaussian, including gamma upper-bound saturation.
This verifies the isolated term, not the full historical workspace or the
shared-SF oracle. Full-workspace comparison remains the next statistical gate.

Pilot 4153831 reached FastFrames but XRootD reads failed authentication; worker
logs then misleadingly classify unreadable files as absent/empty reco trees.
Configured proxy /home/leet/x509_u15778 expires Nov 2 15:14:42 UTC 2026
(openssl x509 -noout -dates). Held pilot to prevent partial invalid output.
Fresh production requires renewed credentials and explicit worker propagation;
no full production released. This does not block independent W/statistics.

SV-source local intervention: sv_source_response.py preserves each non-SV
truth-cell yield while exchanging conditional SV probabilities where both
sources have positive totals and nonnegative cell contents. Unsupported cells
are unchanged and their absolute yield is reported; this is explicitly a
partial-source tangent projection, NOT an exact fit or complete factorial test.
No external flavour constraints, other pair rates free, kappa priors absent.
Local theta shifts, G0 -> G012:
Herwig: -0.0433693 -> -0.0325417;
Sherpa: +0.0434980 -> +0.0202505.
Results include unsupported yields, parent closure, charm shifts/variances and
weighted residuals in results/SV_SOURCE_LOCAL.json. Interpretation: extra tag
states may reduce SV-source sensitivity; unsupported/signed cells and exact
nonlinear fit remain essential before any architecture decision.

Direct full-workspace likelihood access is now exercised by
workspace_likelihood.py. It loads every reported historical fit parameter,
checks parameter support, and constructs RooFit NLL with ModelConfig nuisance
constraints and global observables on obsData. SFc_pcbt65_60_140 conditional
scan (all other fitted parameters fixed) gives twice-delta-NLL:
-2 sigma: 6.61606; -1: 1.62735; 0: 0; +1: 1.57540; +2: 6.20673.
This is actual workspace likelihood evaluation, not the emulator. It is NOT
an oracle fit, profiling validation, or non-unity injection. The historical
workspace is ttbar-only and does not establish the final combined model.
Command after Fit/setup.sh:
`PYTHONDONTWRITEBYTECODE=1 python 2026-11-03-takeover/tools/workspace_likelihood.py`.
Results: results/WORKSPACE_NLL_SCAN.json. All five points finite and the
reference point recovers zero difference. git diff --check passes.

Full historical workspace refit and one profile point now executed with
profile_workspace.py (same setup command as workspace_likelihood.py).
783 parameters float; Minuit2 Migrad status=0, covQual=3, EDM=6.8654e-6.
Twice-NLL improvement over rounded stored fit is 0.12804; largest reported
non-gamma shift is 0.369 sigma (Norm_bLep_c_140_400).
Fixing SFc_pcbt65_60_140 to its historical +1 sigma and profiling the remaining
parameters gives twice-delta-NLL=0.982432, status=0, EDM=6.6614e-6. This is
consistent with the reported local uncertainty, unlike the conditional value
1.5754. Fixed an offset-comparison bug in the development script: differences
must compare nll.getVal() at both points, not RooFitResult.minNll() against an
offset NLL. Final results are in WORKSPACE_PROFILE.json. This validates the
historical observed-data minimisation route, not combined oracle semantics or
non-unity Asimov recovery; those remain required.

Unity Asimov recovery attempt (workspace_injections.py) FAILED its explicit
validation gate. Generated with RooStats.AsymptoticCalculator.MakeAsimovData;
868 entries, sumw 1817035.903155. Minuit return -1, covQual=3,
EDM=1.06257e-5, maximum absolute SF error=0.00487048 (SFc70 140-400,
about 0.036 of its fitted sigma). Moderate injection was deliberately not run
after failure. Result preserved in WORKSPACE_INJECTIONS.json. This is not
established nonclosure of the physics model: MakeAsimovData parameter/global
state and NLL-at-injected-point must be checked before interpretation. Do not
relax the threshold or declare injection closure from this result.
Command after setup: OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python
2026-11-03-takeover/tools/workspace_injections.py (currently exits nonzero).

Injection diagnosis adds finite-difference SF scores at truth, NLL comparison
and generation-state audit. Re-executed unity fails the same gate. No free
parameter moves during MakeAsimovData. NLL at truth=11126509.52706064;
fitted-minus-truth NLL=-0.6373089. Largest SF score magnitude is 0.002636
(SFb65 60-140); most are much smaller. The improvement is too large to
attribute the entire failure to the stopping threshold without further work.
Next inspect nuisance scores and auxiliary constraint centres, especially the
workspace multivariate Gaussian. Do not declare physics nonclosure or relax
the recovery gate. New evidence: WORKSPACE_INJECTION_DIAGNOSIS.json.

All-parameter score audit localises unity failure to MC gamma directions.
Largest full NLL scores at unity are 0.23--0.29, concentrated in sparse gamma
bins; maximum 0.288710 for
CL_ENHANCED_PCBT70_PCBT77_140400_4060_bin_0. The multivariate regularization
contains only the four Norm_bLep_c coordinates, each at unity. Hypothesis:
finite-range normalisation of Gaussian auxiliary observations creates a score
at the modal nominal auxiliary value; test the individual constraints with
and without the normalisation set before any likelihood change. This is not
yet a demonstrated cause. Evidence in WORKSPACE_NUISANCE_DIAGNOSIS.json.

VERIFIED cause and repair of historical Asimov failure: in ten largest-score
bins, normalised individual Gaussian constraint scores match full NLL scores
within 7.86e-6; unnormalised scores are zero. Global auxiliary ranges are
[0,10]. MakeAsimovData supplies modal auxiliary values; these are not the
expectations of the truncated Gaussian. Updated injection construction to
use the exact truncated-normal mean on existing global ranges, with explicit
GlobalObservablesSource(model). Workspace ranges/production semantics unchanged.
Results WORKSPACE_EXPECTED_AUX_INJECTIONS.json:
unity: status=0, max SF error 2.4015e-9, EDM=7.3340e-9;
moderate: status=0, max SF error 6.4842e-5, EDM=1.7925e-6.
Both pass original 1e-3 recovery gate. Moderate shifts b/c SFs by 3%/5%,
alternating signs for selected PCBT intervals; constraints are kept as defined.
No final combined/source or loose-stress validation is implied. Individual
constraint diagnostic is check_gamma_normalization.py and GAMMA_NORMALIZATION.json.

Selection-level theta audit completed using existing source NPZ schema and
load_groups, with explicit ll versus lc+cl log-odds and nominal lcl-yield
weighting across pT pairs. No fit or SV reweighting. Results:
| stage | Herwig | Sherpa |
| reconstructed pretag, valid b ranks | -0.06630 | +0.18535 |
| G0 | -0.05460 | +0.19712 |
| G1 | -0.06563 | +0.19463 |
| G2 | -0.06426 | +0.17277 |
| G012 | -0.06344 | +0.18999 |
All occupied nominal lcl cells require positive ll and one-charm counts in
both sources; check passed. Per-cell and pooled-log-odds results retained in
THETA_SELECTION_LEVELS.json. These pretag parents already contain reconstructed
HyPER W assignments: hard-process composition and pre-reconstruction acceptance
are NOT observed here. Tag-side selection shifts theta by O(0.01), and none of
these stages explains the Sherpa +0.023 combined-fit result. Continue tracing
split-file provenance/definitions; do not treat the mismatch as a physics fit
bias. Tool: theta_selection_levels.py, after setup.sh, single-thread BLAS.
Fresh credential renewal requested; independent work remains executable.

Corrected-Sherpa population mismatch localised using exact rendered W ll/lc/cl
histograms, fit-range rebinning, and nominal-lcl weighting. Pure SherpaSL gives
+0.1970367, matching source parent G0 +0.1971235. Merged SherpaSL_PPy8DL gives
+0.0329942. Generic Sherpa filename resolves to the merged input and gives the
same result. The old suggestion that different SL generations alone caused
this discrepancy is superseded by this direct population evidence. The
combined fit near +0.023 must not be compared with the pure-SL +0.197 target.
Tool split_theta_provenance.py also checks merged = SL + fixed Py8 DL for
every rebinned contributing histogram; residual and resolved file paths are
in SPLIT_THETA_PROVENANCE.json. Exact oracle/fixed-DL calibration semantics
still require integration: this does not itself establish final closure.
