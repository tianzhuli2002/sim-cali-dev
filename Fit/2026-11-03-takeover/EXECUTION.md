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
