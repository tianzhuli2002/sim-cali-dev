# Zll C×V source-to-likelihood decision

## Observation

The signed raw-endpoint `alpha_Zll_CV_SVPresence` template nuisance is not a
monotonic physical coordinate in the saved combined workspace.  For the
dominant 60–140 GeV C-low and C-high no-SV/0–3 GeV bins, the MadGraph and
Powheg endpoints are both on the same side of nominal.  For example, in
WP90/C-low/no-SV the expected bin counts are 73,422.75 at nominal, 73,465.59
at −1, and 73,520.07 at +1.  In WP90/C-low/0–3 GeV SV they are 34,551.92,
34,509.04 and 34,455.30.  The other principal no-SV bins show the same
same-side behavior.  The saved workspace reproduces both raw endpoints
exactly in all 36 checked flavour/channel bins; preprocessing did not alter
their direction.

The existing two-mode exact candidate converges (status 0, covQual 3) and
improves normal-WP SFl RMS from 0.916 to 0.450 for MadGraph and 2.878 to 0.810
for Powheg.  That closure is not promotable: injecting V=+1 returns
−0.828±0.024 (−76.9σ) with C=0.182, and the joint C=+1,V=+1 injection returns
V=−0.827±0.023 (−78.6σ).  The C-only injection recovers 0.993±0.101.  The
wrong-sign V response is therefore explained at the template-geometry level;
the current signed interpolation is not a valid physical parameter.  This
does not establish that a differently parameterized common V mode is
unidentifiable.

The covariance-weighted four-cell joint C×V response has a 0.713 MG/Powheg
cosine.  One shared source mode captures 85.7% of its matrix variance, with
positive same-ray amplitudes 37.14 (MadGraph) and 39.37 (Powheg) in the pooled
whitened metric.  The remaining 14.3% is a second source mode whose generator
residuals are opposite in sign.  The first mode preserves every parent yield
and leaves the valid-SV conditional mass shape fixed; all 120 generator-parent
endpoints stay inside the four-cell probability simplex.

The earlier isolated usable-SV/no-SV coordinate is more portable: its
covariance-weighted MG/Powheg response cosine is 0.870 and its one-mode share
is 93.5%; the corresponding 20-coordinate SFl-influence correction cosine is
0.827 with a 93.5% one-mode share.  This supports a common physical V
direction at source level.  It does not rescue the joint correction below:
the tested shared C×V source oracle moves already-good MG coordinates away
from truth.

The first joint C×V mode fails the source-level no-harm gate.  Its
diagonal-Sumw2 SFl influence correction vectors have cosine 0.837 and a
one-mode fraction of 92.6%, but the candidate source projection moves
MadGraph RMS from 1.559 to 1.865 while moving Powheg from 2.516 to 1.372.
At the 60–140 GeV WP90/WP85 coordinates, MadGraph moves from +0.28/−0.02σ to
−2.64/−2.03σ, whereas Powheg moves from +5.65/+4.36σ to +2.39/+2.00σ.
That joint direction is rejected before exact profiling.

A separate one-dimensional common usable-SV logit mode has better source
geometry: MG/Powheg source cosine 0.869, one-mode fraction 93.5%, and
positive amplitudes 35.56/31.68.  Its SFl-influence correction cosine is
0.873 with a 94.1% one-mode fraction.  The source projection changes normal-WP
SFl RMS 1.559→1.544 for MadGraph and 2.516→2.257 for Powheg.  Powheg's
60–140 GeV WP90/WP85 pulls move 5.65→4.77σ and 4.36→3.54σ.  The MadGraph
coordinates there move +0.28/−0.02σ→−0.75/−0.93σ; Powheg 20–40 GeV WP85
slightly worsens 3.02→3.14σ.  This source-level screen justified an exact
workspace preflight, but not an assumption of promotion.

The bounded logit Up/Down ROOT endpoints were validated against their intended
contents and Sumw2.  The exact saved MadGraph workspace reproduces the saved
interpolation endpoints exactly (maximum absolute endpoint difference 0 over
36 sample/bin checks).  However, the total likelihood predictions are not
monotonic in the one V parameter.  In 60–140 GeV WP90/C-low, no-SV counts are
73,422.8 at nominal, 71,434.8 at θV=−1 and 71,586.7 at θV=+1; usable-SV counts
are 35,116.2, 34,203.1 and 34,051.2.  Both signs move both state totals down.
All scanned fit-bin sequences in the WP90/WP85 C-low/C-high regions turn
around or otherwise fail monotonicity.  The common source mode's signed
cell-by-cell components therefore do not form one monotonic likelihood
coordinate after flavour components are combined.

This diagnoses the old wrong-sign V injection as a template/interpolation
geometry failure: its two generator endpoints were on the same side of
nominal.  The new common logit candidate also fails at exact workspace
geometry, despite correct endpoint histograms.  No exact profile fit or
injection was run for it, so deeper identifiability of a different monotonic
joint C×V construction remains untested.

## Interpretation and decision

- **Observation:** the physical usable-SV response is portable at source level,
  and a leading joint C×V direction exists.  The old signed V nuisance has
  same-side endpoints and non-monotonic workspace interpolation.  A new
  common V-logit mode has exact endpoint closure but is also non-monotonic in
  the combined likelihood bins.
- **Interpretation:** the observed wrong-sign V injection is explained by
  endpoint/interpolation geometry.  The common logit mode's fit-bin failure is
  also geometric, caused by signed source components combining into
  same-side endpoint shifts; it is not evidence against the underlying SV
  physics.  A deeper profile-identifiability test was not reached.
- **Hypothesis:** a monotonic *joint* C×V direction could still be useful, but
  the current common mode is not that coordinate.  The source-level joint
  candidate also harms MadGraph closure, and the second joint source mode is
  anti-portable between generator stresses.
- **Conclusion:** retain the normal-WP GN2v01 / CvsLight-child / HIER3 65–0
  Zll baseline.  Reject the old signed nuisance and the new common V-logit
  mode.  Do not promote a C×V nuisance without a direction that is both
  monotonic in the exact workspace and no-harm in the source-to-SF projection.

## Reproducibility and outputs

Run from `Fit/` after `source setup.sh`:

```bash
mkdir -p 2026-10-18-causal-physics-next/continuation/zll/causal_completion_reproduced
python3 -m py_compile 2026-10-18-causal-physics-next/continuation/zll/causal_completion/scan_v_workspace.py 2026-10-18-causal-physics-next/continuation/zll/causal_completion/analyze_cv_common_mode.py 2026-10-18-causal-physics-next/continuation/zll/causal_completion/derive_cv_common_mode_parent_table.py
python3 2026-10-18-causal-physics-next/continuation/zll/causal_completion/scan_v_workspace.py --workspace 2026-10-18-causal-physics-next/continuation/zll/exact_fits/cv_stage_nuisance_retry1/raw_endpoint_generator_madgraph/trex/SIM_CAL_GN2v01_PCBT_HyPER_zll_causal_sherpa_madgraph_cvslall_hier3_sf65_start_1p0/RooStats/SIM_CAL_GN2v01_PCBT_HyPER_zll_causal_sherpa_madgraph_cvslall_hier3_sf65_start_1p0_combined_SIM_CAL_GN2v01_PCBT_HyPER_zll_causal_sherpa_madgraph_cvslall_hier3_sf65_start_1p0_model.root --output-dir 2026-10-18-causal-physics-next/continuation/zll/causal_completion_reproduced
python3 2026-10-18-causal-physics-next/continuation/zll/causal_completion/analyze_cv_common_mode.py --output-dir 2026-10-18-causal-physics-next/continuation/zll/causal_completion_reproduced
python3 2026-10-18-causal-physics-next/continuation/zll/causal_completion/derive_cv_common_mode_parent_table.py --output-dir 2026-10-18-causal-physics-next/continuation/zll/causal_completion_reproduced
```

Main outputs:

- `ZLL_V_WORKSPACE_INTERPOLATION_SCAN.csv`, `ZLL_V_WORKSPACE_ENDPOINT_CLOSURE.csv`, and `ZLL_V_WORKSPACE_INTERPOLATION_SCAN.png` — exact saved-workspace scan at θ=−1,−0.5,0,+0.5,+1 and endpoint closure.
- `ZLL_CV_COMMON_MODE_PARENT_CELLS.csv` and `ZLL_CV_COMMON_MODE_PARENT_GEOMETRY.csv` — four-cell parent probabilities, Sumw2/effective counts, first mode and residual.
- `ZLL_CV_COMMON_MODE_GEOMETRY.csv`, `ZLL_CV_COMMON_MODE_SF_INFLUENCE.csv`, `ZLL_CV_COMMON_MODE_CANDIDATE.csv`, and `ZLL_CV_COMMON_MODE_SOURCE_AND_RESIDUAL.png` — source geometry, linearized SF projection and decision-gate results.
- `ZLL_V_LOGIT_COMMON_MODE_GEOMETRY.csv`, `ZLL_V_LOGIT_COMMON_MODE_COORDINATES.csv`, `ZLL_V_LOGIT_COMMON_MODE_SF_INFLUENCE.csv`, and `ZLL_V_LOGIT_COMMON_MODE_SF_INFLUENCE.png` — bounded usable-SV source direction and source/Fisher SF projection.
- `ZLL_V_LOGIT_COMMON_MODE_WORKSPACE_SCAN.csv`, `ZLL_V_LOGIT_COMMON_MODE_WORKSPACE_ENDPOINTS.csv`, and `ZLL_V_LOGIT_COMMON_MODE_WORKSPACE_SCAN.png` — exact workspace θV scan, endpoint checks and non-monotonicity diagnosis.
- `../exact_fits/v_logit_common_mode/closure_madgraph/trex/` and `../logs/v_logit_common_mode/closure_madgraph_*.log` — isolated exact workspace preflight; no profile fit or injection was run after the monotonicity gate failed.
- Exact signed-nuisance fit and injection tables remain under `../results/ZLL_CV_STAGE_NUISANCE_RAW_ENDPOINT_*.csv`.
- The isolated C/V/S geometry and 20-coordinate portability comparison are in `../results/ZLL_JOINT_RESPONSE_GEOMETRY.csv`.

The common-mode source calculation rechecks the exact nine-file ROOT input
lineage SHA-256 before reading histograms.  The parent-cell table is derived
from the already validated `ZLL_JOINT_RESPONSE_SUPPORT.csv`, retaining the
fit-visible [low,high) pT convention and the no-SV/usable-SV merge.
