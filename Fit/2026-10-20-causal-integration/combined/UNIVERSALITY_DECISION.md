# SF sharing decision, 20 October 2026

## Decision

**No SFb, SFc or SFl sharing choice is approved for the final simultaneous
calibration.** The exact product-NLL stress matrix includes corrected C1/C4
routes and nominal C0 closure. No candidate passes generator closure and a
healthy nominal/good-model covariance together.

## SFc

- Shared SFc fails Powheg transfer: TT SFc independent-error RMS is 3.93 in
  C3/AZ and 3.66 in C4/AZ.
- The source-derived Z charm-efficiency transfer (`AZE`) reduces C3 TT SFc RMS
  to 1.74, with `theta_Z_CharmEfficiencyTransfer=0.905±0.156`, but TT SFl RMS
  rises to 6.71.
- Separate Z SFc (`AZC`) fails the full nominal C0 Hesse/covariance gate at
  strategy 1 (0/300/covQual 0) and strategy 2 (−1/304/0). Its Z-only C0 fit
  converges with covQual 2 and finite local-SFc errors. A conditional profile
  of the leading C3/AZ shared-SFc mode applied to local Z SFc gives ΔNLL
  0.579/0.566 at ±1σ with Migrad status 0 at 500k calls. The profile is
  recorded in `NOMINAL_LOCAL_SF_PROFILE/C0_AZC_PROFILE_500K/`; it demonstrates
  curvature in that one direction, but the full joint AZC covariance is still
  unavailable.
- Splitting Z SFc and SFl (`AZCS`) gives covQual 2, a maximum local
  `|rho(SFc,SFl)|=0.996`, and Z SFc independent-error RMS 3.06 for Powheg and
  2.19 for MadGraph.

**Conclusion:** shared SFc is not validated; separate SFc is not validated.

## SFl

- Shared SFl closes C0 nominally, but under C3/AZ it leaves TT SFl RMS 6.86
  while Powheg Z SFl is 0.94.
- The shared-SFl light-transfer mode (`AZL`) is not independently identified:
  `|rho(theta_L,SFl)|=0.962`.
- Separate Z SFl (`AZS`) brings stressed C3/C5 topology SFl RMS near 1.0–1.3,
  but nominal C0 and good Sherpa C2 fits fail Hesse/covariance. C0 also fails
  under strategy 2. The earlier alternate-start retries are invalid because
  their Asimov reset missed the custom RooCustomizer local SFs. The local-SF-
  aware reset was verified over all Z Asimov bins; its corrected retry still
  fails Hesse.
  Worst TT error ratios reach 20.7 for C3 and 37.2 for C5.
- Combining the source-derived charm-efficiency mode with local Z SFl (`AZSE`)
  also fails nominal C0 covariance at strategies 1 and 2.

**Conclusion:** neither shared nor split SFl is validated. Raw topology stress
alone is not evidence of intrinsic non-universality.

## SFb

The corrected C1/C4 fits are healthy, but shared SFb shows stress transfer: in
C1/AZ, TT SFb RMS is 0.70 while nominal Z SFb RMS is 2.92; in C4/AZ, Herwig TT
SFb RMS is 0.93 while Powheg Z SFb RMS is 2.65. The b template model remains
frozen at BNF3 + existing m_lb + bLep c/l + AX0. These product fits do not justify a new b template nuisance and do not certify
shared SFb. A topology-local Z SFb split is not yet tested; if the c/l POI
architecture is resolved, test the minimal split in C0/C1/C4.

## What is and is not established

- The standalone Z charm C×V mode is exact, source-derived, parent-preserving,
  identifiable and portable enough between Powheg and MadGraph for its tested
  standalone use.
- The C×V coefficient has moderate rather than near-unit correlation with
  SFc/SFl in the combined fits; it does not by itself remove cross-topology SF
  bias.
- No W nuisance is selected because the Herwig source direction is not
  portable to Sherpa. The two W source mechanisms are not correlated by
  assumption.
- q/g composition contributes but is not dominant for the actual calibration
  pairing; no SFq/SFg split is selected.

## Remaining gate

The split-SF RooFitResults return no usable parameter errors after Hesse failure,
so the current outputs cannot distinguish optimizer conditioning from a true
lack of independent information in all local SF modes. Two nominal C0
conditional profiles now show curvature: the largest-variance C3/AZS local-SFl
mode (99.997% `Zll_SFl_pcbt65_20_40`, σ=0.380) gives ΔNLL=0.559/0.534 at ±1σ,
and the leading C3/AZ shared-SFc mode applied to local Z SFc gives
ΔNLL=0.579/0.566. Both reoptimize the other 985 parameters and converge with
Migrad status 0. The latter used a 500k-call limit; its earlier 200k attempt
hit the call limit. The same local-SFl mode and C3/AZS scale were also profiled
in C0/AZSE (ΔNLL=0.564/0.530) and good-Sherpa C2/AZS (ΔNLL=0.566/0.532), with
Migrad status 0 at all four points. These results establish curvature along
the selected leading directions under nominal AZS/AZSE and good-Sherpa AZS.
They do not recover the full local-SF covariance, other local-SFl modes or
AZSE transfer-direction covariance. The corrected C0/AZS alternate-start fit
still fails Hesse (0/300/covQual 0) after the local RooCustomizer SF reset was
fixed and validated bin by bin.

The precise remaining gate is a stable full covariance/eigenmode assessment
for local-SF AZS/AZC/AZSE at nominal C0 and good Sherpa C2, including the
AZSE transfer directions. Existing RooFitResults have no usable covariance
after Hesse failure, so the current exact outputs cannot distinguish numerical
conditioning from a genuinely underconstrained local-POI combination. The
smallest decisive calculation is the profiled local-POI covariance block (all
20 coordinates and cross terms) at C0 and C2, with the remaining workspace
parameters profiled, followed by stability checks at a second sensible start.
Use the serialized workspaces and reference pseudo-data already recorded in
the run info; no new samples are required. This gate blocks choosing L0/L1/L2
and therefore blocks freezing a simultaneous calibration. A topology-local Z
SFb test at C0/C1/C4 is secondary and should follow only if c/l sharing is
resolved.
