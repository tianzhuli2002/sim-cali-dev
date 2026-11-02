# Current state of the simultaneous calibration, 20 October 2026

Evidence classes are kept separate: `EXACT` RooFit results, `LINEARISED`
likelihood projections, `SOURCE-LEVEL` measurements, and
`INVALID/SUPERSEDED` products. The combined results are exact product-NLL fits
from serialized TREx workspaces, not a combined TREx configuration fit. Direct
truth errors are combined independently in quadrature; paired fit/truth
covariance is unavailable.

## Decision

**No complete simultaneous calibration architecture is approved.** The
standalone Z charm C×V nuisance is exactly validated and remains the smallest
supported Z response component. It does not by itself make shared SFc/SFl safe.
Exact corrected C1/C4 fits now exist and pass status/Hesse/covQual 0/0/3. They
show that adding the Powheg Z stress transfers a large SFc residual into the TT
block. Topology-local SFl improves stressed closure but has unstable nominal
covariance and severe worst-bin error inflation. A separate Z SFc and its
combination with a local SFl both fail the nominal covariance gate, including
strategy-2 checks.

The b-side fit model stays frozen at BNF3 + existing m_lb structure + bLep c/l
controls + AX0. No new B-side template scan is justified; the simultaneous POI
sharing choice, including SFb transfer under generator stress, remains unapproved.

## W/charm

**Observation:** The corrected BNF3 W-B endpoint audit passes for 1,140 samples
across all five HistoFiles: Down=Nominal, intended Up−Nominal response, zero
missing endpoints and maximum discrepancy 3.8e−16. The linearised Herwig fit
gives SFc RMS 0.580 and combined RMS 0.845 at α=0.869±0.075. The corresponding
fixed-source and N(0,1)-constrained projections are also linearised, not exact.

**Observation:** The Herwig-derived selected-pair composition shifts and
composition-to-auxiliary relation are not portable to Sherpa. Herwig−Pythia
one-charm shifts are −1.22, −0.89 and −0.88 percentage points; Sherpa−Pythia
shifts are +0.61, +1.28 and +1.51. The auxiliary direction cosine reaches
−0.778 in one supported group, and a Sherpa profile of the Herwig composition
direction gives α=−1.753±0.216 and worsens SFc RMS 1.105→1.833.

**Interpretation:** The supported physical wording is a generator-dependent
response/association/acceptance of the genuine W→c leg that changes selected
one-charm W-pair composition. The retained tables do not isolate acceptance,
matching failure, label migration, replacement or fragmentation.

**Decision:** Free1c/R1c remain diagnostics. Do not float a rigid universal
Herwig-derived W response or correlate it with the Z charm mode. The exact
corrected W-B TREx jobs are still CPU-active in systematic pruning and have not
written a usable RooFitResult. Since source portability already fails, this
pending Herwig-only exact result cannot make W-B a universal nuisance.

The historical `tt_hw_sv` fit remains `INVALID/SUPERSEDED`; its one-HistoFile
endpoint defect, historical values and failure explanation are retained in
`Fit/reference/current/`.

## Zll charm response

**Observation:** One exact `Zll_CharmCV_PowhegLogit` mode reduces standalone
Powheg SFl RMS 2.878→0.462 (independent fit+truth RMS 0.389), with
α=1.0097±0.0862 and status/covQual 0/3. The same Powheg-derived mode leaves
MadGraph closure statistically compatible: 0.916→0.991 (independent RMS
0.802), α=0.3230±0.0810, status/covQual 0/3. The mode redistributes
P(C-child,V | truth charm,pT,PCBT) while preserving each parent total. Seven
HistoFiles are covered, no systematic histograms are missing, and 200
serialized-workspace parent checks close to 5.55e−16.

**Decision:** Retain one mode as a validated standalone response component;
do not add a second generator-difference mode. Charm-rate-only, charm C-marginal
and conditional-SV-only alternatives do not reproduce the full projected
Powheg correction. The exact candidate configs contain no broader Z generator
response, so the mode is `ADDITIONAL` relative to those tested configs.

## Combined product-NLL tests

The current exact inventory contains 25 canonical fit points in
`combined/EXACT_PRODUCT_RUN_INDEX.csv`; invalid first-pass C1/C4 rows are
excluded from the canonical matrix and preserved in separate invalidated CSVs.
The C0/AZS strategy-2 retry remains in its own directory but is excluded from
the matrix as a repeat minimization of the same scenario and architecture.
All corrected C1/C4 A0/AZ/AZS fits use the Herwig nominal PDF with its matched
Pythia target `obsData` and have status/Hesse/covQual 0/0/3.

C0/A0 is healthy. Under C3 (nominal TT + Powheg Z), shared AZ reduces Z SFl RMS
to 0.937 but leaves TT SFc/SFl RMS at 3.925/6.856. Under C4 (Herwig TT +
Powheg Z), AZ gives TT SFc 3.661 and Z SFc/SFl 1.669/1.114. The fitted C×V
coefficient is α=0.848±0.103 in C3 and 0.945±0.093 in C4. Its largest C3
correlations with shared SFc and SFl are 0.28 and 0.42; the corresponding C4
values are 0.22 and 0.39. Thus the residual is not explained by a nuisance
that is simply another SF parameter.

C1/AZ, the corrected Herwig TT + nominal Z stress, has TT SFc independent-error
RMS 1.232 and a nominal Z response coefficient 0.102±0.096. C1/AZS gives TT
SFc RMS 1.203. In C4/AZS, local Z SFl improves the Powheg Z SFl RMS to 1.080,
but TT SFc remains 3.529 and Z SFc 1.652.

A source-derived charm-efficiency transfer combined with C×V (AZE) improves
C3 TT SFc RMS to 1.739, with transfer coefficient 0.905±0.156, but TT SFl
RMS becomes 6.713. It therefore does not solve the joint calibration. AZS
stressed C3/C5 closures are near 1.0–1.3, but the nominal C0 and good Sherpa
C2 AZS fits fail Hesse/covariance. The C0 strategy-2 result is also
−1/304/covQual 0. Their worst TT SF uncertainty ratios reach 20.7 (Powheg)
and 37.2 (MadGraph), despite median ratios near 1.02.

A focused one-mode SFc split (`AZC`) and the source-supported combination
`AZSE` were tried after this failure. Both nominal C0 fits fail covariance at
strategy 1 (Hesse 300/covQual 0); strategy 2 gives `AZC` −1/304/0 and
`AZSE` −1/304/0. A C0/AZS rerun seeded from the converged C3/AZS SF values
still returns status/Hesse/covQual 0/300/0. The failed covariance RooFitResults
have zero parameter errors throughout, so no usable correlation or error
matrix can be recovered from them. AZCS, which splits Z SFc and SFl, has covQual 2, maximum
local c–l correlation 0.996 and independent Z SFc RMS 3.06 for Powheg and 2.19
for MadGraph. These do not validate topology-local SFc.

## POI universality

**SFc:** Shared SFc does not pass the Powheg combined stress (C3 TT RMS 3.925;
C4 TT RMS 3.661 independent-error pulls). Separate Z SFc is not accepted because
AZC/AZCS covariance or direct-truth closure fails. No SFc-sharing choice is
approved.

**SFl:** L0 shared SFl fails C3 (TT RMS 6.856 after the Z response). L1's
shared-SFl transfer has |ρ|=0.962 with SFl. L2's topology-local Z SFl improves
stressed Powheg/MG closures but fails nominal/good-model covariance and has
large worst-bin error inflation. No SFl-sharing choice is approved.

**SFb:** Corrected C1/C4 provide valid transfer evidence, but their joint
stress does not establish universal SFb: under C1 with AZ the TT b RMS is 0.702
while the nominal Z block reaches 2.921; under C4 AZ the Powheg Z b RMS is
2.649. The b-side response model stays frozen, but shared SFb is not certified
by these stresses.

q/g remains a real but subdominant source: matching removes 35–40% of the clean
same-generator discrepancy and 8–15% for the actual calibration pairing. Do not
split SFq/SFg.

## Smallest remaining gate

No present L0/L1/L2 POI arrangement passes exact stressed closure, nominal
covariance and uncertainty/correlation checks simultaneously. The remaining
issue is whether a topology transfer can be independently constrained without
making the topology-local SFs rank-deficient. The existing C×V and charm-
efficiency source directions have both been tested jointly; neither yields an
approved architecture. The two earlier C0/AZS retries at `roo_joint_azs_nominal_altstart/` and
`roo_joint_azs_nominal_altstart_reference_data/` are invalid start tests:
`z_local_sfs` are RooCustomizer variables outside `workspace.allVars()`, so
the earlier Asimov reset changed workspace SFs but missed local Z SFl. The
updated `set_reference`/`make_asimov` reset and restore those custom local
variables too. An AZS-local test gives identical weights in all 156 Z Asimov
bins when local `Zll_SFl_pcbt65_20_40` starts at 1.00 or 1.15, then restores
the requested fit start. The valid retry at
`combined/roo_joint_azs_nominal_altstart_reference_data_v2/C0_AZS_RUN_INFO.txt`
still returns 0/300/0. C0/AZC and C0/AZSE strategy-1 and strategy-2 attempts
remain under `roo_joint_azc_sf_share/`, `roo_joint_azc_strategy2/`,
`roo_joint_azse_minimal/` and `roo_joint_azse_strategy2/`; all fail covariance.
These alternate minimizations are not profile scans and do not establish
whether the cause is conditioning or insufficient information. Two leading
local-SF directions have now been profiled exactly with the other 985
parameters reoptimized: the largest-variance C3/AZS local-SFl mode (99.997%
`Zll_SFl_pcbt65_20_40`, σ=0.380) gives ΔNLL=0.559/0.534 at ±1σ with Migrad
0, and the largest-variance shared SFc mode from C3/AZ (99.89%
`SFc_pcbt65_140_400`, σ=0.154) applied to local Z SFc gives ΔNLL=0.579/0.566
with Migrad 0 at 500k calls. The corresponding 200k SFc profile hit the call
limit and is retained separately. A Z-only C0/AZC product control converges
with status/Hesse/covQual 0/0/2 and finite local-SFc errors, but its covariance
quality is not sufficient for final approval. Two additional conditional
profiles reuse the same local-SFl mode and scale: C0/AZSE gives
ΔNLL=0.564/0.530 at ±1σ, and good-Sherpa C2/AZS gives ΔNLL=0.566/0.532; all
four conditional points have Migrad status 0. The dominant local-SFl mode
therefore has curvature in nominal AZS, nominal AZSE and good-Sherpa AZS, but
the remaining local-SF modes, full cross-covariance and AZSE transfer
directions remain unvalidated. The minimum remaining work is a stable full
nominal and good-Sherpa covariance/eigenmode assessment for AZS/AZC/AZSE. A
topology-local SFb alternative is secondary and should be tested at C0/C1/C4
if c/l sharing is resolved. Until then, keep the standalone Z mode available
for study, do not freeze shared or split SFb/SFc/SFl, and do not run the
real-data simultaneous fit.

The pending W-B exact TREx jobs are not a blocker for this POI decision because
the source-level portability gate already rejects a universal W nuisance. Their
outputs remain preserved and active.
