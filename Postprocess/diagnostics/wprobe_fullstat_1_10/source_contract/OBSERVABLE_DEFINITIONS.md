# Authoritative observable definitions

Sources: Root/Variables.cc (`averageLightJetsSVMass`, `lightJetsSVState`,
GN2 probability/status and charm-score helpers),
Root/TtbarSingleLeptonCalibrationFrame.cc (column definitions/selection),
FastFramesConfig/TtbarSingleLeptonCalibration.yml (source axes),
Fit/src/config_tools/region_renderer.py (`cl_enhanced_sv_mass_binning`).

W1 is the higher-pT reconstructed HyPER W jet (first index on a pT tie),
W2 is the lower-pT jet (second index on a tie). All pT, PCBT, mass, score and
truth coordinates use that ordering. Fitted flavour is l=0,c=1,b=2; ordered
code = 3*f(W1)+f(W2), hence ll,lc,lb,cl,cc,cb,bl,bc,bb. lc and cl stay distinct.
One-charm = lc+cl; b-containing = lb+bl+cb+bc+bb. No extra truth category exists.

Valid individual SV mass is finite and strictly positive. Invalid/no-SV is
-1000 MeV. The source positive-mass bin beginning at zero therefore contains
positive masses, not physical zero-SV events. Encoded W SV is:

* neither valid / invalid indices: -1000 MeV;
* both valid: min((m1+m2)/2, 9900) MeV;
* W1 only: min(10000+m1,19900) MeV;
* W2 only: min(20000+m2,29900) MeV.

The encoding preserves single-probe identity before likelihood coarsening;
both-valid averaging already loses ordered masses. The event helper's state
IDs are both=0,W1only=1,W2only=2,neither=3. Diagnostic labels NONE,W1_ONLY,
W2_ONLY,BOTH are named categories, not a replacement of that integer ABI.

Current likelihood SV0: if either probe is PCBT100, bin edges are
[-1000,0,10000,26000] MeV: NONE, BOTH, SINGLE_MERGED. W1-only and W2-only
are merged. With neither probe PCBT100, [-1000,26000] gives one count and
discards SV state entirely. Source content AND SumW2 above 26000 are zero
in these three signal files; this observation is not a general flow policy.

C_i = pc_i/(pc_i+pu_i+ptau_i). This is charm versus light, not charm versus b.
Probability statuses: 0 valid; 1 invalid jet index; 2 vector bounds;
3 nonfinite probabilities; 4 outside [0,1]; 5 nonpositive probability sum or
CvsLight denominator. Event status is 0 both valid, 1 invalid W1,
2 invalid W2, 3 both invalid. CvsLight invalid sentinel is -1000;
derived scalar invalid sentinel is -1. Both per-probe statuses must be valid.

PLL=(1-C1)(1-C2); PLC=(1-C1)C2; PCL=C1(1-C2); PCC=C1*C2.
D1C_MAX=max(C1,C2). EXACT1C=PLC+PCL.
EXACT1C_VS_LL=(PLC+PCL)/(PLL+PLC+PCL), undefined denominator → -1.
PCC is explicitly omitted from the last denominator. Thus C1=C2=0.9 gives
EXACT1C=0.18 and EXACT1C_VS_LL≈0.947 despite PCC=0.81.
Stored scalar axes are read directly; scalars are not recomputed from coarse
primitive source bins for scans.

mjj is the invariant mass of the two reconstructed W jet four-vectors in GeV.
mult3 is HyPER TopHad*TopLep*WHad confidence. Individual mSV uses MeV.
Candidate thresholds must coincide with exact stored axis edges.

PCBT labels name exclusive intervals: 100→100–90, 90→90–85, 85→85–77,
77→77–70, 70→70–65, 65→65–0. C77 is rank4, C65 rank6. Problem-coordinate
population tables take the union of either matching W slot without double
counting; they are population diagnostics, not fitted SF biases.
