# W-match and truth-origin audit

## Source finding

The archived Sherpa compact parents report W-daughter match count -1 because
their producer only recognized event_jet_truth_idx. That vector is absent
from the checked Sherpa source files, but each file contains a complete
six-parton scalar match schema.

| DSID | Inspected source file |
|---|---|
| 700809 | /data/leet/ntuples/ttbar_sherpa_sim_cali/user.leet.700809.Sh.DAOD_PHYS.e8562_s4369_r16083_p7266.CNF_1LS_X_c349185_output/user.leet.51596974._000425.output.root |
| 700810 | /data/leet/ntuples/ttbar_sherpa_sim_cali/user.leet.700810.Sh.DAOD_PHYS.e8562_s4162_r15540_p7266.CNF_1LS_X_c349185_output/user.leet.51596975._000084.output.root |

Each file has six Int_t closest-reco-jet indices named
jet_dRmatched_to_Ttbar_MC_* and six Int_t multiplicities named
n_jet_matched_to_Ttbar_MC_*. Their role order is
[b_t, W1_t, W2_t, bbar_tbar, W1_tbar, W2_tbar]. On the first 5,000 events
from each source, every multiplicity equals the number of reconstructed jets
within ΔR < 0.3. A zero count corresponds to index -1; for nonzero counts the
stored index is the nearest reconstructed jet. A count greater than one is
not a unique parton-to-jet link and is retained as ambiguous.

Powheg+Pythia uses the separate event_jet_truth_idx vector schema. Its
vector<int> has six roles and all indices were -1 or in range in a 5,000-entry
check of DSID 601229:

/data/sdellasa/QT_SimCalib/ntuples/raw/MC/chunk4/user.dbaronmo.601229.PhPy8EG.DAOD_PHYS.e8514_s4159_r15530_p6697.CNF_SLC_73b3989_output/user.dbaronmo.47454135._001308.output.root

## Code correction

Root/TtbarSingleLeptonCalibrationFrame.cc accepts either the exact six-role
vector schema or the complete Sherpa scalar index/count schema. A partial
scalar schema, inconsistent count/index pair, out-of-range index, malformed
vector, or missing match input for Sherpa DSID 700809/700810 fails with
context. Only count-one scalar links enter the unique role indices. Count-zero
links mean no matched reconstructed jet; counts greater than one set the
nonunique-match category.

Sherpa and Powheg now use the same hadronic-side selection, W-role extraction,
match count, ambiguity, and primary-origin logic. A unique hadronic-W side
requires at least one W-daughter match on one side and none on the other. An
unassigned b/c jet is not called additional heavy flavour unless both top-b
roles are uniquely linked. Existing top-b and overlapping-role checks take
priority. If top-b links are missing or nonunique, the affected origin remains
ambiguous.

The old compact parents still contain their historical -1 values; they have
not been rewritten. The source links were usable in a focused new production,
so the old result is stale with respect to matching logic rather than a
genuine absence of Sherpa truth information.

## Minimal C65 parent and exact-support validation

FastFramesConfig/TtbarSingleLeptonCalibration.yml defines one
MuonCalibrationC65TruthOriginParent. It uses the exact muon T0 selection and
the C65×C100 rank pairs (6,1) or (1,6), with MC only. Its 14 joint axes are
average mSV in the three fit bins, W1/W2 pT, W1/W2 PCBT rank, active C65
raw-GN2 state, ordered W-pair flavour, exclusive primary origin, W-daughter
match count, ambiguity reason, nonunique-match flag, pair SV state, W-pair
mass, and hyper_mult3. Data is excluded. Origin codes are:

| Code | Primary origin |
|---:|---|
| 0 | two W daughters |
| 1 | one W daughter |
| 2 | leptonic-top b |
| 3 | hadronic-top b |
| 4 | additional b |
| 5 | additional c |
| 6 | unmatched radiation |
| 7 | ambiguous or inconsistent |

Invalid raw GN2 is retained as a separate parent state. It is combined with
the <6 child only when projecting to the existing fit partition, preserving
the current template definition.

The full-support production used the exact 2,251 existing Sherpa paths in
/home/leet/FF/metadata_sim_cali_10_6/filelist.txt for DSIDs 700809/700810 in
mc23a, mc23d, and mc23e (700809: 86/248/722 files; 700810: 92/217/886
files). All paths existed before production. It processed 119,251,245 events
and wrote the focused two-parent outputs to
/tmp/c65_sherpa_full_2026-10-04_v2/histograms/. No candidate fit or systematic
stage was run.

The audit opened all three output files and found the required 16D raw parent
and 14D C65 parent in each. All stored contents and squared errors were finite;
both parents have positive, nonzero total SumW2 support. The existing C65 axes projected from the raw parent close cell by
cell to the new parent:

| Campaign | Raw selected sparse cells | Projected cells | Closure failures | SumW | SumW2 | Maximum absolute cell delta (SumW, SumW2) |
|---|---:|---:|---:|---:|---:|---:|
| mc23a | 14,188 | 525/525 | 0 | 3,257.86687446 | 11,744.7712366 | (2.84e-13, 1.82e-12) |
| mc23d | 29,966 | 636/636 | 0 | 2,890.77577277 | 4,581.29049423 | (3.69e-13, 2.84e-13) |
| mc23e | 107,471 | 814/814 | 0 | 9,389.80539204 | 16,313.4103788 | (5.01e-12, 1.18e-11) |
| all Sherpa | 151,625 | 872/872 | 0 | 15,538.4480393 | 32,639.4721097 | (4.55e-12, 1.27e-11) |

Per-sample closure is recorded in C65_TRUTH_ORIGIN_CLOSURE.csv. The complete
joint marginals are in C65_TRUTH_ORIGIN_MARGINALS.csv. Their paths are in this
diagnostics/c65 directory.

## Full-support bl/lb origin result

For the four fitted C65 pT bins [20,400), the nominal Sherpa bl/lb cells have
the following exclusive primary-origin marginals. SumW2 fractions use the
stored event-weight squares. Signed SumW is preserved.

| Ordered pair | Total SumW | Total SumW2 | Known top-b SumW (fraction) | Additional-b SumW (fraction) | Ambiguous SumW (fraction) |
|---|---:|---:|---:|---:|---:|
| lb | 4,036.959710 | 7,459.624335 | 2,666.936511 (66.1%; 72.4% of SumW2) | 466.792686 (11.6%) | 873.124016 (21.6%) |
| bl | 7,890.057609 | 17,028.912115 | 5,804.137953 (73.6%; 79.8% of SumW2) | 296.881189 (3.8%) | 1,685.171103 (21.4%) |

Known top-b is the sum of exclusive leptonic-top-b and hadronic-top-b codes.
The residual category is not reassigned: even if every ambiguous event were
non-top-b, known top-b still exceeds all other labelled origins combined in
both ordered pairs. In the four fitted pT bins, the combined bl/lb top-b
fraction is 61.2%, 73.7%, 76.3%, and 63.6%, respectively. The top-b SumW
fractions also remain dominant in both raw-GN2 children: 73.6% and 73.6% for
bl lt6/ge6, and 64.6% and 66.8% for lb lt6/ge6. Across the three stored mSV
bins, they are 74.2%, 80.8%, and 73.4% for bl, and 68.7%, 67.2%, and 65.9%
for lb. The SumW2 counterparts and complete joint cells are in the marginal
CSV.

The parent also contains a [400,495) pT tail so closure covers all selected
source support. It contributes only 13.54 SumW to bl/lb and is outside the
four fitted C65 pT bins; it is not used to decide the fitted-range origin
status.

The unresolved/inconsistent category remains 21.5% of fitted-range bl/lb
SumW (18.8% of SumW2). It is a real limit on detailed attribution and is kept
visible in the marginal CSV. It does not overturn the dominance of uniquely
linked top-b jets.

The Phase 1F result is:

SHERPA_ORIGIN_LABEL_STATUS=BUG_FIXABLE
BL_LB_ORIGIN=TOP_B_LEAKAGE_DOMINANT

The archived parent was produced with incomplete vector-only matching logic.
The bug is fixed for new production; historical outputs and fit decisions are
unchanged. A1 remains rejected and K1 remains the accepted baseline. The
origin result does not justify a new fit by itself.

## Smoke checks and commands

One-file Sherpa checks for both DSIDs and one-file Powheg+Pythia check passed;
their raw-parent projections close in SumW and SumW2. They validate the input
adapters and are not used as full-sample origin results.

The full-support audit is reproducible with the maintained Fit environment:

cd /home/leet/FF/sim_cali_test/Fit
source setup.sh
python3 2026-10-04-c65-resolution-campaign/execution/audit_c65_truth_origin_parent.py \
  --histogram-dir /tmp/c65_sherpa_full_2026-10-04_v2/histograms \
  --output-dir 2026-10-04-c65-resolution-campaign/diagnostics/c65
