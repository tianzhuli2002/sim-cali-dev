# Truth flavour and production-origin contract

Contract version: `flavour-origin-v1`, frozen 2026-10-19 before campaign production.

## Audited inputs

The branch audit is recorded in [`TRUTH_BRANCH_AUDIT.csv`](TRUTH_BRANCH_AUDIT.csv).
It inspected up to 5,000 entries from one Run-3 ttbar upstream MCMC file
(DSID 601229, mc23a; 56,143 tree entries), one Run-3 Zll upstream MCMC file
(DSID 601189, mc23a; 9,733 entries), one Run-2 ttbar file (DSID 410470,
mc20a; 28,788 entries), and the compact ttbar q/g smoke ntuple. The MCMC tree
is `reco`. In the sampled Run-2 and Run-3 ttbar and Run-3 Zll trees, the main
jet truth vectors are `vector<int>`, are present for all entries, and have the
same length as `jet_pt_NOSYS` in every sampled entry.

The maintained flavour field is `jet_TruthFlavour`. It takes the standard
exclusive-cone values 0 (light), 4 (charm), and 5 (bottom) in the Run-3
representatives. The Run-2 representative also has value 15 (tau), which is
outside the requested b/c/light result and is retained in raw QA. In the
sampled files, `jet_TruthFlavour` equals `jet_HadronConeExclTruthLabelID`.
The latter is an independent audit cross-check; analysis selection uses the
maintained `jet_TruthFlavour` field.

`jet_PartonTruthLabelID` is the origin input. The existing task-log audit
records the ntuple mapping
`OutJets_NOSYS.PartonTruthLabelID -> jet_PartonTruthLabelID`; the producer
configuration for the upstream DAOD decoration itself is not embedded in
these files. The official ATLAS
[`Analysis::JetPartonTruthLabel` implementation](https://atlas-sw-doxygen.web.cern.ch/atlas-sw-doxygen/atlas_main--Doxygen/docs/html/d2/db5/classAnalysis_1_1JetPartonTruthLabel.html)
initializes the label to `-1`, skips top quarks among ghost-associated
partons, and stores the absolute PDG ID of the highest-energy eligible
ghost-associated parton. The ATLAS
[`JetFlavourInfo` implementation](https://atlas-sw-doxygen.web.cern.ch/atlas-sw-doxygen/atlas_main--Doxygen/docs/html/d0/d2e/JetFlavourInfo_8cxx_source.html)
documents the exclusive-cone hadron-flavour label used for the b/c/light
classification.

## Disjoint origin categories

The same disjoint categories are used for each requested truth flavour. The
raw `PartonTruthLabelID` is retained in source QA and never overwritten.

| `truth_flavour` | `origin` | Exact classifier | Meaning |
|---:|---|---|---|
| 0 | `quark-associated` | `abs(PartonTruthLabelID) in {1,2,3}` | light jet associated to a light quark parton |
| 0 | `gluon-associated` | `PartonTruthLabelID == 21` | light jet associated to a gluon parton |
| 0 | `other-or-unclassified` | all other labels, including `-1` | no q/g assignment under this contract |
| 4 | `quark-associated` | `abs(PartonTruthLabelID) == 4` | charm jet associated to a charm parton |
| 4 | `gluon-associated` | `PartonTruthLabelID == 21` | charm jet associated to a gluon parton |
| 4 | `other-or-unclassified` | all other labels, including `-1` | no q/g assignment under this contract |
| 5 | `quark-associated` | `abs(PartonTruthLabelID) == 5` | bottom jet associated to a bottom parton |
| 5 | `gluon-associated` | `PartonTruthLabelID == 21` | bottom jet associated to a gluon parton |
| 5 | `other-or-unclassified` | all other labels, including `-1` | no q/g assignment under this contract |

For heavy flavour these names describe leading ghost-associated parton
association. They do **not** establish literal `g -> bb` or `g -> cc`
ancestry. The audited upstream files have no direct parent/ancestor links,
heavy-hadron multiplicity branches, extended hadron-cone truth label, or
truth-particle barcode/child-PDG fields among the candidate branches. The
extended fields `jet_TruthFlavourExtended` and
`jet_GhostTruthFlavourExtended` are present, but the exact small-R producer
mapping/version is not tied to these files. They remain QA only. ATLAS source
shows extended labels such as 44/55 in a separate large-R truth-labeling
context; that is not enough evidence to apply those meanings to these small-R
MCMC branches.

The current ATLAS `BTaggingContent` small-R output list names the standard
decorations `HadronConeExclExtendedTruthLabelID` and
`HadronGhostExtendedTruthLabelID`, along with per-hadron ID, PDG ID, barcode,
and kinematic fields. The audited MCMC files do not contain those standard
extended-label or ancestry fields under any discovered prefix. The custom
`TruthFlavourExtended` names therefore cannot be equated to a particular
standard extended label without their producer mapping.

The main plots therefore say `quark-associated` and `gluon-associated` for
all flavours. Light-jet association is the established q/g discriminator in
this producer contract; heavy-flavour results are proxy-level. No ambiguous
label is silently moved into q or g. Raw label `-1`, non-matching partons,
and any other raw values remain in `other-or-unclassified` for partition and
composition closure.

## Top/W truth roles

The current ttbar frame derives top-role match indices and the compact W
ntuple carries `jet_top_role_mask_NOSYS` and `jet_top_assoc_status_NOSYS`.
These are reconstructed-jet role matches to the truth top decay products,
not parent links for the jet's ghost-associated parton. They are retained as
role QA to identify selected probes matched to top-b or W-daughter roles.
They do not change the disjoint q/g classifier
above, and are not used to claim literal heavy-flavour ancestry. In
particular, a bLep role match supports a top-decay probe interpretation, but
does not prove the hadron-level origin of every truth-b jet in the sample.

The exact six-role ordering is fixed by the current
`TtbarSingleLeptonCalibrationFrame`: bit 0 is `b_afterFSR_from_t`, bits 1 and
2 are `Wdecay1/2_afterFSR_from_t`, bit 3 is `bbar_afterFSR_from_tbar`, and
bits 4 and 5 are `Wdecay1/2_afterFSR_from_tbar`. The bit mask is built from
the unique reco-jet indices in `event_jet_truth_idx` when present, or from the
six scalar `jet_dRmatched_to_Ttbar_MC_*_afterFSR_*` indices and corresponding
match counts. The selected-probe QA keeps the raw mask and association state
and decodes each role bit. `jet_top_assoc_status_NOSYS` is 1 for a jet
assigned to a supported role, 0 when the producer reports no role match, and
-1 when role matching is incomplete/unavailable; status -1 is not treated as
an unambiguous non-match. For selected W probes, a W-daughter role match is
consistent with the reconstructed hadronic-W probe. For the electron bLep
probe, a top-b-role match establishes association to one of the top-pair b
roles, while this compact output does not encode which b role is on the
leptonic side. The role QA is therefore kept separate from the q/g SF table.

## Missing information and required production

The existing compact q/g ntuples contain the raw flavour and parton-label
information needed for all b/c/light W-probe results. The existing Zll
weighted/count summary parents also retain these dimensions, so no new Zll
summary production is required for this contract. The compact ttbar q/g
ntuples only select the muon W-probe population and do not contain the current
electron calibration region's selected `bLep` probe. A minimal new ttbar
summary pass is therefore required for `tt_e_blep`; it can use the same
upstream MCMC vectors and the current custom frame. No additional truth
ancestry ntuple pass can recover parent/ancestor information because those
branches are absent from the audited upstream files.

An ancestry-level heavy-flavour study would require the upstream producer to
retain a per-jet truth-particle parent chain (or a versioned producer
classification that explicitly records `g -> bb` / `g -> cc`). Heavy-hadron
multiplicity alone would identify only a splitting-enriched sample. For an
exact selected bLep leptonic-side role diagnostic, the current frame already
computes `jet_bLep_top_origin_NOSYS`; that scalar is not in this minimal
ntuple's branch list. The saved six-role mask records whether the selected
bLep jet matches either top-pair b role, but cannot distinguish the
leptonic from hadronic b side in every event.

## ATLAS references

1. [`Analysis::JetPartonTruthLabel`](https://atlas-sw-doxygen.web.cern.ch/atlas-sw-doxygen/atlas_main--Doxygen/docs/html/d2/db5/classAnalysis_1_1JetPartonTruthLabel.html): ghost-associated partons, top skipping, highest-energy choice, absolute PDG ID, and missing sentinel.
2. [`JetFlavourInfo.cxx`](https://atlas-sw-doxygen.web.cern.ch/atlas-sw-doxygen/atlas_main--Doxygen/docs/html/d0/d2e/JetFlavourInfo_8cxx_source.html): exclusive-cone hadron flavour label and ghost-final-hadron flavour mapping.
3. [`JetAnalysisConfig.py`](https://atlas-sw-doxygen.web.cern.ch/atlas-sw-doxygen/atlas_main--Doxygen/docs/html/da/d46/JetAnalysisConfig_8py_source.html): standard output configuration for `HadronConeExclTruthLabelID` and `PartonTruthLabelID`.
4. [`JetTruthLabelingTool.cxx`](https://atlas-sw-doxygen.web.cern.ch/atlas-sw-doxygen/atlas_main--Doxygen/docs/html/d7/d33/JetTruthLabelingTool_8cxx_source.html): extended heavy-flavour labels in its documented large-R labeling context; not applied to these small-R branches.
5. [`BTaggingContent.py`](https://atlas-sw-doxygen.web.cern.ch/atlas-sw-doxygen/atlas_main--Doxygen/docs/html/d8/dfb/namespacepython_1_1BTaggingContent.html): standard small-R truth-label output names, including the extended labels and per-hadron detail fields absent from the audited inputs.

These sources establish the standard ATLAS label semantics. The exact
upstream derivation algorithm instance for the custom MCMC's
`PartonTruthLabelID` decoration is not identified by the ROOT file itself;
the task logs establish its pass-through field mapping only. The contract
therefore preserves that provenance limitation explicitly.
