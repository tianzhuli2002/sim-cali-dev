# Zll hard-process recoil-parton origin audit

Audited 2026-10-19. Result:

```text
Zll hard-process recoil-parton origin = unavailable
```

No official, generator-robust truth role exists for the outgoing hard-process
QCD quark or gluon recoiling against the Z in Z+jets. The common ttbar/Zll
comparison therefore keeps the jet-level `PartonTruthLabelID` association
(`TRUTH_ORIGIN_CONTRACT.md`) and no Z hard-origin classifier is built.

## What was inspected

TopCPToolkit checkout `/data/leet/ftagntuples/TopCPToolkit` (tag `v3.3.0`,
detached HEAD; untracked local configs left untouched):

- `share/configs/DiLeptonOSZpeak/parton.yaml` and
  `share/configs/SingleLeptonSimultaneous/parton.yaml` are identical. Both
  request `PartonHistory: histories: 'Ttbar.TtbarLight'` and write only
  `TopPartonHistoryTtbar` / `TopPartonHistoryTtbarLight`. On Z+jets these
  histories have no top-decay content.
- `python/PartonMatchConfig.py` and `Root/PartonMatchAlg.cxx`: the matcher
  takes an ordered list of truth-role names (`jetTruthRoles`,
  `leptonTruthRoles`) and, per role, writes the closest selected reco-jet
  index within `criticalDR` (default 0.3) and the candidate count
  (`jet_dRmatched_to_<role>`, `n_jet_matched_to_<role>`). It only reads roles
  already decorated by a PartonHistory; it does not build any truth record.
  Built-in aliases are `wtb`, `ttbar`, `ttbb`, `ttz`, `tth`, `tttt`; none
  defines a Z recoil parton.
- Commit `188d6ab5` (issue #219) generalised the older
  `PartonToJetsMatchAlg` from lepton+jets ttbar to further top topologies
  (`Ttbar`, `FourTop`). It adds no V+jets topology.

Athena `TruthPartonLevelAnalysisAlgorithms/PartonHistoryConfig.py`
(AnalysisBase 25.2.115, newest on CVMFS): the supported histories are
`Ttbar`, `TtbarFCNC`, `Ttbarbbbar`, `Ttbarccbar`, `Ttz`, `Ttw`, `Tth`,
`Ttgamma`, `Tq`, `Tzq`, `Thq`, `Tqgamma`, `Wtb`, `FourTop`, `HWW`,
`WW_nonresonant`, `HWW_nonresonant`, `HZZ`, `Zb`, `Ztautau`. The only
Z-plus-parton history is `Zb` (Z, b, bbar). It identifies associated
b-quarks, not a generic outgoing light quark or gluon, and its definition for
multi-leg merged Sherpa/MadGraph samples is not established here.

The Zll upstream MCMC (`TRUTH_BRANCH_AUDIT.csv`, `zll_run3_mcmc`, 3171
branches) contains no PartonHistory or PartonMatch branches. Its only jet truth
fields are `jet_TruthFlavour`, `jet_HadronConeExclTruthLabelID`,
`jet_PartonTruthLabelID`, `jet_GhostTruthFlavour` and the custom
`*Extended` labels.

## Consequence

A Z recoil hard-origin label would need a homemade traversal of
generator-specific status codes or barcodes in the truth record. That is
excluded by the campaign rules. The Zll probes are characterised only by the
common jet-level association. The hard-process ancestry study is done in
ttbar, where the top-decay roles exist (`TTBAR_HARD_ROLE_CONTRACT.md`).
