# `PartonTruthLabelID` producer contract

Both topology paths classify the raw `jet_PartonTruthLabelID` field using the
ATLAS `PartonTruthLabelID` producer contract. The campaign does not infer q/g
identity from `TruthFlavour`, and does not convert a missing label into a
light-quark or gluon category.

## Ntuple pass-through evidence

The exact Run-3 MCMC tasks use TopCPToolkit 3.3.0 and `runTop_el.py`. Retrieved
PanDA task parameters for all twelve ttbar tasks (DSIDs 601229, 601414, 700809,
and 700810 in mc23a/d/e) report the same execution configuration. Representative
payload logs for each generator show the active `SingleLeptonSimultaneous`
`reco.yaml` output mapping:

```text
OutJets_NOSYS.PartonTruthLabelID -> jet_PartonTruthLabelID type=int
```

The inspected representative ttbar task IDs were 53115227 (Powheg+Pythia8),
53115238 (Herwig7), and 53115256 (Sherpa). The corresponding `DiLeptonOSZpeak`
mapping was seen in representative Zll tasks 53045121 (Powheg+Pythia8),
53045133 (Sherpa), and 53045181 (MadGraph+Pythia8). Those logs establish that
the ntuple field is written as an integer pass-through from
`OutJets_NOSYS.PartonTruthLabelID`; they do not identify which upstream
derivation algorithm instance attached the decoration to each source DAOD.

The [ATLAS `Analysis::JetPartonTruthLabel` implementation](https://atlas-sw-doxygen.web.cern.ch/atlas-sw-doxygen/atlas_main--Doxygen/docs/html/d2/db5/classAnalysis_1_1JetPartonTruthLabel.html)
initializes the label to `-1`, skips top quarks among ghost-associated partons,
selects the associated parton with the largest energy, and stores its absolute
PDG ID. The [ATLAS PHYSLITE variable documentation](https://atlas-physlite-content.web.cern.ch/test_trf_q443_phys_physlite_ca.html)
describes `PartonTruthLabelID` as the PDG ID of the highest-energy
ghost-associated parton.

## Analysis categories and validation

The category is applied inside the existing `TruthFlavour == 0` truth-light
denominator:

| Raw `PartonTruthLabelID` | Category |
|---:|---|
| `1`, `2`, `3` | `uds` |
| `21` | `gluon` |
| Any other positive ID | `other` |
| `-1` | `unavailable` |

Raw ID `0` is not a PDG ID and is not the documented missing-label sentinel.
Values below `-1` also violate the producer contract. Both fail explicitly with
the source file, histogram/cell or ntuple entry in the error context; neither is
silently assigned a category. The raw values remain in the common parent and
the QA output.

The combined topology smoke parents contain raw IDs `-1, 1, 2, 3, 4, 5, 21`
for each checked generator chain (Zll Powheg, Sherpa, MadGraph; ttbar Powheg,
Sherpa, Herwig). No zero or other negative labels were observed in those smoke
inputs. This is smoke-level QA only; full-source QA is produced by the same
aggregator after the complete Zll and ttbar productions are available.
