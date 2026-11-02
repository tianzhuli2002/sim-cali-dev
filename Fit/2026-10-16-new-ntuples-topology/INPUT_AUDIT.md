# New ntuple input audit

This campaign folder isolates the new truth-ID work from the existing dirty worktree. Input data and audit outputs are under `/data/leet`.

## Sources inspected

- Dataset list: `/data/leet/ntuples/sim_cali_ttbarSL_Zjets/datasets.txt` (189 unique exact user dataset names).
- Supplied filelist: `/data/leet/ntuples/sim_cali_ttbarSL_Zjets/filelist.txt` (5,123 unique one-column XRootD PFNs).
- Parent-DID join: `/data/leet/ntuples/sim_cali_ttbarSL_Zjets/filelist_parent_map.csv` (69 task IDs; task counts sum to 5,123).
- `produce_sum_weights_file.py --help` and its `_read_filelist` implementation were inspected. It requires four fields per line (`DSID campaign data_type PFN`); the supplied filelist contains one PFN field, so it cannot be passed directly.
- The maintained `FastFramesConfig/TtbarSingleLeptonCalibration.yml` still points to the older `/home/leet/FF/metadata_sim_cali_10_6/filelist.txt` and `sum_of_weights.txt`. No `jet_PartonTruthLabelID` references exist in the current `Calibrator`, `Root`, or `FastFramesConfig` source.

The canonical manifest retains all 189 dataset-list rows and reports counts from the supplied PFN filelist only. It does not claim those counts cover every registered file in each Rucio dataset. `sample_chain_coverage.csv` summarizes the six generator chains requested by the workstream.

Physics topology is assigned from an explicit DSID map in `tools/build_input_manifest.py`. The selection region remains a separate field because `2LOSZ_L` and `2LOSZ_X` also contain ttbar background samples.

## Chain coverage and gate

- ttbar Powheg+Pythia8: the supplied list has 1,634 files from DSIDs 361106/361107 in `CNF_1LS_X`.
- ttbar Powheg+Herwig7: no H7 dataset is in this dataset list or supplied PFN list. A separate `/data/leet/ntuples/mc23ade_ttbar_singlelepton/` list contains H7 `TtNT_1L_1Lsys` references, but none of those files are local and the queried Rucio file DID is not registered. `/data/leet/ntuples/2024_ttbarSL_sim_cali/` has local H7 DSIDs 601414/601415, but those use `CNF_1LS_B_C` and both sampled files lack `jet_PartonTruthLabelID`; they are not substituted for the requested `CNF_1LS_X` sample.
- ttbar Sherpa: the target dataset list has a `700662` `CNF_1LS_X` dataset, but it has no matching PFN in the supplied list. A direct Rucio `list-files` query for that exact DID returned 88 registered files; the parent-DID map confirms the only 700662 PFN in the supplied list belongs to `CNF_2LOSZ_X`, not `CNF_1LS_X`. A direct open of the first `CNF_1LS_X` Rucio file found no `jet_PartonTruthLabelID` branch either.
- Zll Sherpa: old `e8351` DSIDs 700320–700325 and newer `e8514` DSIDs 700786–700791 both appear in the dataset list. The supplied PFN list covers only a subset, so the two production groups remain explicit in the manifest.
- Zll Powheg+Pythia8: DSIDs 601189/601190 have files in `CNF_2LOSZ_L`; a separate `CNF_2LOSZ_X` subset is retained as a distinct selection.
- Zll MadGraph+Pythia8: the dataset list includes older `e8382` DSIDs 506193–506198 and 512198–512200 plus newer `e8575` DSIDs 558480–558509. The supplied PFN list covers only part of these datasets.

The mandatory six-chain smoke cannot start: the H7 chain is absent from the supplied inputs, ttbar Sherpa is absent from the supplied PFN list, and the representative ttbar Powheg+Pythia file inspected so far has no `jet_PartonTruthLabelID`. Do not launch full FastFrames production, full sumweights, or physics interpretation until the source set and branch contract are corrected and the six-chain smoke passes.

No sumweights or production run was started. A FastFrames config change cannot recreate a branch missing from the input `reco` trees. The required upstream input must carry the parton label, or be regenerated from a source that does, before the existing frames can preserve it.

## Representative truth-branch evidence

`audit/truth_label_qa.csv` is schema-only evidence from individual representative files. It records the region and production tags separately. It does not contain a full observed-ID distribution, event/object weighted closure, `SumW`/`SumW2` closure, or complete branch-availability fractions. The inspected Zll Sherpa and MadGraph files have `jet_PartonTruthLabelID` as `vector<int>` aligned with the jet vectors in the sampled event. The Zll Powheg+Pythia `2LOSZ_L` representative has that branch; the `2LOSZ_X` representative does not. Two sampled ttbar Powheg+Pythia `1LS_X` files and the available ttbar Sherpa `1LS_X` Rucio candidate do not have it. No H7 representative is available from the supplied `1LS_X` input. The two local H7 `1LS_B_C` representatives also lack the branch.

The `PartonTruthLabelID` physics categories and closure checks in the task remain unvalidated. The report's label values are from entry 0 only; no ID was reclassified and no truth-SF result was produced from these schema probes.

## Extended-label comparison and standard parton-label semantics

`audit/extended_parton_comparison.csv` records a paired comparison of `jet_PartonTruthLabelID` and `jet_TruthFlavourExtended` for the first 100 entries of one `2LOSZ_L` representative from each Zll generator. The jet vectors were aligned in all 100 entries. Of 138 paired jets in the Powheg+Pythia8 sample, only 9 labels matched exactly; none of 250 Sherpa or 155 MadGraph paired jets matched. In particular, labels 1, 2, 3 and 21 generally pair with extended label 0. Therefore `jet_TruthFlavourExtended` is not a usable substitute for the parton branch in these files. This is representative schema evidence only, not a full-sample q/g measurement.

The standard ATLAS `PartonTruthLabelID` decoration is the absolute PDG ID of the highest-energy ghost-associated parton, with top quarks skipped. Its implementation initializes the value to `-1` and leaves it there when no eligible associated parton is found ([ATLAS `JetPartonTruthLabel` implementation](https://atlas-sw-doxygen.web.cern.ch/atlas-sw-doxygen/atlas_main--Doxygen/docs/html/d2/db5/classAnalysis_1_1JetPartonTruthLabel.html); the PHYSLITE variable documentation also describes it as the highest-energy ghost-associated parton's PDG ID). The ATLAS `TruthQGDecorationTool` creates a separate combined label from `HadronConeExclTruthLabelID` and `PartonTruthLabelID`; it is not the same variable ([official implementation](https://atlas-sw-doxygen.web.cern.ch/atlas-sw-doxygen/atlas_main--Doxygen/docs/html/d9/d22/classDerivationFramework_1_1TruthQGDecorationTool.html)). These official sources describe standard ATLAS decorations but do not establish which producer configuration made the present custom ntuples. Treat `-1` as a no-associated-parton sentinel only if that producer provenance is confirmed; do not classify it as UDS, gluon, or other.

Additional local and catalog candidates were checked while searching for the missing ttbar source. A representative DSID 700810 `CNF_1LS_X` file from `/data/leet/ntuples/ttbar_sherpa_sim_cali_run2/` also lacks `jet_PartonTruthLabelID`. Rucio has another 700661 `CNF_1LS_X` Sherpa dataset with 118 file DIDs; its first file opened through a LAN replica and also lacks the direct parton branch. A local DSID 601229 Powheg+Pythia8 file from `/data/leet/ntuples/mc23ade_ttbar_singlelepton/` is a `TtNT_1L_1Lsys` production and has `event_jet_truth_candidates` and `event_jet_truth_idx` event-level integer vectors, but no per-jet `jet_PartonTruthLabelID`; it is not a substitute for the requested calibration selection. The locally available H7 files remain in `CNF_1LS_B_C`, not `1LS_X`, and the two inspected representatives lack the parton branch. The active Rucio query returned no DSID 601414/601415 `PhH7EG` dataset matching `CNF_1LS_X`.

The six-chain smoke gate is still closed. The target ttbar Powheg+Pythia8 and available ttbar Sherpa `1LS_X` trees have no direct parton branch, the target `1LS_X` H7 files are unavailable, and the target ttbar Sherpa PFNs are absent from the supplied filelist. No sumweights or FastFrames production was run.

## Rebuild the audit

From `/home/leet/FF`:

```bash
python3 sim_cali_test/Fit/2026-10-16-new-ntuples-topology/tools/build_input_manifest.py
```

The supplied filelist has 1,634 ttbar Powheg+Pythia8 files in `1LS_X`, 99 Zll Sherpa files in `2LOSZ_L`, 152 Zll Powheg+Pythia8 files in `2LOSZ_L`, and 212 Zll MadGraph+Pythia8 files in `2LOSZ_L`. These are filelist counts, not proof of complete dataset coverage; the chain report flags missing dataset rows.

The manifest is written to `/data/leet/ntuples/sim_cali_ttbarSL_Zjets/sample_manifest.csv` and mirrored under `/data/leet/FF/campaign_outputs/sim_cali_truthid_16_10/audit/`. The chain coverage and representative truth-label reports are written to the audit directory. The raw 88-file Rucio response for ttbar Sherpa is retained as `rucio_ttbar_sherpa_1LS_did_files.csv`.
