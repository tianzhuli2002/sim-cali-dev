# Rucio candidate probes

These read-only Rucio queries were made with the user's active Rucio account and valid grid proxy.

## ttbar Sherpa `1LS_X`

Dataset DID:

```text
user.leet:user.leet.700662.Sh.DAOD_PHYS.e8461_s3681_r13144_r13146_p7266.CNF_1LS_X_a1b14d0_output
```

`rucio list-files --csv` returned 88 file DIDs, saved at:

```text
/data/leet/FF/campaign_outputs/sim_cali_truthid_16_10/audit/rucio_ttbar_sherpa_1LS_did_files.csv
```

The first file DID, `user.leet:user.leet.52996897._000001.output.root`, had an available root replica and opened remotely. Its `reco` tree has 28,438 entries. It contains `jet_pt_NOSYS` (`vector<float>`) and `jet_TruthFlavour` (`vector<int>`), but no `jet_PartonTruthLabelID` branch. Entry 0 has seven pT and truth-flavour elements, so those two vectors align for that entry.

The supplied one-column PFN filelist contains no file from this `1LS_X` dataset. It contains one 700662 file from the distinct `2LOSZ_X` selection instead.

## Alternate H7 sources

`/data/leet/ntuples/mc23ade_ttbar_singlelepton/filelist.txt` names 1,172 files for DSID 601415 and 1,391 for DSID 601414 under a separate `TtNT_1L_1Lsys` production. None of those referenced files were present locally in that directory. A `list-file-replicas` query for the referenced file `user.leet:user.leet.49552039._000252.output.root` returned “Data identifier not found.” This list was not used as a substitute for the requested calibration input.

`/data/leet/ntuples/2024_ttbarSL_sim_cali/filelist.txt` has 401 local files for DSID 601415 and 487 for DSID 601414 under `CNF_1LS_B_C`. The first listed file for each DSID opened locally. Both have `reco` trees and aligned `jet_pt_NOSYS` / `jet_TruthFlavour` vectors in entry 0, but neither has `jet_PartonTruthLabelID`. The source selection differs from the target `CNF_1LS_X` region, so these files are evidence about the alternate production only.

## Additional Rucio catalog candidates

Read-only `rucio list-dids` pattern queries returned no dataset DIDs for DSIDs 601414/601415 with `PhH7EG` and `CNF_1LS_X`.

The catalog does contain a separate ttbar Sherpa DSID 700661 `CNF_1LS_X` output DID:

```text
user.leet:user.leet.700661.Sh.DAOD_PHYS.e8461_s3681_r13144_r13146_p7266.CNF_1LS_X_a1b14d0_output
```

`rucio list-files --csv` returned 118 file DIDs, saved as `/data/leet/FF/campaign_outputs/sim_cali_truthid_16_10/audit/rucio_ttbar_sherpa_1LS_X_700661_did_files.csv`. Its first file (`user.leet:user.leet.52996896._000001.output.root`) was opened through a LAN replica. It has 28,564 `reco` entries, no `jet_PartonTruthLabelID`, and aligned `jet_pt_NOSYS` / `jet_TruthFlavour` vectors in entry 0. This is an additional catalog candidate, not part of the supplied dataset list or PFN filelist, and it does not fix the missing ttbar parton label.
