# Zll source and selection contract

## Source identity

The active sources are all `CNF_2LOSZ_L_6759322_output` reprocessings. The
task-level DIDs are kept under `inputs/`; the Rucio container DIDs are derived
by removing only the two trailing task-ID fields. The catalog builder requires
the exact production tags and DSID×campaign coverage shown in the campaign
README. It records every file DID, GUID, checksum, catalog event count, replica
PFN, and chosen PFN under `/data/leet/FF/campaign_outputs/topology_qg_17_10/`.

The Sherpa source is DSIDs 700786–700791: the Zee and Zmumu B-filter,
C-filter/B-veto, and C-veto/B-veto samples. DSIDs 700792–700797 are Ztautau or
Zνν and are not part of the dilepton selection. The MadGraph source is DSIDs
558480–558509: five HT slices for each of the Zee and Zmumu channels, each with
C-veto/B-veto, C-filter/B-veto, or B-filter generation. The exact cross section,
filter efficiency, k-factor, generator string, and e-tag are taken from the
2026-10-16 PMG mc23 database and filtered to the source e-tag before
FastFrames reads it.

Powheg is reused from
`Fit/2026-10-16-corrected-sherpa-closure/inputs/powheg_2loszl/`. Its source
catalog and six DSID×campaign `NOSYS` sumweights are copied into the external
campaign input directory without rescanning Rucio.

## Selected probe and event weights

The probe is the leading jet passing the maintained Zll baseline-JVT probe
acceptance. `Zll_pass_calibration_NOSYS` requires an explicit loose same-flavour
lepton pair, `81 < m_ll < 101 GeV`, a valid selected probe with pT at least
20 GeV, and `pT(Z) > 50 GeV`. The probe index is the maintained
`jet_Zll_probe_index_NOSYS`. The input sample's `selection_suffix` is the same
condition as a source-level prefilter; the parent still uses
`Zll_pass_calibration_NOSYS`.

The weighted parent uses the existing nominal MC weight:

```text
weight_mc_NOSYS * weight_pileup_NOSYS * weight_jvt_effSF_NOSYS
* weight_leptonSF_tight_NOSYS * globalTriggerEffSF_NOSYS
```

The weighted parent stores FastFrames `Sumw` and `Sumw2`. A matching parent
uses event weight `1` with luminosity normalization disabled. Its per-cell
content is the exact selected-probe entry count; its Sumw2 must equal that
count. The companion is required because ROOT `THnSparse` does not retain raw
fill counts per cell in the weighted output. The Zll fit binning and fit-region
definitions are not changed by this campaign.

## Truth and rank categories

`jet_Zll_probe_truth_flavour_raw_NOSYS` is extracted from the full raw
`jet_TruthFlavour` vector. Inclusive truth-light is exactly raw code 0; the
fit-facing remapping to light/charm/bottom is not used. The direct
`jet_PartonTruthLabelID` value is extracted from the same probe index after
checking that the parton and truth-flavour vector lengths agree on selected
events. The complete observed raw-ID and raw-flavour distributions are saved
before assigning categories.

The official ATLAS `Analysis::JetPartonTruthLabel` implementation selects the
highest-energy ghost-associated parton after skipping top quarks, writes its
absolute PDG ID, and initializes the label to -1 when no eligible parton is
found ([ATLAS implementation](https://atlas-sw-doxygen.web.cern.ch/atlas-sw-doxygen/atlas_main--Doxygen/docs/html/d2/db5/classAnalysis_1_1JetPartonTruthLabel.html)).
Under that producer contract, `abs(ID) in {1,2,3}` is UDS, `ID == 21` is gluon,
`-1` is unavailable, and every other defined ID is `other`. That implementation
cannot produce ID 0. The producer/configuration for these custom `user.leet`
ntuples is not embedded in the ROOT files or the FastFrames consumer code. The
aggregator therefore preserves every raw ID and exposes the standard-ATLAS
classification as a conditional candidate split. ID 0 remains a separate raw
category. Treat the UDS/gluon/other/unavailable tables as provisional until the
upstream producer configuration is found and tied to this exact source chain.
`jet_TruthFlavourExtended` is not used as a substitute.

The parent retains GN2v01's raw six-bin quantile (1–6), probability status,
and invalid rank sentinel. For efficiencies, the denominator is the
selected-probe subset with a valid rank 1–6. The full selected-probe parent is
kept separately, so invalid-rank and unavailable-label fractions remain
measurable. The six rank efficiencies must sum to one for every supported
generator×origin×pT×eta cell.

The efficiency statistical uncertainty uses the exact subset covariance
`Cov(numerator, denominator) = SumW2(numerator)`. This is valid for Zll because
the selected probe is one jet per selected event. A ttbar adapter may use the
same calculation only when its common parent contains at most one selected
probe per event; multi-probe event definitions require event-cluster moments
before ratio uncertainties can be interpreted.
