# Calibration selections and probe definitions

This contract uses the active selections in `FastFramesConfig/` and the
definitions in `Root/TtbarSingleLeptonCalibrationFrame.cc`,
`Root/ZllCalibrationFrame.cc`, `Root/Variables.cc`, and
`Root/SelectionCuts.cc` as inspected on 2026-10-19. It describes the
calibration-probe populations, not arbitrary jets from accepted events.

## `tt_e_blep`

The current electron calibration parent is `ElectronCalibrationParent` in
`FastFramesConfig/TtbarSingleLeptonCalibration.yml`:

```text
Electron_pass_basic_NOSYS
&& Electron_pass_transverseMass_NOSYS
&& Common_pass_met_NOSYS
&& Electron_pass_pt_NOSYS
&& Common_pass_hyper_NOSYS
&& Electron_pass_bhadtag_HyPER_NOSYS
```

The maintained basic selection requires the electron-channel ntuple flag,
exactly one tight electron, 4 or 5 good jets, a configured single-electron
trigger, and trigger matching. The remaining cuts require leading electron
`pT > 30 GeV`, `mT > 40 GeV`, `MET > 30 GeV`, positive HyPER classification
score, and the selected HyPER `bHad` jet passing GN2v01 FixedCutBEff 65%.
The selected calibration probe is the single jet at
`bLep_indexHyPER_NOSYS`, the first index in the maintained HyPER leptonic-top
jet assignment. It is not all tagged jets and not all truth-b jets.
If HyPER assigns no leptonic-top b jet, `bLep_indexHyPER_NOSYS = -1` and
`jet_bLep_HyPER_PCBT_rank_NOSYS = -1`; the maintained templates then see a
rank outside all six PCBT intervals. Such an event has no bLep probe (59 of
~32 million Run-3 electron events, none in Run 2) and is counted in
`SOURCE_QA.csv` as `events_without_selected_probe`. Index -1 with any other
rank, or any out-of-range index, is a hard failure. The
active b-enhanced region is this current electron parent; historical WAnti90
or other variations are not substituted.

## `tt_mu_wprobe`

The current muon calibration selection is the explicit definition of
`pass_ttbar_calibration_NOSYS` in the custom frame:

```text
Muon_pass_basic_NOSYS
&& Muon_pass_transverseMass_NOSYS
&& Common_pass_met_NOSYS
&& Muon_pass_pt_NOSYS
&& Common_pass_hyper_NOSYS
&& Muon_pass_bleptag85_HyPER_NOSYS
&& Muon_pass_bhadtag77_HyPER_NOSYS
&& Common_isMC_NOSYS
```

The basic selection requires the muon-channel ntuple flag, exactly one tight
muon, 4 or 5 good jets, a configured single-muon trigger, and trigger
matching. It also requires leading muon `pT > 30 GeV`, `mT > 40 GeV`,
`MET > 30 GeV`, positive HyPER classification score, the HyPER bLep jet
passing GN2v01 FixedCutBEff 85%, and the HyPER bHad jet passing 77%.
Selected probes are exactly the valid jet indices in
`W1_indexHyPER_NOSYS` and `W2_indexHyPER_NOSYS`, represented by
`jet_is_selected_W_probe_NOSYS`. An accepted event can contribute two
distinct probes; its statistical contributions remain grouped by event.

## `tt_combined`

This is the pooled probe sample
`tt_e_blep union tt_mu_wprobe`. Electron and muon region numerator and
denominator yields are added before computing efficiencies and transfer SFs.
The two region SFs are never averaged. Cluster moments are summed by event;
electron and muon event selections are disjoint by channel.

## `zll_leading`

The probe is `jet_Zll_probe_index_NOSYS`, the maintained leading jet passing
the baseline/JVT probe acceptance (`pT >= 20 GeV`, `|eta| < 2.5`). The
selection `Zll_pass_calibration_NOSYS` requires an accepted same-flavour
`ee` or `mumu` pair, `81 < m_ll < 101 GeV`, a valid probe, and `pT(Z) >
50 GeV`. The selected leading probe is the only jet contributed per accepted
event.

## Truth, rank, and weights

Each probe's `jet_TruthFlavour`, `jet_PartonTruthLabelID`, pT, eta, and
GN2v01 PCBT rank are read at that same selected jet index. Truth flavour 0,
4, and 5 are reported as light, c, and b. Other raw flavours, including
Run-2 tau value 15, stay in raw QA and are not folded into the requested
three flavours. The origin partition and `other-or-unclassified` rules are
specified in [`TRUTH_ORIGIN_CONTRACT.md`](TRUTH_ORIGIN_CONTRACT.md).

The six exclusive ranks are preserved as ranks 1–6 with common intervals
`100–90`, `90–85`, `85–77`, `77–70`, `70–65`, and `65–0`. The common pT
bins are `20–40`, `40–60`, `60–140`, and `140–400 GeV`, and the common
absolute-eta bins are `0–0.6`, `0.6–1.2`, `1.2–1.8`, and `1.8–2.5`.
The existing parent grid also contains `400–10000 GeV`; it is retained only in
`HIGH_PT_QA.csv` for yield/rank-partition checks and does not enter the
canonical SF, composition, closure, or comparison tables.

The ttbar probe weight is the maintained nominal product:

```text
weight_mc_NOSYS * ttbar_triggerEffSF_NOSYS * weight_jvt_effSF_NOSYS
* weight_pileup_NOSYS * weight_leptonSF_tight_NOSYS
```

with sample cross section, filter efficiency, sum of weights, and campaign
luminosity normalization from the validated campaign metadata. Zll uses the
maintained product:

```text
weight_mc_NOSYS * weight_pileup_NOSYS * weight_jvt_effSF_NOSYS
* weight_leptonSF_tight_NOSYS * globalTriggerEffSF_NOSYS
```

For multi-probe muon events the variance calculation uses event-cluster
moments. For one-probe electron and Zll events, subset numerator covariance
is valid after the one-probe-per-event property is checked in output QA.
