# Physics and histogram conventions

The fit combines the single-lepton ttbar b-enhanced and W-probe populations with the Z+jets population. The SFs are
shared; the NFs and conditional responses belong to one population. Changes to the infrastructure must not alter the
event selections, the sample composition or the fit policies without a separate physics review.

## Populations and FastFrames regions

The populations are defined by named selections of the custom frames:

| Population | Selection (custom frame) | Content |
|---|---|---|
| `blep` | `Blep_pass_baseline` (TtbarSingleLeptonCalibrationFrame) | one tight electron, 4-5 jets, trigger and match, mT(W) > 40 GeV, MET > 30 GeV, electron pT > 30 GeV, valid HyPER reconstruction, HyPER hadronic-top b jet at the 65% WP |
| `wprobe` | `Wprobe_pass_baseline` (TtbarSingleLeptonCalibrationFrame) | the same with one tight muon, the HyPER leptonic-top b jet at the 85% WP and the hadronic-top b jet at the 77% WP |
| `zll` | `Zll_pass_calibration` (ZllCalibrationFrame) | same-flavour lepton pair, 81 < m_ll < 101 GeV, Z pT > 50 GeV, leading probe jet with pT ≥ 20 GeV |
| `dilepton` (optional) | `Dilepton_pass_probe{1,2}` (TtbarDileptonCalibrationFrame) | exactly two opposite-charge tight leptons (pT ≥ 25 GeV, leading > 27 GeV), m_ll > 15 GeV, same flavour also \|m_ll − 91.2\| > 15 GeV and MET > 40 GeV, electron or muon trigger, exactly two good jets; probe 1 (2) = leading (second) jet when the other passes the 77% WP |
| `wc` (optional) | `Wc_pass_reco` (WcSoftMuonCalibrationFrame) | exactly one tight lepton (`pass_mujets` or `pass_ejets`), trigger match, lepton pT > 27 GeV; probe = the jet of the leading tight soft muon with pT > 6 GeV within dR < 0.4; pT(soft muon)/pT(probe) < 0.6; muon channel also m(lepton, soft muon) outside 3.1 ± 0.3, 9.8 ± 1.0 and 91 ± 12 GeV |

The W+c parents `WcParent` (data and MC) and `WcTruthParent` (MC) keep mT, MET, the jet multiplicity (4 = 4 or more)
and the number of other jets passing the 85% point (1 = 1 or more) as axes. Postprocess applies `projections.wc.selection`
(mT > 60 GeV, at most 2 jets, 3 for probes from 140 GeV, no other tagged jet) and splits in the charge of lepton and soft
muon (OS, SS), summing the electron and muon channels. The MC weight includes the tight soft-muon reconstruction x TTVA scale
factor. `WcTruthParent` has the truth category of the probe as an axis (0 light with tau, 1 single charm, 2 bottom,
3 double charm = charm label with extended label 44). The soft-muon origin axis is 1 for a soft muon with a charm-hadron ancestor (J/psi included) and no bottom
ancestor, 2 with a bottom ancestor, 0 otherwise. Probe pT above 400 GeV is excluded. The SV-mass projection adds the
overflow (above 10 GeV) to its last bin.

The W-probe fit parents exist for both lepton channels: `MuonCalibration{,RawGN2}{,Truth}Parent` (`wprobe`) and the
identical `ElectronWprobe{,RawGN2}{,Truth}Parent` (`Wprobe_electron_pass_baseline`: the same requirements with one tight
electron, without the events of the WAnti90 b-enhanced selection). `projections.ttbar.wprobe_leptons` of Postprocess
chooses which are projected (`Muon_basic_final_*`, `ElectronW_basic_final_*`); the reference is `[muon]`. The channels are
never added: data / prediction differ by about 7 %, and the all-untagged electron pairs left by the veto have the
hadronic-top b jet in 77-65 only. The fit gives the electron pairs their own regions and rates and no all-untagged
region ([regions.wprobe] leptons).

WAnti90 is not an event selection in FastFrames. The b-enhanced parents carry the fixed-WP rank of the more b-like
hadronic-W jet, `max_W_HyPER_GN2_WP_rank`: -1 for an invalid W assignment, 0 when both W jets fail WP90, and 1, 2, 3
when the more b-like jet passes WP90, WP85 or WP77 (and fails the next tighter WP). Postprocess selects rank 0, so the
baseline (`base`) and WAnti90 inputs are projections of the same histograms.

The FastFrames region names are the ROOT directories read by Postprocess and the diagnostics, and are kept stable so
that existing productions stay readable. Truth regions add the truth-flavour axes and are booked for MC only.

| Population | Region (Reco / Truth) | Used for |
|---|---|---|
| `blep` | `ElectronCalibrationParent` / `ElectronCalibrationTruthParent` | fit inputs (SV mass, m_lb, raw-D_b children, W-jet rank), conditional plots |
| `blep` | `ElectronCalibrationControlDiagnosticsReco` | Data/MC selection controls |
| `blep` | `Electron_basic_final_HyPER_B_WVetoDiagnostics`, `..._BGN2Probabilities{Reco,Truth}`, `..._BQualityDiagnostics{Reco,Truth}` | b-enhanced selection and probe studies |
| `wprobe` | `MuonCalibrationParent` / `MuonCalibrationTruthParent` | fit inputs (ordered W1/W2 pT, PCBT, encoded SV mass) |
| `wprobe` | `MuonCalibrationRawGN2Parent` / `MuonCalibrationRawGN2TruthParent` | raw-D_b children of the W pairs, conditional plots |
| `wprobe` | `MuonCalibrationControlDiagnostics` | Data/MC selection controls |
| `wprobe` | `Muon_basic_final_HyPER_WOriginDiagnostics` | W-probe origin study |
| `dilepton` | `DileptonProbe{1,2}Parent` / `DileptonProbe{1,2}TruthParent` | fit inputs (SV mass, pT, PCBT, m_lb) |
| `zll` | `ZllCalibrationTagger{Reco,Truth}` | direct-tag and GN2Flip fit inputs |
| `zll` | `ZllCalibrationGN2NominalPt{Reco,Truth}` | GN2v01 fit inputs of every source (also those without GN2Flip information) |
| `zll` | `ZllCalibrationGN2NominalPtJoint{Reco,Truth}` | raw D_b x CvsLight children of 65-0, conditional plots |
| `zll` | `Zll_basic_final_GN2Diagnostics{Reco,Truth}` | GN2 score study |
| `zll` | `ZllCalibrationControlDiagnostics` | Data/MC selection controls |
| `zll` | `ZllBalanceParent` / `ZllBalanceTruthParent` | Z pT and jet-Z balance as axes, selection `Zll_pass_inclusive` (no Z pT requirement); not fit inputs |

The dilepton probes of one event enter the summed histograms as independent entries. Their m_lb is the smaller
of the two m(lepton, jet). The ntuple selection (not the frame) already requires MET ≥ 10 GeV in all channels and a
lepton with pT ≥ 28 GeV in the same-flavour channels.

In the fit ([regions.wc], optional; default 140-400 GeV without SV-mass categories) the W+c charm SFs are the shared
`SFc` times `T_Wc`, whose nominal value and constraint centre are `transfer_centre` (the difference of the charm
efficiency to the simulation reference of `SFc`). Single charm and bottom are normalised separately for OS and SS;
double charm (charm label, extended label 44: two charm hadrons; default constraint 30%) and light (with tau) by one
rate each for both signs, double charm with the same `SFc x T_Wc`. The light charge asymmetry `A_Wc_l` (default
constraint 3.2%) scales the light OS templates, and the light SS templates are scaled by
`1 - (A_Wc_l - 1) N_OS / N_SS` (template yields of all PCBT intervals), so the light yield of OS + SS does not change.
The 3.2% covers 65% of the W+light asymmetry, 20% of the prompt muons in jets (Z to mumu) and a fake-lepton background
of 2% of the events with asymmetry 0.3; the last two are assumptions until they are measured in data.
The 100-90 factors use the efficiencies of their own sign and component, and W+c does not enter the pooled efficiencies
(its jets all contain a muon).

## pT intervals

Every production interval is half-open, `[low, high)`. Requested edges must coincide with ROOT axis edges, and pT
underflow and overflow are excluded: an output labelled with a finite interval such as `140to400` contains no
overflow. An explicitly configured open interval (`overflow: include_final`) is labelled `toinf`, means `[low, +inf)`
and includes every remaining bin and the ROOT overflow.

The parent pT axis is 20–500 GeV with 96 bins of 5 GeV. Older 20–300/56 and 20–400/76 parents are accepted when every
requested edge exists on that axis; a request beyond the axis is an error.

Secondary observables (m_lb, GN2 scores, SV mass) have their own flow treatment. The SV-mass underflow is the physical
no-SV category and is included; the SV-mass overflow is excluded.

## SFs and normalisation

The 90–85, 85–77, 77–70, 70–65 and 65–0 PCBT intervals and the 100–90 interval are mutually exclusive. The 100–90 SF
is derived, `AntiSF = (1 - sum_k eff_k SF_k) / eff_100-90`, with the efficiencies of each population; the efficiencies
must sum to one and the 100–90 efficiency must be positive.

`Norm_W_lcl/lb/bl_<ptW1>_<ptW2>` are common rates across the PCBT categories of one W-pair pT cell. The generated
configuration is checked for duplicate NormFactors, unresolved samples and `Norm_W` parameters attached to fewer than
two regions.

## Working points and references

The settings file fixes the tagger and the PCBT intervals; GN2v01 and GN2Flip fits are distinct. Truth references are
alternative / nominal MC efficiency ratios with the same pT intervals. A CDI reference with a different pT interval is
a positional correspondence, not a measurement in the fit bin (see the settings README).

Residuals are `SF_fit - SF_ref`, relative residuals `SF_fit / SF_ref - 1`. Pulls use the quadrature sum of the fit and
reference errors; a truth reference without an uncertainty uses the fit error alone, and the output records this.

## Generator-template mapping

Mapped templates take their parent yields, and so their tagging efficiencies, from one generator and their
conditional shapes from another: N(child) = Y(parent) x P(child | parent). The SFs are relative to the generator that
supplies the parent yields. The MC statistics of the conditional-template owner are not propagated.

See the [settings reference](../Fit/settings/README.md) for the SF, normalisation and response parameterisations.
