# Physics and histogram conventions

The fit combines the single-lepton ttbar b-enhanced and W-probe populations with the Z+jets population. The SFs are
shared; the NFs and conditional responses belong to one population. Changes to the infrastructure must not alter the
event selections, the sample composition or the fit policies without a separate physics review.

## Populations and FastFrames regions

The populations are defined by named selections of the custom frames:

| Population | Selection (custom frame) | Content |
|---|---|---|
| `blep` | `Blep_pass_baseline` (TtbarSingleLeptonCalibrationFrame) | one tight electron, 4-5 jets, trigger and match, mT(W) > 40 GeV, MET > 30 GeV, electron pT > 30 GeV, valid HyPER reconstruction, HyPER hadronic-top b jet at the 65% WP |
| validation only | `Blep_muon_pass_baseline` (TtbarSingleLeptonCalibrationFrame) | the `blep` selection with one tight muon; regions `MuonBottomParent` (data and MC) and `MuonBottomTruthParent` (MC): probe pT, PCBT, W-veto rank, flavour. In no fit: more than half of its events are also in `wprobe`, with other probe jets |
| `wprobe` | `Wprobe_pass_baseline` (TtbarSingleLeptonCalibrationFrame) | the same with one tight muon, the HyPER leptonic-top b jet at the 85% WP and the hadronic-top b jet at the 77% WP |
| `zll` | `Zll_pass_calibration` (ZllCalibrationFrame) | same-flavour lepton pair, 81 < m_ll < 101 GeV, Z pT > 50 GeV, leading probe jet with pT ≥ 20 GeV |
| `dilepton` (optional) | `Dilepton_pass_probe{1,2}` (TtbarDileptonCalibrationFrame) | exactly two opposite-charge tight leptons (pT ≥ 25 GeV, leading > 27 GeV), m_ll > 15 GeV, same flavour also \|m_ll − 91.2\| > 15 GeV and MET > 40 GeV, electron or muon trigger, exactly two good jets; probe 1 (2) = leading (second) jet when the other passes the 77% WP |
| `wc` (optional) | `Wc_pass_reco` (WcSoftMuonCalibrationFrame) | exactly one tight lepton (`pass_mujets` or `pass_ejets`), trigger match, lepton pT > 27 GeV; probe = the jet of the leading tight soft muon with pT > 6 GeV within dR < 0.4; pT(soft muon)/pT(probe) < 0.6; muon channel also m(lepton, soft muon) outside 3.1 ± 0.3, 9.8 ± 1.0 and 91 ± 12 GeV; data also not in the Z veto list |

The W+c parents `WcParent` (data and MC) and `WcTruthParent` (MC) keep mT (edges 0, 30, 60, 80, 1000 GeV), MET, the jet
multiplicity (4 = 4 or more) and the highest PCBT rank among the jets other than the probe as axes. The rank is 1-6 as
for the probe (rank 3 or more passes the 85% point, 5 or more the 70% point); 0 means that no other jet has a defined
rank. Postprocess applies `projections.wc.selection` and splits in the charge of lepton and soft muon (OS, SS), the
lepton channel (el, mu) and two regions, none of which cuts on the probe's own tag:

| Region | Selection |
|---|---|
| SR | mT > 60 GeV, at most 3 jets (every pT bin), no other jet of rank >= 3 |
| CR | mT > 60 GeV, at most 3 jets, at least one other jet of rank >= 5 |

`WcTruthParent` has the truth category of the probe as an axis: 0 light (with tau), 1 single charm, 2 bottom, 3 double
charm (charm label with extended label 44), 4 light label with a prompt selected soft muon (IFF class 4). The soft-muon
origin axis is 1 for a soft muon with a charm-hadron ancestor (J/psi included) and no bottom ancestor, 2 with a bottom
ancestor, 0 otherwise. Probe pT above 400 GeV is excluded. The SV-mass projection adds the overflow (above 10 GeV) to
its last bin. The MC weight includes the tight soft-muon reconstruction x TTVA scale factor.

**Orthogonality to the Z population.** Data events of the Z calibration selection are rejected by (runNumber,
eventNumber): custom option `wc_z_veto_file` of `WcSoftMuonCalibration.yml` (ROOT file, tree `events`, branches
`runNumber/i`, `eventNumber/l`). Data without the option, a missing file or an empty list are errors. Simulation uses no
list; the Z+jets sample carries the measured survival as a weight, 0.952 (electron channel) and 0.890 (muon channel),
measured in mc23d Z->ee and Z->mumu (4.8, 4.7% and 12.5, 9.8% of the W+c candidates of 700786/787 and 700789/790 pass the
full Z selection).

**Reference generator.** make-inputs writes `Wc_W_jets_Sherpa_toPythia8` and `Wc_W_jets_Sherpa_toHerwig7` from the Sherpa
W+jets projections: for each flavour f (cc uses c, p is not changed), probe pT bin and tagged interval k, the template of one
sign, lepton and region is multiplied by K(f, pT, k) = eff(target) / eff(Sherpa), and its 100-90 template by
(1 - sum_k eff_k K_k) / eff_100-90, with the efficiencies of that template, so that its yield is unchanged. Errors scale
with the factor; the statistical error of K is not propagated. A factor <= 0, or an empty 100-90 template beside filled
tagged ones, is an error. The K values and their sources are in `Postprocess/configs/postprocess.yml`
(`projections.wc.generator_factors`).

`Wc_W_jets_PowhegPythia` (Powheg+Pythia8 AZNLO, 601183, 601184, 601186, 601187) is an independent check of these factors:
its efficiencies are those of Pythia 8 directly, without a factor. It is not a source of the fit; its W+charm rate comes
from the shower and is not used.

In the fit ([regions.wc], optional; per probe-pT bin, default 140-400 GeV) the regions are sign x lepton x (SR, CR) x
PCBT interval, one bin each. `control_region` (default true), `leptons = electron, muon` and `signs = OS, SS` select
them. Every sign, lepton, region and component (c, cc, b, l, p) is a population with its own AntiSF:

| Factor | Attached to | Policy key (default) |
|---|---|---|
| `Norm_Wc_c_<sign>_<lep>` | c in SR | charm (float) |
| `Norm_Wc_b_<sign>_<lep>` | b in SR and CR | bottom (float) |
| `R_Wc_b_<lep>` | b in CR | bottom_control_ratio (gaussian: 5%) |
| `Norm_Wc_l_<lep>` | l in SR | light (float) |
| `A_Wc_l` (both leptons), with the compensating SS expression per lepton | l in SR | light_asymmetry (gaussian: 3.2%) |
| `Norm_Wc_cc_<lep>` | cc in SR | double_charm (gaussian: 30%) |
| `Norm_Wc_p_mu` | p in SR, muon channel (electron p fixed) | prompt_muon (gaussian: 20%) |
| `Norm_Wc_c_CR_<lep>` (c, cc), `Norm_Wc_l_CR_<lep>` (l, p) | CR | charm_control, light_control (gaussian: 20%) |
| `T_Wc_c` | c, cc tagged | transfer_c (gaussian: 5%) |
| `T_Wc_c_<k>`, k = 90, 85, 77, 70, 65 (replaces `T_Wc_c`) | c, cc tagged, per interval | transfer_c_widths |
| `TC_Wc_c` (on top of `T_Wc_c[_<k>]`) | c, cc tagged | transfer_c_common (absent) |
| `T_Wc_b_<k>`, k = 90, 85, 77, 70 (none for 65-0) | b tagged, per interval | transfer_b (gaussian: 4%) |
| `T_Wc_b_<k>`, k = 90, 85, 77, 70, 65 | b tagged, per interval | transfer_b_widths (replaces transfer_b) |
| `T_Wc_l` | l, p tagged | transfer_l (gaussian: 10%) |

`transfer_c_widths` gives, per W+c pT bin, either five relative widths (one factor per tagged interval 90-85 ... 65-0)
or one (common to the five). The factors are independent between intervals and pT bins and common to sign, lepton and
region; nominal 1 with a Gaussian constraint. The widths come from the difference between generators of
SF_true(soft-muon charm jets) / SF_true(all charm jets), with a floor of 3 %.

`transfer_b_widths` gives five relative widths per W+c pT bin, one factor per tagged interval of bottom, the 65-0 one
included. The widths come from the difference between Herwig and Sherpa, each against Pythia, of SF_true(soft-muon b
jets in ttbar) / SF_true(all b jets): the RMS of the two deviations beyond their simulation errors, plus 2 % (0.5 % in
65-0) in quadrature, with a minimum of 3 % (0.5 % in 65-0). `transfer_c_common = gaussian:<percent>%`
(only with five charm widths in every pT bin) adds one factor `TC_Wc_c` per pT bin on all tagged c and cc templates,
coherent between the intervals.

All transfer factors enter the AntiSF of their population (unitarity), and W+c does not enter the pooled efficiencies
(its jets all contain a muon). The primary W+jets source of the nominal fit is `Wc_W_jets_Sherpa_toPythia8`. Each
physical process (ttbar, W+jets, single top, Z+jets, diboson) may be given by one source only on each side.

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
| `wprobe` | `MuonCalibrationMassParent` / `MuonCalibrationMassTruthParent` | optional fit inputs of `[regions.wprobe.mass_split]`: SV mass, W1/W2 pT and rank, dijet mass of the pair, raw D_b of W1 and W2 (one edge, at 6); truth: flavour pair and correct-pair flag (`W_HyPER_pair_correct`) |
| `wprobe` | `MuonCalibrationTauTruthParent` | `[response.tau]` inputs (Postprocess `tau_split`): the axes of the mass truth parent and the taus among the two W jets (none, W1, W2, both) |
| `blep` | `ElectronCalibrationTauTruthParent` | `[response.tau]` inputs: the axes of the bLep truth parents and a tau flag of the probe |
| `wprobe` | `MuonCalibrationRawGN2Parent` / `MuonCalibrationRawGN2TruthParent` | raw-D_b children of the W pairs, conditional plots |
| `wprobe` | `MuonCalibrationControlDiagnostics` | Data/MC selection controls |
| `wprobe` | `Muon_basic_final_HyPER_WOriginDiagnostics` | W-probe origin study |
| `dilepton` | `DileptonProbe{1,2}Parent` / `DileptonProbe{1,2}TruthParent` | fit inputs (SV mass, pT, PCBT, m_lb) |
| `zll` | `ZllCalibrationTagger{Reco,Truth}` | direct-tag and GN2Flip fit inputs |
| `zll` | `ZllCalibrationGN2NominalPt{Reco,Truth}` | GN2v01 fit inputs of every source (also those without GN2Flip information) |
| `zll` | `ZllCalibrationGN2NominalPtJoint{Reco,Truth}` | raw D_b x CvsLight children of 65-0, conditional plots |
| `zll` | `ZllCalibrationGN2NominalPtBalanced{Reco,Truth}`, `ZllCalibrationGN2NominalPtJointBalanced{Reco,Truth}` | the GN2v01 fit parents with selection `Zll_pass_balanced`: no Z pT requirement, 0.7 < pT(probe)/pT(ll) < 1.5 and abs(dphi(ll, probe)) > 2.8; used only for the pT bins of Postprocess `balanced_pt_bins` (off by default) |
| `zll` | `Zll_basic_final_GN2Diagnostics{Reco,Truth}` | GN2 score study |
| `zll` | `ZllCalibrationControlDiagnostics` | Data/MC selection controls |
| `zll` | `ZllBalanceParent` / `ZllBalanceTruthParent` | Z pT and jet-Z balance as axes, selection `Zll_pass_inclusive` (no Z pT requirement); not fit inputs |

The dilepton probes of one event enter the summed histograms as independent entries. Their m_lb is the smaller
of the two m(lepton, jet). The ntuple selection (not the frame) already requires MET ≥ 10 GeV in all channels and a
lepton with pT ≥ 28 GeV in the same-flavour channels.

In the fit ([regions.wc], optional; default 140-400 GeV, one bin per region) the W+c population shares the SFs of the other
populations; its rates and transfer factors are listed in the table above. The Sherpa W+jets templates carry the reference
efficiencies of Pythia 8 (`Wc_W_jets_Sherpa_toPythia8`), so that all SFs refer to one generator. The light charge asymmetry
`A_Wc_l` scales the light OS templates and the light SS templates by `1 - (A_Wc_l - 1) N_OS / N_SS`, which keeps the light
yield. Its 3.2% covers 65% of the W+light asymmetry, 20% of the prompt muons in jets and a fake-lepton background of 2% of the
events with asymmetry 0.3; the last two are assumptions until they are measured in data. The 100-90 factors use the
efficiencies of their own sign, lepton, region and component; W+c does not enter the pooled efficiencies (its jets all contain
a muon).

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

**Correct and wrong W pairs (optional, `[regions.wprobe.mass_split]` + `[response.wpair_purity]`).** The 100-90 x 100-90
W regions are split in the dijet mass of the two selected jets; the SV-mass bins of each category are those of the
parent. A pair is `correct` if its two jets are the jets matched (`event_jet_truth_idx`) to the two daughters of one W,
`wrong` otherwise (unknown matching, dilepton events and all backgrounds included). `K_W_<lo>_<hi>` (one per W1 pT bin,
free) multiplies the correct ll, lc and cl templates of the cells with that W1 bin; the wrong ll, lc and cl templates of
each cell are multiplied by `((Nc + Nw) - K Nc) / Nw`, with the nominal yields summed over all regions of the cell, so
the cell total of ll + lc + cl does not change. The backgrounds are part of the wrong templates: Nw includes them, and
the factor multiplies them too. The wrong templates of a cell turn negative above `K = 1 + Nw / Nc`. The mass categories identify K, which is why both settings are required.
SFs, AntiSFs, efficiencies and truth references are unchanged (they use the sum of correct and wrong).

**Hadronic taus (optional, `[response.tau]`).** The truth flavour "light" means neither b nor c and therefore contains
jets labelled as hadronic taus (label 15). The ttbar templates with a light leg (W pairs ll, lc, cl, lb, bl and their
correct / wrong parts; b-enhanced light) are divided into the real-light part and the tau parts (W pairs: jet 1, jet 2,
both; b-enhanced: the probe). A tau leg gets no SF and no AntiSF: its factor is 1. NFs, `K_W`, tilts and backgrounds stay
on every part, and the light efficiencies inside the AntiSFs of the W probes and of bLep are those of the real light jets.
Region yields at nominal are unchanged.

**Transfer factors of ttbar (optional).** `[response.ttbar_light]` multiplies the loose (90-85, 85-77, 77-70) light SFs of
the listed ttbar regions by `T_tt_l_<pt>`, and `[response.wprobe_bottom]` the loose bottom SFs of the W pairs by
`T_W_b_<pt>`, each one per pT bin with a Gaussian constraint around 1 and also inside the AntiSFs of the same regions, so
yields are conserved. With `ttbar_light` the Z regions keep the plain light SF, which is therefore defined by Z+jets; it
needs `[response.tau]`.

## Working points and references

With `[response.tau]` the light truth of the ttbar regions is the efficiency ratio of real light jets; with
`[response.ttbar_light]` the light truth reference is that of the Z probes alone.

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
