# Calibration settings

Each INI defines a complete fit: samples, regions, pT binning, SFs,
normalisation factors (NFs) and conditional responses.

To inspect a model before running it:

```bash
genconfig --settings path/to/settings.ini --explain
```

To make a variation, copy the closest settings file and edit it.
Settings files are independent and do not inherit from one another. Every maintained INI shows the optional
`postprocess_root` (commented out) and the `[plotting]` defaults.

## Models and scenarios

Files are `<data|mc-mc>/<topology>/<scenario>/<model>.ini`. The `_CDI` configurations are simpler reference models.

| Model | Floating SFs | Fixed SFs (data / mc-mc) | Light 65-0 |
|---|---|---|---|
| `ttbar_CDI`, `ttbar` | b, c | l = CDI / truth | as l |
| `zll_CDI`, `zll` | l | b, c = CDI / truth | tied to 70-65 |
| `zll_flip_CDI` (GN2Flip) | b, l | c = 1 | free |
| `combined_CDI` | b, c, l | none | fixed to 1 |
| `combined` | b, c, l | none | free |

- `combined` (developed): bLep in the electron channel with the WAnti90 selection (both hadronic-W jets fail the 90 %
  WP); SV mass in three bins (no SV, 0-2, 2-6 GeV) in 90-85 ... 70-65; 100-90 in four m_lb children; 65-0 in three
  raw-D_b children (< 3.5, 3.5-6, >= 6). W probes in the muon channel: 10 W1/W2 pT cells x 36 ordered PCBT pairs,
  65-0 x 100-90 and 100-90 x 65-0 split at raw D_b 6. Z+jets: 90-85 ... 70-65 split at CvsLight 0.90; 65-0 in three
  D_b/CvsLight children; one bin each for 100-90 and 65-0. Bottom D_b response and light m_lb tilt.
- `ttbar` is the ttbar part of `combined` with light SFs fixed and one SV bin in 85-77, 77-70, 70-65; `zll` is the Z
  part without the bottom response, which only bLep can measure.
- Simple models: bLep as above but without m_lb tilt, four bottom NFs, charm NFs fixed; no W bb/cb rates; Z+jets with
  the three SV bins (no SV, 0-3, 3-6 GeV) in every interval and no CvsLight/D_b children.
- The direct Z fits do not reproduce the light CDI, which uses the negative-tag method on 20, 50, 100, 150, 300 GeV.
  `zll_flip_CDI` uses that grid; there is no GN2Flip CDI and its charm SF is fixed to 1 by convention.
- The MC-to-MC `combined_CDI` fit with the Sherpa -> MadGraph Z+jets transfer (C1) does not pass the `runfit`
  acceptance check (a tight charm SF at its bound); the C2 version does.

The correct-pair scale K_W of the W pairs, constrained by the dijet mass of the untagged pairs, has its own settings:

| Settings | Fit |
|---|---|
| `data/combined/tt-PP8__Z-ShxMG__KW/combined.ini` | the nominal ttbar + Z+jets fit with K_W |
| `mc-mc/combined/tt-PP8_to_PH7__Z-ShxMG__KW`, `tt-PP8_to_Sh__Z-ShxMG__KW` | the same model; pseudo-data Herwig7 ttbar (Z+jets = the model), or Sherpa ttbar (single lepton and dilepton) and Sherpa Z+jets |

The W+c soft-muon probes (`[regions.wc]`) have their own settings. The combined ones use 20-140 GeV, K_W and one transfer
factor per tagged interval; they are tested on simulation only (the model has no fake-lepton component):

| Settings | Fit |
|---|---|
| `data/wc/W-ShxPP8/wc.ini` | W+c alone (`topology = wc`), 140-400 GeV: b and l SFs Gaussian 3 % and 15 %, c free; no 100-90 and cumulative SF figures |
| `data/combined/tt-PP8__Z-ShxMG__Wc/combined.ini` | the nominal ttbar + Z+jets fit with W+c (W+jets: Sherpa x K to Pythia8) |
| `mc-mc/combined/tt-PP8_to_PH7__Z-ShxMG__Wc`, `tt-PP8_to_Sh__Z-ShxMG__Wc` | the same model; ttbar and W+c pseudo-data of Herwig7 or Sherpa, Z+jets pseudo-data = the model (Herwig7) or Sherpa. Sherpa ttbar in the ttbar regions has its single-lepton and dilepton samples |

A collision-data SF is relative to the tagging efficiencies of the physical parent yields: Powheg+Pythia8 (PP8) for
ttbar, MadGraph+Pythia8 (MG) for Z+jets. Scenario names give `templates x yields` where they differ.

| Scenario | ttbar | Z+jets |
|---|---|---|
| `data/combined/tt-PP8__Z-ShxMG` (nominal), `data/zll/Z-ShxMG` | PP8 | MG yields x Sherpa templates |
| `data/combined/tt-PP8__Z-MG`, `data/zll/Z-MG` | PP8 | MG |
| `data/combined/tt-PH7xPP8__Z-ShxMG`, `tt-PH7xPP8__Z-MG` | PP8 yields x Herwig7 templates | as above |
| `data/ttbar/PP8`, `data/ttbar/PH7` | PP8; PP8 yields x Herwig7 templates | |
| `mc-mc/*/ShMix_to_PP8`, `mc-mc/combined/tt-ShMix_to_PP8__*` | Sherpa SL + PP8 DL -> PP8 | |
| `mc-mc/zll/Sh_to_MG`, `mc-mc/combined/*__Z-Sh_to_MG` (C1) | | Sherpa -> MG |
| `mc-mc/zll/Sh_to_MGxPP8`, `mc-mc/combined/*__Z-Sh_to_MGxPP8` (C2) | | Sherpa -> PP8 yields x MG templates |

C1 and C2 share the same ttbar transfer. MC-to-MC pseudo-data (`target = alt_mc`) are the Asimov expectation of the
alternative signal plus the nominal backgrounds, built by `runfit`; the truth SF is eff(alternative yield owner) /
eff(nominal yield owner) of the pooled fitted probes.

## Settings syntax and parameter policies

Unknown sections or keys, and settings that do not apply to the topology, are errors. An optional subdivision or
response is enabled by writing its section. Lists are comma separated. PCBT intervals: `100-90` (untagged), `90-85`,
`85-77`, `77-70`, `70-65`, `65-0`; an ordered W pair is `W1 x W2` (W1 = harder W jet). Units: pT and m_lb in GeV, SV
mass in MeV. Paths in an INI are relative to the INI; command-line paths to the working directory.

| Policy | Meaning |
|---|---|
| `float` | free parameter |
| `fixed`, `fixed:<value>` | constant at 1 or the value |
| `gaussian:<p>%` | free with a Gaussian constraint of relative width p around 1 (TREx `Tau` = 1/width) |
| `cdi` | SF constant at the CDI value (`target = data`) |
| `truth` | SF constant at the generator truth (`target = alt_mc`) |

## Configuration reference

| Section | Keys |
|---|---|
| `[fit]` | `name`; `target` = `data` / `alt_mc`; `topology` = `ttbar` / `zll` / `combined` / `wc` (the W+c population alone); `tagger` = `GN2v01` / `GN2Flip`; `run_period` = `run3` (default) / `run2`; `mcstat_threshold` (0 = one MC-stat gamma per bin) |
| `[paths]` | `postprocess_root` (inputs `<root>/splitByPt/<stem>_<run_period>.root`; optional, in order: `--postprocess-root`, this key, the inputs recorded by an existing fit in `output_root`, the `output_root` of `Postprocess/configs/postprocess.yml`), `output_root` (fit directory; `--output-root` overrides) |
| `[binning]` | `pt`: the physical grid of every SF, AntiSF, region and NF group |
| `[ttbar_samples]`, `[zll_samples]` | `nominal`, or `yields` + `templates` for a mapped nominal; `backgrounds`; `data` (`target = data`) or `alternative` (`target = alt_mc`) |
| `[scale_factors]` | `b`, `c`, `l` policies; `l_65` = `tie_to_70` / `fixed`; `bounds` (0.1, 3.0) |
| `[regions.blep]` | `selection` = `WAnti90` / `base`; `sv_mass_edges` (first bin `-1000, 0` = no SV); `sv_mass_inclusive` |
| `[regions.blep.mlb_split]` | `parents = 100-90`; `edges` (inputs: 0, 60, 100, 150, inf) |
| `[regions.blep.db_split]` | `parents = 65-0`; `thresholds` (3.5, 6) |
| `[regions.wprobe]` | `sv_mass_edges` of the encoded W-pair SV observable; `leptons` = `muon` (default) or `muon, electron`: the electron pairs get their own regions (no all-untagged one) and rates `Norm_We_*`, and share the SFs, the AntiSF efficiencies of the muon pairs and the `charm` factors |
| `[regions.wprobe.db_split]` | `parents` (65-0 x 100-90, 100-90 x 65-0); `thresholds` (6) |
| `[regions.wprobe.mass_split]` | `parents = 100-90 x 100-90`; `edges` = inner dijet-mass edges in GeV (e.g. 65, 95; 0 and inf are implied). Needs `[response.wpair_purity]`; muon W pairs only |
| `[regions.zll]` | `sv_mass_edges`; `sv_mass_inclusive` |
| `[regions.dilepton]` | optional dilepton population (topology `ttbar` / `combined`): `sv_mass_edges`; `mlb_edges` = 0, 150, inf (100-90, min m(l, jet)). Needs `[dilepton_samples]` |
| `[dilepton_samples]` | as `[ttbar_samples]`, with the `Dilepton_*` sources (Run 3; no mapped products) |
| `[regions.wc]` | optional W+c population (required for `topology = wc`): `pt` = consecutive `[binning]` pT bins (default 140, 400); `control_region` = `true` (default) / `false`; `leptons` = `electron, muon` (default) or one of them; `signs` = `OS, SS` (default) or one of them; `sv_mass_edges` (default -1000, 10000: one bin; must start at -1000, the projection adds the SV-mass overflow to its last bin). Needs `[wc_samples]` |
| `[wc_samples]` | as `[ttbar_samples]`, with the `Wc_*` sources (Run 3; no mapped products). `backgrounds` also takes a `Wc_ttbar*` source. `target = alt_mc` with a ttbar background needs `alternative_ttbar`, the `Wc_ttbar*` source of the pseudo-data. Each process (ttbar, W+jets, single top, Z+jets, diboson) at most once on the nominal and on the pseudo-data side |
| `[regions.zll.cvslight_split]` | `parents`; `thresholds` (0.90) |
| `[regions.zll.db_split]` | `parents = 65-0`; `thresholds` (3.5); `low_cvslight_threshold` (0.90) |
| `[normalisation.blep]` | `bottom`, `charm`, `light` policies; `<flavour>_pt_bins`; `bounds` (0.3, 2.0) |
| `[normalisation.wprobe]` | `lcl`, `lb`, `bl` (per pT cell); `bb`, `cb` (global, optional); `charm` (optional: abundance of the cl and of the lc pairs relative to ll, one factor each per W1 pT bin; without it both are the simulated ones); `bounds` |
| `[normalisation.zll]` | `bottom`, `charm`, `light`; `<flavour>_pt_bins`; `bounds` |
| `[normalisation.dilepton]` | `bottom`, `charm`, `light`; `<flavour>_pt_bins`; `bounds` |
| `[normalisation.wc]` | per pT bin, see "W+c" below; policy (default): `charm` (`float`), `double_charm` (`gaussian:30%`), `bottom` (`float`), `bottom_control_ratio` (`gaussian:5%`), `light` (`float`), `light_asymmetry` (`gaussian:3.2%`), `prompt_muon` (`gaussian:20%`), `charm_control`, `light_control` (`gaussian:20%`), `transfer_c` (`gaussian:5%`) or instead `transfer_c_widths` (per pT bin and interval, see "W+c"), `transfer_b` (`gaussian:4%`) or instead `transfer_b_widths` (per pT bin and interval), `transfer_c_common` (`gaussian:<percent>%`, optional), `transfer_l` (`gaussian:10%`); `bounds` (0.3, 2.0). A key of an absent region, sign or channel is an error. `transfer_<f> = float` with SF `<f> = float` is an error: only `T x SF` enters the W+c likelihood |
| `[response.bottom_db]` | `z_transfer` = policy or `none`; `w_transfer` = policy |
| `[response.blep_mlb]` | `light_tilt` = `float` / `gaussian:<p>%` |
| `[response.wpair_purity]` | `scale = float`: one `K_W_<lo>_<hi>` per W1 pT bin. Needs `[regions.wprobe.mass_split]` |
| `[response.tau]` | `scale = fixed` (only value): hadronic taus (truth label 15) are own parts of the ttbar templates with a light leg. Not with `[regions.dilepton]` or `[regions.wc]` |
| `[response.ttbar_light]` | `regions` = `wprobe` or `wprobe, blep`; `loose` = `20-40: 7.3%, ...`, one gaussian width per pT bin. Needs `[response.tau]` and `topology = combined` |
| `[response.wprobe_bottom]` | `loose` as above: gaussian widths of the W-pair bottom transfer factors |
| `[cdi]` | `base_dir` (the `Fit/comb_CDI` submodule), `b_file`, `c_file`, `l_file` |
| `[systematics]` | `generator_modelling` = CSV (`sf,component,shift`; path relative to the INI) of externally derived signed relative SF shifts, read by `exportsf` only (not part of the fit) |
| `[plotting]` | standard figures of `plotfit`: `scale_factors`, `correlations`, `normalisation_factors`, `distributions` (`true`/`false`), `distribution_figures` (`plotdistributions fit --figures` families; `integrated, quality`); presentation: `reference` (`auto`: `truth` for `alt_mc`, `cdi` for data with `[cdi]`, else `none`; or `truth`, `cdi`, `none` where applicable), `formats` (`pdf, png`), `flavours` (SF figures), `show_reference_uncertainty`, `correlation_profile` (`compact`/`standard`/`full`), `correlation_annotation_threshold` (0.30). Figures only: not part of the fit configuration |
| `[trex]` | `NumCPU`, `DebugLevel`, `RatioYmin/Ymax`, `LegendNColumns`, `CorrelationThreshold`, `RankingMaxNP`, `PlotOptions` only |

The W-pair SV observable (FastFrames `averageLightJetsSVMass`) is -1000 when neither jet has an SV, the mean SV mass
(< 10 GeV) when both have one, 10 GeV + the SV mass when only W1 has one and 20 GeV + the SV mass when only W2 has one.
The edges -1000, 0, 10000, 26000 MeV therefore count no-SV, two-SV and one-SV pairs; pairs of two tagged jets have
one bin over the same range.

## Binning, regions and samples

The pT grid must exist in the inputs: histogram names carry the pT edges and `genconfig` checks every histogram and
`Binning` edge. Postprocess provides 20, 40, 60, 140, 400 GeV for every population and 20, 50, 100, 150, 300 GeV for
Z+jets. The subdivision thresholds above are the ones the inputs provide; other values fail.

A subdivision replaces its PCBT parent by children of the same flavour x pT x PCBT parent: it adds observations, never
SFs. The developed combined fit has 472 regions (44 bLep, 380 W pairs, 48 Z). Region names: `B_ENHANCED_PASSPCBT<k>_<pt>`
(with `__Db<L,M,H>` for D_b children, `B_ENHANCED_SPLIT_PCBT100_mLB_<a>_<b>_<pt>` for m_lb children),
`CL_ENHANCED_PCBT<k1>_PCBT<k2>_<W1><W2>` (with `_GN2<lt,ge>6`), `Zll_PASSPCBT<k>_<pt>`, `Zll_SCORE_<interval>_C_<low,high>_t0p90_<pt>`
and `Zll_HIER3_<child>_<pt>`; a fit with `[regions.dilepton]` adds `DILEPTON_PASSPCBT<k>_<pt>` and
`DILEPTON_SPLIT_PCBT100_mLB_<a>_<b>_<pt>` (28 regions; dilepton b templates are SIGNAL). `<k>` is the upper WP of the interval (100 for 100-90).

The TREx sample `Type` matters: TREx repairs empty and negative bins of non-SIGNAL MC samples. bLep b templates and
Z light templates are SIGNAL (except an unsplit 100-90 region).

A mapped nominal (`yields` + `templates`) reads the product `<templates>Shape_<yields>Yield` made by
`runPostprocessing.py map-templates`: physical parent yields and efficiencies from the yield owner, conditional shapes
inside each parent from the template owner. The yield owner's parent MC statistics are shared over the bins; the
template owner's own MC statistics are not propagated. `genconfig` checks its provenance record and prints the
`map-templates` command when it is missing. A source without a product for the `run_period` (for example the
Powheg+Pythia8 Z+jets or Sherpa ttbar samples in Run 2) is a settings error. The Sherpa-mix nominal `ttbar_nonallhad_SherpaSL_PPy8DL` (Sherpa SL 700809/700810 + PP8 DL
601230) is an ordinary nominal or alternative: its dilepton part takes the same SFs and NFs as every ttbar template, and so
is the Sherpa-only `ttbar_nonallhad_SherpaSL_SherpaDL` (Sherpa SL + Sherpa DL 700808).

## Fit parameterisation

| Kind | Name | Attached to |
|---|---|---|
| Physical SF | `SF<f>_pcbt<k>_<lo>_<hi>` | every probe of flavour f, pT bin and tagged interval; `SquaredSF...` for a W pair of two such probes |
| AntiSF | `AntiSF<f>_<population>_<lo>_<hi>` | the 100-90 probes of `blep`, `w1`, `w2`, `zll`, `dilepton` or `wc_<sign>_<el,mu>_<SR,CR>` (`_cc` double charm, `_p` prompt muon) |
| NF | `Norm_bLep_*`, `Norm_W_*`, `Norm_Zll_*`, `Norm_Dilepton_*`, `Norm_Wc_*`, `R_Wc_b_*`, `A_Wc_l_*`, `T_Wc_*`, `TC_Wc_*` | flavour (pair) yields, in pT groups that may be coarser than the SF grid |
| Response | `RbZ`, `RbW`, `dZ`, `dW`, `Tmlb_lt` | redistribution inside one parent; no SF changes |
| Response | `K_W_<lo>_<hi>` | correct W pairs (ll, lc, cl), per W1 pT bin; the wrong pairs compensate per cell |
| Response | `T_tt_l_<lo>_<hi>`, `T_W_b_<lo>_<hi>` | constrained factors on the loose light SFs of ttbar and the loose bottom SFs of the W pairs |

### W+c

One region per charge sign, lepton channel (`el`, `mu`), signal (SR, no other tagged jet) or bottom control region
(CR), pT bin and PCBT interval: `WC_<sign>_<lep>_<SR,CR>_PASSPCBT<k>_<pt>`. Templates `b`, `c`, `cc` (double charm),
`l` (light and tau) and `p` (light label with a prompt soft muon) in `Wc_<sign>_<lep>_<SR,CR>_passPCBTWP<k>_<flavour>`;
charm templates are SIGNAL except in 100-90. All rates below are per pT bin (suffix `_<lo>_<hi>` omitted).

| Factor | Attached to | Policy key |
|---|---|---|
| `Norm_Wc_c_<sign>_<lep>` | c in SR | `charm` |
| `Norm_Wc_cc_<lep>` | cc in SR | `double_charm` |
| `Norm_Wc_b_<sign>_<lep>` | b in SR and CR | `bottom` |
| `R_Wc_b_<lep>` | b in CR | `bottom_control_ratio` |
| `Norm_Wc_l_<lep>` | l in SR | `light` |
| `A_Wc_l`, `bsub_Wc_l_SS_<lep>` | l in SR: OS, and the compensating SS expression `1 - (A - 1) N_OS / N_SS` of each channel | `light_asymmetry` (both signs only) |
| `Norm_Wc_p_mu` | p in SR, muon channel (electron-channel p has no rate) | `prompt_muon` |
| `Norm_Wc_c_CR_<lep>`, `Norm_Wc_l_CR_<lep>` | c and cc, l and p in CR | `charm_control`, `light_control` |
| `T_Wc_c` | tagged c and cc | `transfer_c` |
| `T_Wc_c_<k>`, k = 90, 85, 77, 70, 65 | tagged c and cc of that interval | `transfer_c_widths` with five widths (replaces `T_Wc_c`) |
| `TC_Wc_c` | tagged c and cc, on top of `T_Wc_c_<k>` | `transfer_c_common` |
| `T_Wc_b_<k>`, k = 90, 85, 77, 70 | tagged b of that interval (none for 65-0) | `transfer_b` |
| `T_Wc_b_<k>`, k = 90, 85, 77, 70, 65 | tagged b of that interval | `transfer_b_widths` (replaces `transfer_b`) |
| `T_Wc_l` | tagged l and p | `transfer_l` |

`transfer_c_widths` replaces `transfer_c` (both together is an error). It lists exactly the pT bins of `[regions.wc]`
`pt`, one indented line each, with widths in % in the order 90-85, 85-77, 77-70, 70-65, 65-0:

    transfer_c_widths =
        60-140: 3.0, 3.0, 5.4, 9.0, 9.6
        140-400: 3.4

Five widths give one factor `T_Wc_c_<k>_<low>_<high>` per interval (nominal 1, Gaussian of that relative width),
independent between intervals and pT bins; one width gives the single factor `T_Wc_c_<low>_<high>` of that bin. Every
factor is common to sign, lepton and region and enters the AntiSFs, so the total yield is conserved. The widths are the
difference between generators of SF_true(soft-muon charm jets) / SF_true(all charm jets), with a floor of 3 %.

`transfer_b_widths` replaces `transfer_b` (both together is an error). It is written as `transfer_c_widths`, always with
five widths, and gives `T_Wc_b_<k>_<low>_<high>` for all five intervals, 65-0 included. The widths are the difference
between Herwig and Sherpa, each against Pythia, of SF_true(soft-muon b jets in ttbar) / SF_true(all b jets): the RMS
of the two deviations beyond their simulation errors, plus 2 % (0.5 % in 65-0) in quadrature, with a minimum of 3 %
(0.5 % in 65-0).

`transfer_c_common = gaussian:<percent>%` adds one factor `TC_Wc_c_<low>_<high>` per pT bin on all tagged c and cc
templates, multiplying `T_Wc_c_<k>` also in the AntiSFs (untagged jets compensate). It needs `transfer_c_widths` with
five widths in every pT bin.

Every sign, lepton, region and component (b, c and l share a population name, `cc` and `p` have their own) is an
efficiency population: its AntiSF uses the efficiencies of its own templates and contains its `T`, so its yield is
conserved. SFs and `T` are common to sign, lepton and region. The pooled efficiencies (pooled 100-90 SFs, truth
references, plotting, export) do not include W+c, whose jets all contain a muon.

An AntiSF keeps the probabilities of its population summed to one, `AntiSF = (1 - sum_k eff_k SF_k) / eff_100-90`, with
the nominal efficiencies of that population's own templates: bLep, W1, W2 and Z share SFs but not efficiencies.

W composition (rows W1, columns W2, per pT cell): ll, lc, cl -> `Norm_W_lcl`; lb -> `Norm_W_lb`; bl -> `Norm_W_bl`;
bb -> global `Norm_W_bb`; cb and bc -> global `Norm_W_cb`; cc has no NF. Z+jets: `Norm_Zll_{l,c,b}` per pT group.

`[response.bottom_db]`: per pT bin, `RbZ` and `RbW` correct P(D_b < 3.5 | b, 65-0) and P(D_b < 6 | b, 65-0). With the
nominal bottom yields L, M, H of the bLep children:

    bLep   L x RbZ,   M x [RbW (1 + L/M) - RbZ L/M],   H x [1 - (RbW - 1)(L + M)/H]
    Z      D_b < 3.5 children x RbZ dZ,   D_b >= 3.5 child x [1 - (RbZ dZ - 1) low/high]
    W      GN2lt6 x RbW dW,   GN2ge6 x [1 - (RbW dW - 1) lt/ge]   (pairs with a bottom 65-0 jet)

Each parent keeps its yield, but a response can turn a template negative at extreme parameter values: check the
accepted minimum. `RbZ`, `RbW` are bounded to 0.3-3, `dZ`, `dW` to 0.5-1.5; `w_transfer = fixed` means no `dW`. `[response.blep_mlb]`: `Tmlb_lt_<pt>` (0.5-1.5) tilts the light bLep 100-90 templates linearly over the m_lb
children, keeping their total.

`[regions.wprobe.mass_split]` + `[response.wpair_purity]`: the 100-90 x 100-90 W regions are split into categories of the
dijet mass of the two selected jets (regions `CL_ENHANCED_PCBT100_PCBT100_mjj_<a>_<b>_<W1><W2>`, same SV bins), and
in every W region the ll, lc and cl templates are split into `correct` (the two jets are the two true daughters of one
W) and `wrong` (everything else, unknown matching and dilepton events included; all backgrounds). `K_W_<lo>_<hi>`
(0.1-3, nominal 1) multiplies the correct templates of every cell with that W1 pT bin; the wrong ll, lc and cl of a cell
are multiplied by `((Nc + Nw) - K Nc) / Nw` (nominal yields summed over its regions), so their total is unchanged. The
wrong templates turn negative above `K = 1 + Nw/Nc`: check the accepted value. Inputs: histogram names with
`_mjj_<a>to<b>` (100-90 x 100-90, data and MC) and `_correct` / `_wrong` (ll, lc, cl, MC), before the directory suffix.
MC-to-MC pseudo-data and truth SFs use the unsplit parents and only the sum of correct and wrong enters.

`[response.tau]`: "light" means neither b nor c, so it includes hadronic taus. Every ttbar template with a light leg is
the sum of its parts: W pairs ll, lc, cl, lb, bl (and their `correct` / `wrong` parts) into `_tau0` (no tau), `_tau1`,
`_tau2` (tau on that jet) and `_tau12`; the b-enhanced light templates into `_tau0` and `_tau`. Inputs: histogram names
with these suffixes (after `_mjj_...`, `_correct`, `_wrong`; before the directory suffix), also for the unsplit parents
of the tagging efficiencies. A tau leg has no SF and no AntiSF (factor 1); NFs, `K_W`, tilts and backgrounds act on all
parts. The light efficiencies of the AntiSFs are those of the real light jets. Tau parts whose templates are zero in
every bin are not written. The conditional projections of `plotdistributions` are not available.

`[response.ttbar_light]`: `T_tt_l_<pt>` (0.3-3, gaussian around 1) multiplies the light SFs of 90-85, 85-77 and 77-70 in
the listed ttbar regions, also inside their AntiSFs (yields conserved); the Z regions keep the plain SFs, which define the
light SF. `[response.wprobe_bottom]`: `T_W_b_<pt>` does the same for the loose bottom SFs of the W pairs. Two equal legs
take the square (`SquaredT_...`).

## CDI and MC-to-MC references

- With `[response.tau]` the light truth of the ttbar regions is the efficiency ratio of the real light jets; with
  `[response.ttbar_light]` the light truth is that of the Z probes alone. Charm and bottom references are unchanged. The
  alternative enters pseudo-data as the sum of its parts.
- `cdi` and CDI comparisons read `[cdi]`. A fit bin without an identical CDI bin takes the CDI bin at the same grid
  position (light 20-40/40-60/60-140/140-400 -> 20-50/50-100/100-150/150-300, charm 140-400 -> 140-250): a
  positional assignment, not a measurement in the fit bin. The CDI uncertainty is the quadrature sum of all components.
- `truth` and the MC-to-MC references of `plotsf` and `plotnftruth` use the pooled generator efficiencies and yield
  ratios of the yield owners; the m_lb tilt has no generator reference. Data fits are compared with the nominal value.
