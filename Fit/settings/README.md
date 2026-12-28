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
| `[fit]` | `name`; `target` = `data` / `alt_mc`; `topology` = `ttbar` / `zll` / `combined`; `tagger` = `GN2v01` / `GN2Flip`; `run_period` = `run3` (default) / `run2`; `mcstat_threshold` (0 = one MC-stat gamma per bin) |
| `[paths]` | `postprocess_root` (inputs `<root>/splitByPt/<stem>_<run_period>.root`; optional, in order: `--postprocess-root`, this key, the inputs recorded by an existing fit in `output_root`, the `output_root` of `Postprocess/configs/postprocess.yml`), `output_root` (fit directory; `--output-root` overrides) |
| `[binning]` | `pt`: the physical grid of every SF, AntiSF, region and NF group |
| `[ttbar_samples]`, `[zll_samples]` | `nominal`, or `yields` + `templates` for a mapped nominal; `backgrounds`; `data` (`target = data`) or `alternative` (`target = alt_mc`) |
| `[scale_factors]` | `b`, `c`, `l` policies; `l_65` = `tie_to_70` / `fixed`; `bounds` (0.1, 3.0) |
| `[regions.blep]` | `selection` = `WAnti90` / `base`; `sv_mass_edges` (first bin `-1000, 0` = no SV); `sv_mass_inclusive` |
| `[regions.blep.mlb_split]` | `parents = 100-90`; `edges` (inputs: 0, 60, 100, 150, inf) |
| `[regions.blep.db_split]` | `parents = 65-0`; `thresholds` (3.5, 6) |
| `[regions.wprobe]` | `sv_mass_edges` of the encoded W-pair SV observable; `leptons` = `muon` (default) or `muon, electron`: the electron pairs get their own regions (no all-untagged one) and rates `Norm_We_*`, and share the SFs, the AntiSF efficiencies of the muon pairs and the `charm` factors |
| `[regions.wprobe.db_split]` | `parents` (65-0 x 100-90, 100-90 x 65-0); `thresholds` (6) |
| `[regions.zll]` | `sv_mass_edges`; `sv_mass_inclusive` |
| `[regions.dilepton]` | optional dilepton population (topology `ttbar` / `combined`): `sv_mass_edges`; `mlb_edges` = 0, 150, inf (100-90, min m(l, jet)). Needs `[dilepton_samples]` |
| `[dilepton_samples]` | as `[ttbar_samples]`, with the `Dilepton_*` sources (Run 3; no mapped products) |
| `[regions.wc]` | optional W+c population (any topology): `sv_mass_edges` (default -1000, 10000: one bin, no SV categories; must start at -1000, the projection adds the SV-mass overflow to its last bin, the upper edge must exist in the inputs); `pt` = consecutive `[binning]` pT bins (default 140, 400). Needs `[wc_samples]` |
| `[wc_samples]` | as `[ttbar_samples]`, with the `Wc_*` sources (Run 3; no mapped products). `backgrounds` also takes a `Wc_ttbar*` source; at most one `Wc_ttbar*` and one `Wc_W_jets*` source in total |
| `[regions.zll.cvslight_split]` | `parents`; `thresholds` (0.90) |
| `[regions.zll.db_split]` | `parents = 65-0`; `thresholds` (3.5); `low_cvslight_threshold` (0.90) |
| `[normalisation.blep]` | `bottom`, `charm`, `light` policies; `<flavour>_pt_bins`; `bounds` (0.3, 2.0) |
| `[normalisation.wprobe]` | `lcl`, `lb`, `bl` (per pT cell); `bb`, `cb` (global, optional); `charm` (optional: abundance of the cl and of the lc pairs relative to ll, one factor each per W1 pT bin; without it both are the simulated ones); `bounds` |
| `[normalisation.zll]` | `bottom`, `charm`, `light`; `<flavour>_pt_bins`; `bounds` |
| `[normalisation.dilepton]` | `bottom`, `charm`, `light`; `<flavour>_pt_bins`; `bounds` |
| `[normalisation.wc]` | policies: `charm` (single charm) and `bottom`, one factor per sign and pT bin, default `float`; `double_charm` (default `gaussian:30%`) and `light` (default `float`), per pT bin, common to OS and SS; `light_asymmetry` = `A_Wc_l` per pT bin, default `gaussian:1.2%`; `transfer` = `T_Wc` per pT bin, default `gaussian:3.8%`. `transfer_centre` = one value per W+c pT bin (default 1): nominal value and constraint centre of `T_Wc`, the width is relative to it; `transfer = fixed` holds `T_Wc` at it (no `fixed:<value>`). `bounds` (0.3, 2.0). `transfer = float` with `c = float` is an error: only `T_Wc x SFc` enters the likelihood |
| `[response.bottom_db]` | `z_transfer` = policy or `none`; `w_transfer` = policy |
| `[response.blep_mlb]` | `light_tilt` = `float` / `gaussian:<p>%` |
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
601230) is an ordinary nominal: its dilepton part takes the same SFs and NFs as every ttbar template.

## Fit parameterisation

| Kind | Name | Attached to |
|---|---|---|
| Physical SF | `SF<f>_pcbt<k>_<lo>_<hi>` | every probe of flavour f, pT bin and tagged interval; `SquaredSF...` for a W pair of two such probes |
| AntiSF | `AntiSF<f>_<population>_<lo>_<hi>` | the 100-90 probes of `blep`, `w1`, `w2`, `zll`, `dilepton`, `wc_OS`, `wc_SS`, `wc_OS_cc` or `wc_SS_cc` |
| NF | `Norm_bLep_*`, `Norm_W_*`, `Norm_Zll_*`, `Norm_Dilepton_*`, `Norm_Wc_*` | flavour (pair) yields, in pT groups that may be coarser than the SF grid |
| Response | `RbZ`, `RbW`, `dZ`, `dW`, `Tmlb_lt` | redistribution inside one parent; no SF changes |

The W+c population has one region per charge sign (OS, SS), pT bin and PCBT interval (`WC_<sign>_PASSPCBT<k>_<pt>`);
its charm templates are SIGNAL except in 100-90. Charm has two components with the same `SFc`: single charm
(`Norm_Wc_c_<sign>_<pt>`, per sign) and double charm, charm label with extended label 44 (`Wc_<sign>_cc_jets_*`,
`Norm_Wc_cc_<pt>`, common to OS and SS, with its own efficiencies). Bottom has one rate per sign
(`Norm_Wc_b_<sign>_<pt>`), light one rate for both (`Norm_Wc_l_<pt>`) and a charge asymmetry: `A_Wc_l_<pt>` on the
light OS templates and the expression `bsub_Wc_l_SS_<pt>` = `1 - (A_Wc_l - 1) N_OS / N_SS` on the light SS templates
(yields of the light templates, all PCBT intervals), which keeps the light yield of OS + SS. `T_Wc_<pt>` (charm jets with a soft muon against all charm jets)
multiplies the tagged W+c charm, single and double. OS and SS, and within each single and double charm, are separate
efficiency populations: `AntiSF<f>_wc_<sign>[_cc]_<pt>` uses the efficiencies of its own templates, so the yield of
each component and sign is conserved when the SFs move; the charm ones contain `T_Wc` (unitarity of the effective factors `T x SFc`). SFs, `T_Wc`, the double-charm and the light rates are shared
by the signs. The pooled efficiencies (pooled 100-90 SFs, truth references, plotting, export) do not include W+c, whose jets
all contain a muon.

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

## CDI and MC-to-MC references

- `cdi` and CDI comparisons read `[cdi]`. A fit bin without an identical CDI bin takes the CDI bin at the same grid
  position (light 20-40/40-60/60-140/140-400 -> 20-50/50-100/100-150/150-300, charm 140-400 -> 140-250): a
  positional assignment, not a measurement in the fit bin. The CDI uncertainty is the quadrature sum of all components.
- `truth` and the MC-to-MC references of `plotsf` and `plotnftruth` use the pooled generator efficiencies and yield
  ratios of the yield owners; the m_lb tilt has no generator reference. Data fits are compared with the nominal value.
