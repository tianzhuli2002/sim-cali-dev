# Fit settings

One INI file describes one fit: the topology, the input sources, the physical binning, the fitted regions and their
subdivisions, the parameter policies, the normalisations and the conditional responses. `genconfig` turns it into
one TRExFitter configuration. This page lists every setting.

## Quick start

```bash
cd Fit && source setup.sh
S=settings/data/combined/tt-PP8__Z-ShxMG/combined.ini
genconfig --settings $S --explain       # the resolved model in words; reads no ROOT input
runfit --settings $S                    # genconfig, TREx h, (mc-mc: pseudo-data), TREx w, TREx f, acceptance check
plotsf --settings $S                    # SF plots: CDI reference for data, generator truth for mc-mc
plotcorr --settings $S                  # correlation plots
plotnftruth --settings $S               # fitted NFs and response factors
```

`--postprocess-root DIR` reads another input release and `--output-root DIR` writes the fit elsewhere; both are
accepted by `genconfig`, `runfit`, `plotsf`, `plotcorr`, `plotnftruth` and `plotdiagnostics`. A nominal made of one
generator's yields and another's templates (see [Samples](#samples)) is prepared from the repository root:

```bash
python3 Postprocess/runPostprocessing.py map-templates zll \
    --yields Zll_Z_jets_MadGraph --templates Zll_Z_jets_Sherpa --period run3 --output-root /path/to/release
```

## Example fits

The calibration fit matrix. Every file is `<purpose>/<topology>/<scenario>/<model>.ini` and writes its fit to
`trex-output/fits/<purpose>/<topology>/<scenario>/<model>/` (relative `output_root`), so a results directory holding
`settings/` and `trex-output/` (and a `comb_CDI` link) mirrors `Fit/` exactly.

Seven models; `_CDI` names the simple reference models (it does not mean that every SF is fixed):

| Model | Float | Fixed in `data/` | Fixed in `mc-mc/` | Light 65-0 |
|---|---|---|---|---|
| `ttbar_CDI` | b, c | l = CDI | l = truth | as l |
| `ttbar` | b, c | l = CDI | l = truth | as l |
| `zll_CDI` | l | b, c = CDI | b, c = truth | tied to 70-65 |
| `zll` | l | b, c = CDI | b, c = truth | tied to 70-65 |
| `zll_flip_CDI` (GN2Flip) | b, l | c = 1 | c = 1 | free |
| `combined_CDI` | b, c, l | none | none | fixed to 1 |
| `combined` | b, c, l | none | none | free (accepted model) |

The direct GN2v01 Z fits are not a reproduction of the light CDI, which is derived with the negative-tag (Flip) method
and given on its own pT bins (20-50, 50-100, 100-150, 150-300 GeV). There is no GN2Flip CDI: `zll_flip_CDI` has no
reference and fixes charm to 1 by convention.

Developed models:

- bLep: electron channel, WAnti90 (A90) selection. SV mass -1000, 0, 2000, 6000 MeV in 90-85 and one bin in 85-77, 77-70
  and 70-65; 65-0 in three raw-D_b children (< 3.5, 3.5-6, >= 6); 100-90 in four m_lb children. Bottom NFs in 20-60,
  60-140, 140-400 GeV, charm NFs with a 20 % Gaussian constraint, free light NFs.
- W probes: muon channel, 10 W1/W2 pT cells x 36 PCBT pairs; 65-0 x 100-90 and 100-90 x 65-0 split at raw D_b 6.
  `shared_lcl` NFs and the global bb and cb rates.
- Z+jets: 90-85 to 70-65 split at CvsLight 0.90 (SV mass -1000, 0, 3000, 6000 MeV); 65-0 in three children
  (D_b >= 3.5; D_b < 3.5 with CvsLight above / below 0.90), one bin each; 100-90 one bin. Free flavour NFs.
- Bottom D_b response and light m_lb tilt (combined: with the Z transfer; ttbar: without it).

`ttbar` is the ttbar part of `combined` with the light SFs fixed; `RbZ` is then the bLep D_b < 3.5 fraction only.
`zll` is the Z part without the bottom response, which can only be measured in bLep.

Simple models: bLep with three SV-mass bins (-1000, 0, 2000, 6000 MeV) in 90-85 to 70-65, 100-90 in the four m_lb
children and 65-0 in the three raw-D_b children with the bottom D_b response of the developed model (`RbZ`, `RbW`,
`w_transfer = fixed`; `combined_CDI` adds `z_transfer = none`): it constrains the bottom contamination of the tight
charm measurement, as in the official calibration. No W bb/cb rates, four bottom NFs, charm NFs fixed to 1. Z+jets
with three SV-mass bins (-1000, 0, 3000, 6000 MeV: no SV, 0-3 GeV, 3-6 GeV) in every PCBT interval (100-90 to 65-0)
and pT bin, without CvsLight or D_b children (24 regions, 72 bins), and independent flavour NFs per pT bin. The
developed `zll` uses the same SV edges but its own conditional categories.

Scenarios (input release `/data/leet/FF/sim_cali_inputs/sim_cali_run3_2026_11_28_zyieldMG`). A collision-data SF is
relative to the tagging efficiencies of the physical parent yields: Powheg+Pythia8 (PP8) for ttbar and MadGraph+Pythia8
(MG) for Z+jets. Scenario names give `templates x yields` where they differ (`ShxMG`: Sherpa templates, MG yields).
`tt-PP8__Z-ShxMG` is the nominal calibration; the other combined scenarios change only the conditional templates.

| Scenario | ttbar | Z+jets |
|---|---|---|
| `data/combined/tt-PP8__Z-ShxMG` (nominal), `data/zll/Z-ShxMG` | PP8 | MG yields x Sherpa templates |
| `data/combined/tt-PP8__Z-MG`, `data/zll/Z-MG` | PP8 | MG |
| `data/combined/tt-PH7xPP8__Z-ShxMG` | PP8 yields x Powheg+Herwig7 templates | MG yields x Sherpa templates |
| `data/combined/tt-PH7xPP8__Z-MG` | PP8 yields x Powheg+Herwig7 templates | MG |
| `data/ttbar/PP8`, `data/ttbar/PH7` | PP8; PP8 yields x Herwig templates | |
| `data/zll/Z-ShxMG/zll_flip_CDI` (GN2Flip, optional, not fitted with this binning) | | MG yields x Sherpa templates |
| `mc-mc/ttbar/ShMix_to_PP8`, `mc-mc/combined/tt-ShMix_to_PP8__*` | Sherpa SL + PP8 DL -> PP8 | |
| `mc-mc/zll/Sh_to_MG`, `mc-mc/combined/*__Z-Sh_to_MG` | | Sherpa -> MadGraph+Py8 |
| `mc-mc/zll/Sh_to_MGxPP8`, `mc-mc/combined/*__Z-Sh_to_MGxPP8` | | Sherpa -> PP8 yields x MadGraph+Py8 templates |

MC-to-MC pseudo-data are the Asimov of the alternative sample with the nominal backgrounds. The truth SF is
eff(alternative yield owner) / eff(nominal yield owner) of the pooled fitted probes: PP8/Sherpa-mix for ttbar,
MadGraph/Sherpa for `Sh_to_MG` and PP8/Sherpa for `Sh_to_MGxPP8`.

## Syntax

- Sections and keys as listed below. An unknown section or key, `[DEFAULT]`, or a setting that does not apply to the
  topology is an error.
- An optional subdivision or response is enabled by writing its section; omitting the section disables it.
- Lists are comma separated. Booleans are `true` or `false`.
- PCBT intervals: tagged `90-85`, `85-77`, `77-70`, `70-65`, `65-0`; untagged `100-90`. An ordered W pair is written
  `W1 x W2`, e.g. `65-0 x 100-90` (W1 is the harder reconstructed W jet).
- Units: jet pT and m_lb in GeV, SV mass in MeV.
- Paths in the INI are relative to the INI. Command-line overrides are relative to the working directory.

Parameter policies:

| Policy | Meaning | Where |
|---|---|---|
| `float` | free parameter | everywhere |
| `fixed`, `fixed:<value>` | constant at 1 or at the value | everywhere |
| `gaussian:<percent>%` | free, with a Gaussian constraint of that relative width around 1 (TREx `Tau` = 1/width) | everywhere |
| `cdi` | constant at the CDI value | `[scale_factors]`, `target = data` |
| `truth` | constant at the generator truth (alternative/nominal efficiency) | `[scale_factors]`, `target = alt_mc` |

## Settings reference

### `[fit]`

| Key | Values (default) | Meaning |
|---|---|---|
| `name` | required | Fit name; the TREx job is `SIM_CAL_<tagger>_PCBT_HyPER_<name>` |
| `target` | `data`, `alt_mc`, `asimov` | Observation: collision data, the alternative MC (with the nominal backgrounds), or the Asimov of the nominal |
| `topology` | `ttbar`, `zll`, `combined` | Calibration regions: bLep + W probes, Z+jets, or both with shared SFs |
| `tagger` | `GN2v01` (default), `GN2Flip` | Tagger of every PCBT interval. `GN2Flip` only for `zll` without CvsLight/D_b children and without CDI |
| `run_period` | `run3` (default), `run2` | Suffix of the input files. Only Run 3 is validated |
| `mcstat_threshold` | number in [0, 1) (0.02) | TREx `MCstatThreshold`; 0 keeps one MC-stat gamma per bin |

The reconstruction is always HyPER.

### `[paths]`

| Key | Meaning |
|---|---|
| `postprocess_root` | Input release; the fit reads `<postprocess_root>/splitByPt/<source>_<run_period>.root` |
| `output_root` | Fit directory: `configs/config_<job>.config` and the TREx job `trex-output/<job>/` |

`genconfig` refuses to regenerate a fit whose workspace or fit result exists: give a new fit its own `output_root`.

### `[binning]`

| Key | Meaning |
|---|---|
| `pt` | The physical jet-pT grid (GeV, whole numbers) of every SF, AntiSF, region and default NF group |

See [Physical binning](#physical-binning) for the grids the inputs provide.

### `[ttbar_samples]`, `[zll_samples]`

| Key | Meaning |
|---|---|
| `nominal` | Nominal signal source (ROOT stem without `_<run_period>.root`) |
| `yields`, `templates` | Instead of `nominal`: a mapped nominal with the parent yields of `yields` and the conditional templates of `templates` (ttbar or Z+jets) |
| `backgrounds` | Background sources of the topology, added to the prediction and to an MC observation |
| `data` | Observed data, `target = data` only: `data` (ttbar) or `Zll_data` (Z+jets) |
| `alternative` | Exact ordinary or mapped signal stem, `target = alt_mc` only |

Sources: ttbar `ttbar_nonallhad` (Powheg+Py8), `ttbar_nonallhad_Herwig`, `ttbar_nonallhad_Sherpa`; Z+jets
`Zll_Z_jets_Sherpa`, `Zll_Z_jets_MadGraph`, `Zll_Z_jets_Powheg_Pythia`; backgrounds as registered in
`sample_naming.py` (ttbar `W_jets_Sherpa`, `Z_jets_Sherpa`, `single_top`, `diboson`; Z+jets `Zll_VBS`,
`Zll_W_jets_Sherpa`, `Zll_ttbar`, `Zll_ZZ`, `Zll_WZ`, `Zll_WW`, `Zll_single_top`).

### `[scale_factors]`

| Key | Values (default) | Meaning |
|---|---|---|
| `b`, `c`, `l` | policy, required | The tagged SFs of each flavour |
| `l_65` | `tie_to_70`, `fixed`, `fixed:<value>` (as `l`) | Light 65-0 only, with `l = float`/`gaussian`. `tie_to_70`: SFl 65-0 is the SFl 70-65 parameter in every pT bin; both intervals keep their templates and efficiencies, and the AntiSF has both terms. `fixed`: constant (1) |
| `bounds` | `low, high` (`0.1, 3.0`) | Limits of every SF and AntiSF; the Z examples use `0.5, 5.0` |

### `[regions.blep]` and its subdivisions

| Section | Key | Values (default) | Meaning |
|---|---|---|---|
| `[regions.blep]` | `selection` | `WAnti90`, `base` | `WAnti90`: both reconstructed W jets fail WP90; `base`: no W requirement |
| | `sv_mass_edges` | MeV (`-1000, 0, 2000, 6000`) | SV-mass bins; the first bin `-1000, 0` holds the jets without an SV |
| | `sv_mass_inclusive` | tagged intervals (none) | Intervals fitted with one SV bin |
| `[regions.blep.mlb_split]` | `parents` | `100-90` | |
| | `edges` | GeV, from 0 to `inf` | m_lb children of 100-90, each with the SV-mass bins. The release has `0, 60, 100, 150, inf` |
| `[regions.blep.db_split]` | `parents` | `65-0` | |
| | `thresholds` | `3.5, 6` | Raw-D_b children L, M, H of 65-0, one bin each (`WAnti90` only) |

### `[regions.wprobe]` and its subdivision

| Section | Key | Values (default) | Meaning |
|---|---|---|---|
| `[regions.wprobe]` | `sv_mass_edges` | MeV (`-1000, 0, 10000, 26000`) | Bins of the W-pair SV observable in pairs with a 100-90 jet; pairs of two tagged jets have one bin over the same range |
| `[regions.wprobe.db_split]` | `parents` | `65-0 x 100-90`, `100-90 x 65-0` | Pairs split by the raw D_b of their 65-0 jet |
| | `thresholds` | `6` | |

The W-pair observable encodes the two SV masses (FastFrames `averageLightJetsSVMass`): -1000 for no SV in either jet,
the mean SV mass (below 10 GeV) when both jets have one, 10 GeV + the SV mass when only W1 has one and 20 GeV + the SV
mass when only W2 has one. The default edges therefore count the pairs with no SV, two SVs and one SV.

### `[regions.zll]` and its subdivisions

| Section | Key | Values (default) | Meaning |
|---|---|---|---|
| `[regions.zll]` | `sv_mass_edges` | MeV (`-1000, 0, 3000, 6000`) | SV-mass bins of the Z regions |
| | `sv_mass_inclusive` | intervals (none) | Intervals (and their children) fitted with one SV bin |
| `[regions.zll.cvslight_split]` | `parents` | from `90-85`, `85-77`, `77-70`, `70-65` | Intervals split at CvsLight into two children |
| | `thresholds` | `0.90` | |
| `[regions.zll.db_split]` | `parents` | `65-0` | |
| | `thresholds` | `3.5` | Children D_b >= 3.5 and D_b < 3.5 ... |
| | `low_cvslight_threshold` | `0.90` | ... with the D_b < 3.5 child split again at CvsLight |

The CvsLight and D_b children exist only for GN2v01. The D_b split needs the four CvsLight parents: its children come
from the same production.

### `[normalisation.blep]`

| Key | Values (default) | Meaning |
|---|---|---|
| `bottom`, `charm`, `light` | policy (`float`) | NF of the bLep templates of that flavour: `Norm_bLep_<f>_<lo>_<hi>` |
| `bottom_pt_bins`, `charm_pt_bins`, `light_pt_bins` | GeV (the `pt` grid) | pT groups of each NF; whole physical bins spanning the grid |
| `bounds` | `low, high` (`0.3, 2.0`) | Limits of these NFs |

### `[normalisation.wprobe]`

| Key | Values (default) | Meaning |
|---|---|---|
| `model` | `shared_lcl`, `one_charm_ratio` | See [W composition models](#w-composition-models) |
| `lcl` | policy (`float`) | `shared_lcl`: the ll, lc, cl rate per pT cell |
| `pair` | policy (`float`) | `one_charm_ratio`: the ll, lc, cl rate per pT cell |
| `one_charm` | policy (`float`) | `one_charm_ratio`: the one-charm ratio of lc and cl |
| `charm_pt_bins` | GeV (the `pt` grid) | `one_charm_ratio`: groups of the charm-jet pT |
| `lb`, `bl` | policy (`float`) | Rates of the lb and bl pairs per pT cell |
| `bb`, `cb` | policy (absent) | Global rate of the bb pairs, and one global rate of the cb and bc pairs; no NF when absent |
| `bounds` | `low, high` (`0.3, 2.0`) | Limits of these NFs |

### `[normalisation.zll]`

| Key | Values (default) | Meaning |
|---|---|---|
| `model` | `independent_flavours`, `heavy_to_light_ratios` | See [Z normalisation models](#z-normalisation-models) |
| `light`, `charm`, `bottom` + `<f>_pt_bins` | policy (`float`), GeV | `independent_flavours`: `Norm_Zll_{l,c,b}` in pT groups |
| `common` + `light_pt_bins` | policy (`float`), GeV | `heavy_to_light_ratios`: `Norm_Zll_rate` on all flavours |
| `c_over_l` + `charm_pt_bins`, `b_over_l` + `bottom_pt_bins` | policy (`float`), GeV | `heavy_to_light_ratios`: `Ratio_Zll_c_over_l`, `Ratio_Zll_b_over_l` |
| `bounds` | `low, high` (`0.3, 2.0`) | Limits of these NFs |

### `[response.bottom_db]`

| Key | Values | Meaning |
|---|---|---|
| `z_transfer` | `float`, `fixed`, `gaussian:<percent>%`, `none` | Transfer `dZ_<pt>` of the bLep bottom response to the Z D_b children (combined fits); `none`: no Z transfer (Z without D_b children, `combined_CDI`) |
| `w_transfer` | `float`, `fixed`, `gaussian:<percent>%` | Transfer `dW_<pt>` to the W raw-D_b children; `fixed` = no transfer parameter |

Needs `[regions.blep.db_split]` and both W raw-D_b parents; with Z+jets also `[regions.zll.db_split]` unless
`z_transfer = none`. Not defined for a Z-only fit. See [Conditional responses](#conditional-responses).

### `[response.blep_mlb]`

| Key | Values | Meaning |
|---|---|---|
| `light_tilt` | `float`, `gaussian:<percent>%` | Linear tilt `Tmlb_lt_<pt>` of the light bLep 100-90 m_lb children (needs `[regions.blep.mlb_split]`) |

### `[cdi]`

| Key | Meaning |
|---|---|
| `base_dir` | CDI directory (relative to the INI; the `Fit/comb_CDI` submodule) |
| `b_file`, `c_file`, `l_file` | Formatted CDI text files below `base_dir` |

Required when an SF policy is `cdi` or `[plotting] reference` is `cdi` (the default for `target = data`). GN2v01 only.

### `[plotting]`

| Key | Values (default) | Meaning |
|---|---|---|
| `reference` | `auto`, `cdi`, `truth`, `none` (`auto`) | Reference drawn by `plotsf`: `auto` is `cdi` for data, `truth` for `alt_mc`, `none` for Asimov |
| `formats` | `pdf`, `png` (`pdf, png`) | Figure formats |
| `flavours` | `b`, `c`, `l` (all) | Flavours drawn |
| `show_reference_uncertainty` | boolean (`true`) | Draw the reference uncertainties |
| `correlation_profile` | `compact`, `standard`, `full` (`standard`) | `plotcorr` figure set |
| `correlation_annotation_threshold` | [0, 1] (`0.30`) | Smallest annotated correlation |
| `lumi_label` | text | Override of the luminosity label |
| `covariance` | `auto`, `hesse`, `profile` (`auto`) | Covariance of the SF, AntiSF, NF and correlation outputs (see below) |

### `[trex]`

Optional presentation and execution settings of the TREx job: `NumCPU` (16), `DebugLevel` (1), `RatioYmin` (0.8),
`RatioYmax` (1.2), `LegendNColumns` (1), `CorrelationThreshold` (0.1 ttbar, 0.2 otherwise), `RankingMaxNP` (20),
`PlotOptions` (`CHI2`). Nothing else can be set here; the likelihood follows from the physics settings.

## Physical binning

`[binning] pt` is the one physical grid. Every SF and AntiSF is defined per bin of it, every bLep and Z region
is a bin of it, the W pT cells are its pairs with W1 in the harder or equal bin, and every NF group merges whole bins
of it. The bottom-response and tilt parameters are per bin.

The grid is only as configurable as the inputs: the histogram names contain the pT edges, and `genconfig` checks that
every referenced histogram exists in every file with every `Binning` edge on its axis. `sim_cali_master_v2` provides
20, 40, 60, 140, 400 GeV for every topology, and also 20, 50, 100, 150, 300 GeV for the simple Z+jets regions. Another
grid needs a new Postprocess production.

CDI values are taken from the CDI interval with the same edges. For the fit grid 20, 40, 60, 140, 400 GeV the
configured CDI files differ in these bins, which use the interval at the same position of the CDI grid, as in the
accepted calibration (`plot_tools/readCDI.py`):

| Flavour | Fit bin -> CDI bin (GeV) |
|---|---|
| b | identical |
| c | 140-400 -> 140-250 |
| l | 20-40 -> 20-50, 40-60 -> 50-100, 60-140 -> 100-150, 140-400 -> 150-300 |

Any other fit bin without an identical CDI interval is an error. The CDI uncertainty is the quadrature sum of the
statistical and all systematic components.

## Samples

Every topology section takes the same keys. An ordinary nominal is one source:

```ini
[zll_samples]
nominal = Zll_Z_jets_Sherpa
backgrounds = Zll_VBS, Zll_W_jets_Sherpa, Zll_ttbar, Zll_ZZ, Zll_WZ, Zll_single_top
data = Zll_data
```

Select a mapped nominal with both `yields` and `templates`. Select a mapped MC observation
with its exact `alternative` stem:

```ini
[zll_samples]
yields = Zll_Z_jets_Powheg_Pythia
templates = Zll_Z_jets_Sherpa
alternative = Zll_Z_jets_MadGraphShape_PowhegPythiaYield
backgrounds = Zll_VBS, Zll_W_jets_Sherpa, Zll_ttbar, Zll_ZZ, Zll_WZ, Zll_single_top
```

With `target = alt_mc`, the nominal above uses Sherpa conditional templates and the observation uses
MadGraph conditional templates. Both use Powheg+Pythia8 parent yields and the same backgrounds.
A mapped observation sums the mapped flavour templates and the corresponding background templates
inside each observed bin. This keeps the observation consistent with the physical parent
populations even for older Zll products with an independently scaled flavour-inclusive view.
For a collision-data fit use `data = Zll_data` in place of `alternative`.

The Sherpa-mix closure nominal `ttbar_nonallhad_SherpaSL_PPy8DL` is the materialised sum of Sherpa single-lepton
(700809/700810) and Powheg+Pythia8 dilepton (601230) ttbar, both with the corrected 2023 electron trigger. It is an
ordinary `nominal`: its dilepton part takes the same SFs and NFs as every ttbar template, as in a data fit, and its
truth is the efficiency of the whole sum (the PP8 dilepton part is common to both sides). This differs from the
historical split prescription, in which the PP8 dilepton part was a fixed background without fit factors and the truth
was the single-lepton ratio. For the developed `ttbar` closure (Sherpa mix -> PP8) both give the same conclusion
(chi2 of the fitted b and c SFs against their own truths 4.9/5.3 and 10.4/10.4 for 20 SFs each, fitted SFs within
0.34 sigma), while the W-probe b-jets contain 22-34 % dilepton events.

The same keys apply in `[ttbar_samples]`. For example, `yields = ttbar_nonallhad` and
`templates = ttbar_nonallhad_Herwig` select `ttbar_nonallhad_HerwigShape_PythiaYield` when the
input release has a valid product. The available Herwig inputs have unsupported ordered W cells.
An insufficient shape denominator makes the mapping fail with the physical cell in the error.

`genconfig` verifies the mapped product's provenance for both source roles and gives the required
`map-templates` command if a product is missing. See [Postprocess](../../Postprocess/README.md)
for the physical parent definitions and mapped statistical moments.
For ttbar, Postprocess can explicitly retain the yield-owner templates in
unsupported physical parents. The mapped ROOT record lists those parents.
The fit uses the same physical tagging-efficiency reference and accepts
the resulting partial variation through the same sample keys. GN2Flip requires compatible
Flip parents from both owners. The Powheg+Pythia8 Zll product supports GN2v01.

AntiSFs use the nominal fitted templates. Physical SF truth reads the unsplit PCBT parents of
the yield owners for both source roles, with the same backgrounds. This avoids assigning the
mapped child errors to the physical efficiency. The ratio is exactly one with zero ratio
uncertainty when both sides use identical yield owners. An effective pooled reference for
different generators can differ from each individual response population's truth.

## Regions

The fitted regions are built once from the settings. A subdivision replaces its PCBT parent by children inside the
same flavour x pT x PCBT parent: it adds observations, never SFs. Region and histogram names:

| Family | Region | Histogram (per flavour `_b`, `_c`, `_l`; data without) |
|---|---|---|
| bLep tagged | `B_ENHANCED_PASSPCBT<k>_<pt>` | `Electron_basic_final_HyPER_B_WAnti90_passPCBTWP<k>/jet_bLep_SV_mass_pt<lo>to<hi>_...` |
| bLep 65-0 D_b child | `B_ENHANCED_PASSPCBT65_<pt>__Db<L,M,H>` | `..._B_WMax2_lt_WP90_passPCBTWP65_Db<X>/jet_bLep_Db_pt...` in the ordinary source ROOT file |
| bLep 100-90 | `B_ENHANCED_FAILWP90_<pt>` or `B_ENHANCED_SPLIT_PCBT100_mLB_<a>_<b>_<pt>` | `..._passPCBTWP100/jet_bLep_SV_mass_pt<lo>to<hi>[_mLB_<a>to<b>]_...` |
| W pair | `CL_ENHANCED_PCBT<k1>_PCBT<k2>_<W1><W2>` | `Muon_basic_final_HyPER_B_PCBTWP<k1>_PCBTWP<k2>_<pair>/jet_bLep_SV_mass_ptW1_..._ptW2_..._...` |
| W raw-D_b child | `CL_ENHANCED_PCBT<k1>_PCBT<k2>_GN2<lt,ge>6_<W1>_<W2>` | `.../average_SV_mass_Wjets_HyPER_ptW1_..._ptW2_..._GN2_<lt,ge>6_...` |
| Z | `Zll_PASSPCBT<k>_<pt>`, `Zll_FAILWP90_<pt>` | `Zll_basic_final_<tagger>_passPCBTWP<k>/jet1_SV_mass_pt<lo>to<hi>_...` |
| Z CvsLight child | `Zll_SCORE_<interval>_C_<low,high>_t0p90_<pt>` | `.../jet1_SV_mass_pt<lo>to<hi>_C_<low,high>_t0p90_...` |
| Z D_b child | `Zll_HIER3_<RAW_HIGH, RAW_LOW_C_HIGH, RAW_LOW_C_LOW>_<pt>` | `ZllCalibrationJoint65/jet1_SV_mass_pt<lo>to<hi>_<child>` |

`<k>` is the upper working point of the interval (90 for 90-85, ..., 65 for 65-0, 100 for 100-90). Stored children and
fitted regions differ in one place: with a CvsLight split, the Z input stores 100-90 only as its two CvsLight
children, and the 100-90 region sums them (one inclusive bin in the developed model). The developed combined fit has
472 regions: 44 bLep, 380 W pairs and 48 Z.

The TREx sample `Type` is part of the likelihood: TREx repairs empty and negative bins of every non-SIGNAL MC sample.
The b templates of bLep and the light templates of Z+jets are SIGNAL, except in an unsplit 100-90 region.

## Parameters

| Kind | Name | Attached to |
|---|---|---|
| Physical SF | `SF<f>_pcbt<k>_<lo>_<hi>` | Every probe of flavour f, pT bin and tagged interval k, in every region; `SquaredSF<f>_...` for a W pair of two such probes |
| AntiSF | `AntiSF<f>_<population>_<lo>_<hi>` | The 100-90 probes of one response population: `blep`, `w1`, `w2`, `zll` |
| NF | `Norm_bLep_*`, `Norm_W_*`, `Ratio_W_1c_*`, `Norm_Zll_*`, `Ratio_Zll_*` | Yields of flavours or flavour pairs; their pT groups may be coarser than the SF grid |
| Conditional response | `RbZ`, `RbW`, `dZ`, `dW`, `Tmlb_lt` (+ dependent `bsub_*`) | Redistribution inside one parent; they change no SF |

An AntiSF keeps the probabilities of one population summed to one:

    AntiSF = (1 - sum_k eff_k SF_k) / eff_100-90

with the nominal efficiencies eff_k of that population's own fitted templates. Shared SFs do not share efficiencies:
bLep, W1, W2 and Z have their own coefficients. A W template counts once for its W1 jet and once for its W2 jet.

### W composition models

Attachments of the nine ordered W1/W2 flavour pairs (rows W1, columns W2) in each pT cell:

| `shared_lcl` | l | c | b |
|---|---|---|---|
| l | `Norm_W_lcl` | `Norm_W_lcl` | `Norm_W_lb` |
| c | `Norm_W_lcl` | none | `Norm_W_cb` |
| b | `Norm_W_bl` | `Norm_W_cb` | `Norm_W_bb` |

`Norm_W_lcl`, `Norm_W_lb` and `Norm_W_bl` are per pT cell (`Norm_W_lcl_<W1 lo>_<W1 hi>_<W2 lo>_<W2 hi>`).
`Norm_W_bb` and `Norm_W_cb` (cb and bc) are global and exist only when `bb`/`cb` are listed. cc has no NF.

`one_charm_ratio` replaces `Norm_W_lcl` by `Norm_W_recoPair_lead<W1>_sub<W2>` on ll, lc and cl, and multiplies lc and
cl by `Ratio_W_1c_c<lo>_<hi>`, grouped by the pT of the charm jet (W2 in lc, W1 in cl) in `charm_pt_bins`. The ratio
changes the one-charm yield relative to ll; it is not a yield-conserving migration. lb, bl, bb and cb are as in
`shared_lcl`.

### Z normalisation models

`independent_flavours`: `Norm_Zll_l`, `Norm_Zll_c`, `Norm_Zll_b`, each in its pT groups. `heavy_to_light_ratios`: one
rate `Norm_Zll_rate` on all flavours, times `Ratio_Zll_c_over_l` on charm and `Ratio_Zll_b_over_l` on bottom.

### Conditional responses

`[response.bottom_db]`: per pT bin, `RbZ` and `RbW` correct P(D_b < 3.5 | b, 65-0) and P(D_b < 6 | b, 65-0). With the
nominal bottom yields L, M, H of the bLep children (and of the W and Z children):

    bLep   L x RbZ,   M x [RbW (1 + L/M) - RbZ L/M],   H x [1 - (RbW - 1)(L + M)/H]
    Z      D_b < 3.5 children x RbZ dZ,   D_b >= 3.5 child x [1 - (RbZ dZ - 1) low/high]
    W      GN2lt6 x RbW dW,   GN2ge6 x [1 - (RbW dW - 1) lt/ge]   (65 x 100-90 pairs with a bottom 65-0 jet)

Each parent keeps its yield. A W pair with an empty lt or ge template keeps its MC split. `RbZ`, `RbW` are bounded to
0.3-3, `dZ`, `dW` to 0.5-1.5. In a ttbar fit `RbZ` acts on bLep only.

`[response.blep_mlb]`: `Tmlb_lt_<pt>` (0.5-1.5) tilts the light bLep 100-90 templates linearly over the m_lb children,
keeping their total yield.

## CDI and truth references

- `cdi` fixes an SF to the CDI (data only). `[plotting] reference = cdi` draws the CDI on its own bins and the
  100-90 reference. Supply `[cdi]` for fixed CDI scale factors or CDI plots. Fits with all
  SFs floating and MC-to-MC truth fits can generate without a CDI checkout.
- `truth` fixes an SF to the generator truth eff(alternative)/eff(nominal), with the efficiencies of all fitted probes
  of the topology pooled (bLep, W1 and W2 for ttbar; Z for zll; all for combined), rounded to six digits. The
  bLep 65–0 truth uses the SV parent of the three raw-score children. `plotsf` draws the same truth in
  `alt_mc` fits.
- There is no GN2Flip CDI: `zll_flip_CDI` uses `reference = none` for data; its MC-to-MC closure is drawn against the
  generator truth (`reference = truth`, the default for `alt_mc`).

## Execution and plotting

- `genconfig` writes `<output_root>/configs/config_<job>.config` and checks every input histogram, every `Binning`
  edge and the provenance of a mapped source before writing.
- `runfit --settings ...`: genconfig, `trex-fit.sh CONFIG h`, (alt_mc) `trexpseudodata --mode asimov`,
  `trex-fit.sh CONFIG w`, `trex-fit.sh CONFIG f`, then the acceptance check: Minuit status 0/1, EDM <= 1e-4,
  covQual 3, finite values and errors, no SF/NF/response factor at a bound, exactly the free NormFactors of the config
  floating and, with `mcstat_threshold = 0`, floating gammas. It writes `configs/ACCEPTED_RESULT` and
  `configs/ACCEPTANCE.json` (summary, config and settings sha256, MC-stat gammas at a bound). A zero exit status of
  TREx is not an accepted fit: TREx writes no result (and exits 0) when Minuit finds no minimum from its
  default start, which happens for most of these likelihoods; `runfit` then fits with the MC-stat gammas frozen
  (`StatOnly=TRUE`), keeps it as `Fits/<job>_seed.{root,txt}` and repeats the full fit from it
  (`FitResultsRootFile=`). A result with EDM > 1e-5 is refitted once from itself (`polish`, previous result kept as
  `Fits/<job>_start.*`) so that the covariance is evaluated at the minimum. Stages resume from `<output_root>/logs/`.
- `runfit --fitter native`: research cross-check; replaces the TREx fit by an exact likelihood clone, a native RooFit
  refit and an accepted result in the TREx format. Use a separate `--output-root`.
- `plotsf` refuses a missing or unaccepted fit result and propagates the fit covariance to the derived AntiSFs
  (tied intervals add their gradients, fixed SFs contribute nothing). Reference (CDI or truth) points are always inside
  the frame.
- The stored covariance of an ordinary fit is the TREx HESSE matrix; HESSE can misestimate single SF errors in the
  largest likelihoods (up to 17 % in a combined data fit, confirmed by profile scans). `runfit --profile-covariance`
  (or `python -m native_fit.profile_covariance --settings S` for an existing fit) writes
  `Fits/<job>_profile_covariance.json`: the exact-clone profile covariance of the SFs, NFs and responses (MC-stat
  gammas profiled) at the TREx minimum, refused if the two minima differ by more than 0.05 sigma. `[plotting]
  covariance` (`auto`: this file when it exists, else HESSE; `hesse`; `profile`) selects the covariance of `plotsf`,
  the AntiSFs, `plotnftruth`, `plotcorr`, `plotsfcompare` and `plotcorrcompare`; each writes `COVARIANCE_SOURCE.txt`.
  Postfit prediction bands (`plotdistributions fit`) always use the full saved covariance, gammas included.
- `plotsf`, `plotcorr` and `plotnftruth` read an existing fit. `plotdiagnostics` runs all three
  and accepts skip flags. The comparison commands `plotsfcompare` and `plotcorrcompare`
  take comma-separated settings files and resolve each fit using its own paths.
- `plotdistributions composition --settings S --output DIR` writes the input-level flavour composition of every
  fitted region (nominal MC templates, no fit): `composition.csv`, flavour fractions and yields per PCBT interval and
  child in each pT bin (bLep, Z+jets), ordered W flavour pairs per pT cell and PCBT pair, and the W-pair SV state.
  `plotdistributions templates` compares two sources on the fitted routes.
- `plotnftruth` writes figures and `normfactor_truth.csv` under the job's `NormFactorTruth/`.
  It reports fitted values and errors alongside fixed or Gaussian-constrained status. For data
  the reference is the nominal parameter value.
- In MC-to-MC fits, the bLep and direct W references are alternative-to-nominal primary-process
  event yields. Shared W factors use an effective pooled yield ratio. The Zll flavour rates
  use unsplit parent yields including the nominal backgrounds. The W factorised base uses ll
  and the Zll factorised base uses light. Each composition reference divides the summed
  alternative yield by the summed nominal yield after its corresponding base-rate correction.
- `RbZ` and `RbW` use ratios of the fitted-range bottom bLep conditional fractions.
  `dZ` and `dW` divide the receiving population's fraction ratio by the corresponding bLep ratio.
  The W reference pools eligible bottom-tagged cells. Reference errors use weighted template
  statistics and first-order propagation. Transfer and composition errors approximate distinct
  template inputs as independent, with a common rate shared within each rate group.
  The light m_lb tilt has no direct scalar generator reference.

## Limitations

- The software accepts `run2` and `run3` when the selected inputs contain all
  required physical parents and subdivisions. The maintained examples and
  developed calibration results use Run 3.
- The inputs fix the subdivisions: m_lb 0, 60, 100, 150, inf GeV; bLep D_b 3.5 and 6 (WAnti90 only); W raw D_b 6 for
  the two 65-0 x 100-90 orders; Z CvsLight 0.90 and Z D_b 3.5 (GN2v01 only). Other values fail.
- The Z Sherpa, MadGraph and background D_b children of 65-0 in the compatibility release come from an earlier joint pass.
  The full set of original `*_JOINT65.root` parents is unavailable. `FastFramesConfig/ZllCalibration.yml` books the joint parent
  `ZllCalibrationGN2NominalPtJointTruth` for every MC sample. To rebuild the children, run FastFrames on the Z MC
  samples with the current YAML, then `merge zll` and `make-inputs zll` for those sources. The simple Z fits do not use these children.
- The file named `Zll_Z_jets_MadGraphShape_PowhegPythiaYield_run3.root` in `sim_cali_master_v1` lacks
  a mapping record and differs numerically from the ordinary Powheg+Pythia8 source. `genconfig`
  rejects it as a mapped input. Use the verified product in `sim_cali_master_v2`.
  The Sherpa-mix nominal is fitted as one sample; a routing with a dilepton part free of fit factors is not modelled.
- The conditional-response factors conserve each parent but can become negative at extreme allowed
  parameter points. Check the fitted minimum and its uncertainty region when accepting a result.
- The simple direct GN2v01 Zll MC-to-MC comparison can place tight light SFs on their upper bounds.
  Treat a rejected boundary fit as a failed calibration measurement.
- Settings of earlier research models are kept unchanged in `legacy/` and `fullstat_run3/`; the parser does not read
  them.
