# Fit configuration and TRExFitter workflow

The Fit directory contains the small, physical INI interface for the
simultaneous b/c/light calibration. FastFrames defines events and compact
parents; Postprocess projects those parents into the exact one-dimensional
histograms consumed here; Fit resolves the INI into a TRExFitter config.
Generated TREx text is an implementation product, not a second settings file.

## Example settings

The maintained fits are the seven files in `settings/data/` (collision data) and the same seven names in
`settings/mc-mc/` (alternative-MC pseudo-data); [settings/README.md](settings/README.md) gives their models,
sources and limitations. Superseded settings in the earlier syntax are kept unchanged in `settings/legacy/` and
`settings/fullstat_run3/`; the current parser does not read them.

```bash
cd Fit && source setup.sh
genconfig --settings settings/data/combined.ini --explain   # resolved model, no ROOT input read
genconfig --settings settings/data/combined.ini
genconfig --settings settings/mc-mc/combined.ini
python -m native_fit.run --settings settings/data/combined.ini
genconfig --settings settings/mc-mc/zll_CDI.ini --fit-plot
```

## Environment and commands

For fits, source `setup.sh` from `Fit/` to load the pinned StatAnalysis release
and install the Fit package. The TREx wrapper uses the active ROOT and TRExFitter.

Generate one model (the INI contains its Postprocess and output paths):

```bash
genconfig --settings settings/data/combined.ini --dry-run
genconfig --settings settings/data/combined.ini
```

Run TREx through the repository wrapper:

```bash
./trex-fit.sh <generated-config> h
./trex-fit.sh <generated-config> w
./trex-fit.sh <generated-config> f
```

The wrapper uses the already-active `trex-fitter`/ROOT installation and prints
its executable paths and ROOT version; it never silently switches to a
StatAnalysis release. `plotsf --settings settings/data/combined.ini` and
`plotcorr` are the September plotting tools; `plotnftruth` (and so
`plotdiagnostics`) does not know the bottom-response parameter names.

The developed combined fit uses `native_fit.run`. The NumPy likelihood clone
initialises the RooFit refit and supplies the profiled covariance. The generated
TREx configuration supplies the external Gaussian constraints.

## The settings interface

Every INI is self-contained. Relative paths are resolved relative to the INI
itself. Sections, in the order used by the examples:

| Section | Content |
|---|---|
| `[fit]` | `name`, `target` (`data`, `alt_mc`), `topology` (`ttbar`, `zll`, `combined`), `reco = HyPER`, `run_period`, `mcstat_threshold` |
| `[paths]` | `postprocess_root` (holds `splitByPt/`), `output_root` |
| `[binning]` | `pt`, a single grid of physical jet pT edges in GeV for all included topologies |
| `[ttbar_samples]`, `[zll_samples]` | `nominal`, `backgrounds`, and `data` (data) or `alternative` (alt_mc); Z `yields` + `templates` select a shape x yield nominal |
| `[scale_factors]` | `b`, `c`, `l` policies |
| `[ttbar]` | `blep_sv_merged` (tagged bLep parents with one SV bin) |
| `[zll]` | `tagger` (`GN2v01`, `GN2Flip`), `untagged_inclusive`, `tight_sv_mass`, `sv_mass_edges` |
| `[regions]` | `blep_selection = WAnti90` |
| `[normalisation.blep]`, `[normalisation.wprobe]`, `[normalisation.zll]` | rate policies and their pT groups |
| `[region_split.*]` | `blep_mlb`, `wprobe_raw_gn2`, `zll_cvslight`, `zll_tight` |
| `[bottom_subinterval]` | bottom D_b response inside 65-0 and the light m_lb tilt |
| `[cdi]` | CDI directory, the b/c/l files, `bin_mapping = ordered` |

The examples write to `Fit/trex-output-sim/<data|mc-mc>/<name>/` (`configs/` and
`trex-output/`); genconfig refuses another `output_root` for them and refuses to
write into a fit directory that already holds a fit result.

### Policies

Scale factors and rates take:

* `float`: fit the parameter;
* `cdi`: the CDI value in a data fit (scale factors only);
* `truth`: the alternative/nominal generator truth in an `alt_mc` fit;
* `fixed` or `fixed:<value>`: held constant at 1 or at the value;
* `gaussian:<percent>%`: float with a relative Gaussian constraint (TREx `Tau = 1/sigma`).

### Normalisations

* `[normalisation.blep]`: `bottom`, `charm`, `light` with `*_pt_bins` groups of the SF pT grid.
* `[normalisation.wprobe]`: `model = shared_lcl` has one `Norm_W_lcl` (ll, lc, cl), one `Norm_W_lb` and one
  `Norm_W_bl` per ordered W1/W2 pT pair; `bb` and `cb` add the global `Norm_W_bb` and `Norm_W_cb` (cb and bc).
* `[normalisation.zll]`: `model = independent_flavours` has one `Norm_Zll_{b,c,l}` per pT bin.

Use `genconfig --postprocess-root /path/to/release --settings ...` to choose another
input location with the same source identities. For a different pT grid, configure
the matching production grid in Postprocess and rebuild the templates. All edges
must be available on the parent axes, and preprojected inputs can only supply
their stored intervals. The default NF groups inherit the physical grid. An
explicit NF grouping must span the grid and merge whole physical bins.

### Region splits and Z binning

* `[region_split.blep_mlb] edges = 0, 60, 100, 150, inf`: the untagged (100-90) bLep regions in m_lb.
* `[region_split.wprobe_raw_gn2] threshold = 6`: the 65 x 100-90 and 100-90 x 65 W pairs split at raw D_b 6.
* `[region_split.zll_cvslight]`: the listed Z PCBT parents split at CvsLight `threshold`.
* `[region_split.zll_tight] raw_gn2_threshold = 3.5`: the Z 65-0 HIER3 children (needs all five CvsLight parents).
* `[zll] untagged_inclusive = true` combines the stored 100–90 CvsLight children and uses one inclusive bin.
* `[zll] tight_sv_mass = false` uses one bin for each of the three tight conditional categories.
* `[zll] sv_mass_edges`: SV-mass edges [MeV] of the unsplit Z regions, starting with the no-SV bin `-1000, 0`;
  the simple references use `-1000, 0, 2000, 6000` in every PCBT interval. Every edge must exist in the input histogram.

### Bottom response

```ini
[bottom_subinterval]
response = float
z_transfer = gaussian:5%     # combined fits only
w_transfer = fixed
blep_light_mlb_tilt = float
```

The bLep 65-0 regions become three raw-D_b children; `RbZ_p` and `RbW_p` move bottom yield between the D_b
sub-intervals of 65-0 in bLep, the W 65 x 100-90 pairs and (combined) the Z HIER3 children, without changing any
tagged SF. The section needs the bLep regions, so it is not defined for a Z-only fit.

## Selected distribution plots

From `Fit/`, after `source setup.sh`, select exact regions from a generated
configuration. Draw prefit and postfit distributions using the workspace and
the saved result of the same job. Add `--pseudo-data` for a generator comparison.

```bash
python -m plot_tools.distributions fit --config "$config" \
  --workspace "$workspace" --result "$result" --output "$figures" \
  --region B_ENHANCED_PASSPCBT90_20_40 \
  --region CL_ENHANCED_PCBT65_PCBT100_GN2lt6_40_60_40_60 \
  --region Zll_SCORE_100_90_INCL_20_40
```

The workspace supplies observed counts and per-sample predictions. The
postfit band uses the saved RooFit covariance, including parameter
correlations. The prefit band includes constrained parameters and MC
statistics. The display combines fitted samples by truth flavour or ordered
W1/W2 flavour pair. Background sources already combined in a fitted sample
enter that sample's component.

The same renderer can show exact Postprocess source templates. For example,
use the generated three-bin MC-to-MC `zll_CDI` configuration and its input
release to compare one tight interval by truth flavour.

```bash
python -m plot_tools.distributions templates --config "$zll_cdi_config" \
  --region Zll_PASSPCBT65_20_40 --output "$figures" \
  --nominal "$release/splitByPt/Zll_Z_jets_SherpaShape_MadGraphYield_run3.root" \
  --alternative "$release/splitByPt/Zll_Z_jets_MadGraph_run3.root" \
  --nominal-label "Sherpa shapes × MadGraph yields" \
  --alternative-label "MadGraph+Pythia8"
```

Each comparison writes visible-bin yields and unit-normalised shapes in PNG
and PDF. The shape errors include the effect of the normalisation integral.
The points and band show each source's marginal statistical errors. The ratio
does not combine them into an uncertainty on their difference. Inputs outside
the plotted range are reported on the command line, and bins with a
non-positive nominal yield have no ratio point. Figures are written below
`prefit/`, `postfit/` and `comparisons/` in the specified output directory.
