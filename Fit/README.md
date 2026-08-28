# Fit configuration and TRExFitter workflow

This directory generates the TRExFitter model for the simultaneous calibration.
The maintained settings describe physical choices; generated TREx parameter names
are an implementation detail.

## Environment

Always initialise the Fit environment from this directory:

```bash
cd /home/leet/FF/sim_cali_test/Fit
source setup.sh
```

`setup.sh` initialises the ATLAS/ROOT environment and the local editable Python
package. Do not separately activate `.venv` or reinstall the package.

Generate and inspect a config with:

```bash
genconfig --settings settings_ttbar_sl.ini
genconfig --settings settings_zll_factorised.ini --dry-run
```

Run TRExFitter through the repository wrapper:

```bash
./trex-fit.sh trex-output-sim-ttbar_sl/configs_pcbt/config_SIM_CAL_GN2v01_PCBT_HyPER_ttbar_sl_WAnti90.config hwf
```

Plot an existing fit with the command appropriate to the diagnostic, for example:

```bash
plotsf --settings settings_ttbar_sl.ini
plotnftruth --settings settings_zll_alt_factorised.ini
plotcorrelation --settings settings_zll_alt_factorised.ini
```

Repository defaults resolve the Postprocess root and normal config/output
directories. Add `[paths]` only for a deliberate explicit override.

## Human settings

> Settings are named after physical quantities, not the mathematical
> parameterisation used by a selected model.

Use names such as `light_pt_bins`, `charm_pt_bins`, `bottom_pt_bins`, and
`pair_pt_bins`. Do not configure generated quantities such as `c_over_l`,
`one_charm`, or `Norm_Zll_*`.

Unknown sections, unknown keys, obsolete syntax, irrelevant topology sections,
missing model inputs, and incompatible pT edges are errors. pT intervals use
`[low, high)` semantics and are configured by a strictly increasing finite edge
list, for example `[20, 40, 60, 140, 400]`.

Scale-factor policies have one strict grammar:

- `float`: fit the SF.
- `truth`: fix to the alternative/nominal generator truth in an alternative-MC
  closure fit.
- `reference`: fix to the CDI reference in a data fit.
- `fixed:<value>`: fix to an explicit finite value.
- `gaussian:<percent>%`: float with that relative Gaussian constraint, for
  example `gaussian:5%`.

The reference type must match the fit target; generator truth is not accepted in
a data fit and CDI reference fixing is not accepted in an alternative-MC closure.

### Minimal ttbar single-lepton model

```ini
[fit]
name = ttbar_sl_WAnti90
target = data
topology = ttbar_sl
reco = HyPER
run_period = run3

[ttbar_samples]
nominal = ttbar_nonallhad
alternative = ttbar_nonallhad_Herwig
backgrounds = W_jets_Sherpa,Z_jets_Sherpa,single_top,diboson
data = data

[scale_factors]
b = float
c = float
l = reference

[blep_regions]
selection = WAnti90
electron_100_mlb = four_bin

[blep_norms]
bottom = float
bottom_pt_bins = [20, 140, 400]
charm = gaussian:5%
charm_pt_bins = [20, 40, 60, 140, 400]
light = float
light_pt_bins = [20, 40, 60, 140, 400]

[wprobe_regions]
gn2_pairs = ["65x100", "100x65", "65x90", "90x65"]

[wprobe_norms]
model = lcl_shared
pair_pt_bins = [20, 40, 60, 140, 400]
```

The bLep model is canonical: bottom uses the closure-motivated
`[20, 140, 400]` grouping, charm keeps the current 5% relative constraint, and
the physical charm/light bins retain their established common-grid behaviour.

The two supported W-probe models are:

- `lcl_shared`: the established `ll/lc/cl` shared normalisation structure;
  `lb` and `bl` retain their independent direct normalisations.
- `charm_factorised`: `ll` is the W base and `lc/cl` are the base multiplied by
  a one-charm factor at the granularity set by `charm_pt_bins`; `lb` and `bl`
  retain their independent direct normalisations.

`charm_factorised` therefore adds only:

```ini
[wprobe_norms]
model = charm_factorised
pair_pt_bins = [20, 40, 60, 140, 400]
charm_pt_bins = [20, 40, 140, 400]
```

W1 is the higher-pT W candidate, W2 the lower-pT candidate, and equal-pT ties
retain the first HyPER index. Ordered-pair semantics are unchanged.

### Minimal Zll independent model

```ini
[fit]
name = zll
target = data
topology = zll
reco = HyPER
run_period = run3

[zll]
tagger = GN2Flip

[zll_samples]
nominal = Zll_Z_jets_Sherpa
alternative = Zll_Z_jets_MadGraph
backgrounds = Zll_VBS,Zll_W_jets_Sherpa,Zll_ttbar,Zll_ZZ,Zll_WZ,Zll_single_top
data = Zll_data

[scale_factors]
b = reference
c = reference
l = float

[zll_norms]
model = independent
light_pt_bins = [20, 50, 100, 150, 300]
charm_pt_bins = [20, 50, 100, 150, 300]
bottom_pt_bins = [20, 50, 100, 150, 300]
```

`independent` generates direct light, charm, and bottom normalisations from
those three physical bin definitions. The historical independent model has one
direct factor per flavour in each of the four Zll pT bins.

### Minimal Zll factorised model

The factorised comparison changes only the model selector:

```ini
[zll_norms]
model = factorised
light_pt_bins = [20, 50, 100, 150, 300]
charm_pt_bins = [20, 50, 300]
bottom_pt_bins = [20, 50, 100, 300]
```

Here `charm_pt_bins` and `bottom_pt_bins` still mean physical charm and bottom
binning, but the selected factorised model deliberately uses coarser ratio
groupings than the independent direct-flavour model. Consistent vocabulary does
not require identical numerical edges between models. The light bins define the
base rate; the charm and bottom bins define their factorisation granularity
relative to light. Internal TREx names may contain `rate` or `Ratio`, but these
are never human activation settings. No Zll process receives an independent
process normalisation: all members of an attached flavour block inherit that
flavour-block model.

## Score splits

FastFrames produces compact multidimensional parents and Postprocess makes
exhaustive non-overlapping projections. Fit consumes only the projected
children. This architecture must not be replaced by static child-region
production.

The maintained score definitions are:

```text
plight = pu + ptau
c_vs_light = pc / (pc + pu + ptau)
W event D1c = max(W1 c_vs_light, W2 c_vs_light)
```

Temporary exact-edge structural settings live under `settings/validation/`.
Their `0.50` edge is a structural test only and is not a selected physics
threshold. Invalid children remain explicit until full-statistics Sumw, Sumw2,
and entry counts show that they are impossible.

## Truth and diagnostics

bLep closure uses the `electron_blep` truth domain. W-probe closure uses
`muon_wprobe`; `global_ttbar` remains available only for genuinely global ttbar
comparisons. Zll normalisation truth is always the full alternative/nominal
ratio of the complete attached flavour block, including every background to
which that factor is attached. It is not a Z+jets-only definition.

Factorised diagnostics report both primitive fitted factors and reconstructed
physical normalisations. Product uncertainties include the full fitted
base–factor covariance.

## Canonical settings

The root of `Fit/` contains only the maintained production settings:

- standard and alternative-MC ttbar;
- the clean W `charm_factorised` comparison;
- standard and alternative-MC Zll, each with `independent` and `factorised`;
- standard and alternative-MC combined fits.

Superseded one-off studies are kept outside the active settings surface under
`settings/legacy/`. They are historical inputs, not accepted compatibility
syntax.

Validate every maintained setting and run the tests with:

```bash
python -m config_tools.settings_cli validate --all
PYTHONPATH=src:.. MPLCONFIGDIR=/tmp/matplotlib \
python -m unittest discover -s tests -p 'test_*.py' -v
```
