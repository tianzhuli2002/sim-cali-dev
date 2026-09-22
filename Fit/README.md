# Fit configuration and TRExFitter workflow

The Fit directory contains the small, physical INI interface for the
simultaneous b/c/light calibration. FastFrames defines events and compact
parents; Postprocess projects those parents into the exact one-dimensional
histograms consumed here; Fit resolves the INI into a TRExFitter config.
Generated TREx text is an implementation product, not a second settings file.

## Environment and commands

`setup.sh` is an optional helper for Python/config-generation environments.
The TREx execution wrapper deliberately does **not** source it and does not run
`setupATLAS`, `asetup`, or StatAnalysis setup. Before a real TREx run, activate
the intended local ROOT/TREx environment yourself and verify it explicitly:

```bash
cd /home/leet/FF/sim_cali_test/Fit
command -v trex-fitter
readlink -f "$(command -v trex-fitter)"
command -v root
command -v root-config
root-config --version
echo "ROOTSYS=${ROOTSYS:-<unset>}"
```

Generate one model (the INI contains its Postprocess and output paths):

```bash
genconfig --settings settings_combined.ini --dry-run
genconfig --settings settings_combined.ini
```

Run TREx through the repository wrapper:

```bash
./trex-fit.sh <generated-config> h
./trex-fit.sh <generated-config> w
./trex-fit.sh <generated-config> f
```

Useful post-fit commands are:

```bash
plotsf --settings settings_combined.ini
plotcorr --settings settings_combined.ini
plotdiagnostics --settings settings_combined_alt.ini
plotnftruth --settings settings_combined_alt.ini
plotsfcompare --settings settings_combined.ini,settings_combined_alt.ini
plotcorrcompare --settings settings_combined.ini,settings_combined_alt.ini
```

`plotdiagnostics` runs the configured scale-factor and correlation suite and
adds normalisation-factor truth closure for `target = alt_mc`.

`genconfigalt --fit-plot` uses the same `Fit/trex-fit.sh` entry point for every
TREx stage (`h`, `w`, and `f`) as the manual commands above. The wrapper uses
the already-active `trex-fitter`/ROOT installation and prints its executable
paths and ROOT version; it never silently switches to a StatAnalysis release.

## The settings interface

The primary data settings are:

```text
settings_ttbar_sl.ini
settings_zll.ini
settings_combined.ini
```

Available alternative-MC closure settings in the repository root are:

```text
settings_ttbar_sl_alt_base.ini
settings_ttbar_sl_alt_charm_factorised.ini
settings_ttbar_sl_alt_WAnti90_NFb2bin_charm_factorised.ini
settings_zll_alt.ini
settings_zll_alt_cvslight.ini
settings_zll_alt_factorised.ini
settings_zll_alt_factorised_cvslight_90.ini
settings_zll_alt_factorised_cvslight_908577.ini
settings_combined_alt.ini
```

These closure files are available choices; factorised and score-split variants
are selected explicitly for a study and are not silently promoted to primary
defaults. The full-statistics matrix settings are in `Fit/settings/fullstat_run3/`
and use descriptive filenames; `Fit/settings/fullstat_run3/README.md` summarises
the change represented by each file relative to its baseline.
Additional root study variants include `settings_ttbar_sl_alt_charm_factorised.ini`,
`settings_ttbar_sl_alt_WAnti90_NFb2bin_charm_factorised.ini`,
`settings_zll_factorised.ini`, `settings_zll_alt_factorised.ini`,
`settings_zll_alt_factorised_cvslight_90.ini`, and
`settings_zll_alt_factorised_cvslight_908577.ini`. The full-statistics study
outputs live under `Postprocess/diagnostics_output/fullstat_run3/`.

Legacy settings remain under `Fit/settings/legacy/` and are not part of the
primary interface.

Every maintained INI is self-contained. Relative paths are resolved relative
to the INI itself; no `SIM_CALI_POSTPROCESS_ROOT` environment variable is
needed. The essential path and plotting sections are:

```ini
[paths]
postprocess_root = /data/leet/FFTutorial/sim_cali_postprocess_30_7
output_root = trex-output-sim-combined

[cdi]
base_dir = comb_CDI/CalibrationResults/analyses/2026-03-RUN3-MC23-official
b_file = bjets/...
c_file = cjets/...
l_file = ljets/...
bin_mapping = ordered

[plotting]
reference = auto
formats = pdf, png
flavours = all
show_reference_uncertainty = true
correlation_profile = standard
correlation_annotation_threshold = 0.30
```

`postprocess_root` supplies `all/` and `splitByPt/`; `output_root` supplies the
generated `configs/`, TREx output and plots. `--postprocess-root` is available
as an explicit temporary command-line override, but is not required.

CDI file paths are explicit and are resolved relative to the INI when they are
relative. The maintained bin mapping is `ordered`; other mapping strategies
remain available only where a focused development caller requires them.

### Scale-factor policies

The strict scale-factor grammar is:

* `float` — fit the scale factor;
* `cdi` — use the CDI reference in a data fit;
* `truth` — use the alternative/nominal generator truth in an `alt_mc` closure;
* `fixed:<value>` — use an explicit finite value;
* `gaussian:<percent>%` — float with a relative Gaussian constraint.

For example, `gaussian:5%` means a 5% relative width,
`sigma_relative = 0.05`, and an internal TREx `Tau = 1 / 0.05 = 20`.
Tau is never entered directly in the INI.

### Physical normalisations

Use the namespaced sections `[normalisation.blep]`,
`[normalisation.wprobe]`, and `[normalisation.zll]`.

The bLep section always contains 10 physical factors:

* two bottom factors in pT `[20, 140, 400]`;
* four charm factors in `[20, 40, 60, 140, 400]`, with the nominal 5% prior;
* four light factors in `[20, 40, 60, 140, 400]`.

The two W models are selected with `[normalisation.wprobe]`:

* `shared_ll_lc_cl` has 30 factors: one shared `ll/lc/cl` factor, one `lb`
  factor and one `bl` factor for each of the 10 ordered W1/W2 pT cells;
* `factorised_one_charm` has 33 factors: 10 reconstructed-pair bases, three
  one-charm ratios grouped by charm pT, and 20 direct `lb/bl` factors.

Each physical family has an optional `ParameterSetting`; omitted keys retain
the historical all-floating model. For example:

```ini
[normalisation.wprobe]
model = factorised_one_charm
pair = float
one_charm = gaussian:20%
lb = float
bl = float
pt_bins = [20, 40, 60, 140, 400]
charm_pt_bins = [20, 40, 140, 400]
```

Optional heavy-composition study factors are disabled by default. Enable only
the requested ordered pairs and give them one explicit policy:

```ini
[normalisation.wprobe]
extra_pairs = cc,bc,cb,bb
extra_pair = gaussian:20%
```

These factors do not change the two-probe tagging attachments. The shared
nominal AntiSF population can be inspected without changing the fit model:

```bash
PYTHONPATH=src python -m config_tools.antisf_diagnostics \
  --settings settings_ttbar_sl.ini \
  --output /tmp/antisf_provenance
```

The two Zll models are selected with `[normalisation.zll]`:

* `independent_flavours` has four direct light, four direct charm and four
  direct bottom factors;
* `factorised_to_light` has four light/common-rate bases, two charm/light
  ratios and three bottom/light ratios.

Independent and factorised policies name the actual primitive parameters:

```ini
[normalisation.zll]
model = independent_flavours
light = float
charm = gaussian:5%
bottom = gaussian:10%

[normalisation.zll]
model = factorised_to_light
rate = float
c_over_l = gaussian:10%
b_over_l = gaussian:20%
```

The pT-bin keys remain `light_pt_bins`, `charm_pt_bins`, and
`bottom_pt_bins` for both models.

These counts describe physical composition/rate factors, not every internal
TREx NormFactor-like object. Score children inherit their parent factors and
never receive independent composition parameters.

## Regions and split features

The nominal bLep selection is configured explicitly:

```ini
[regions]
blep_selection = WAnti90
```

The exclusive 100–90 PCBT interval is called **untagged** in the user-facing
interface. Its ROOT input remains the established `passPCBTWP100` interval.

The four maintained split sections are:

```ini
[region_split.blep_untagged_mlb]
enabled = true
variable = mLB
edges = [0, 60, 100, 150]
overflow = last

[region_split.wprobe_raw_gn2]
enabled = true
parents = 65x100, 100x65, 65x90, 90x65
threshold = 6

[region_split.wprobe_charm]
enabled = false

[region_split.zll_c_vs_light]
enabled = false
```

Zll has one physical response-coordinate switch:

```ini
[zll]
tagger = GN2Flip       ; or GN2v01 for direct nominal-GN2 calibration
```

`GN2Flip` selects the GN2Flip PCBT rank and `GN2v01` selects the nominal
GN2v01 PCBT rank.  Both use the same six exclusive intervals (`100-90`,
`90-85`, `85-77`, `77-70`, `70-65`, `65-0`) and the same global SF semantics;
the physical rank, not an auxiliary child, determines the SF coordinate.
Standalone Zll settings use the native pT grid (`20-50`, `50-100`,
`100-150`, `150-300` GeV).  Combined settings use the common grid
(`20-40`, `40-60`, `60-140`, `140-400` GeV).  Score/raw split pT restrictions
must be exact members of the active grid; mixed or non-grid intervals fail
validation.

The Zll auxiliary split sections are independent replacement choices:

```ini
[region_split.zll_c_vs_light]
enabled = true
parents = 90-85,85-77
pt_bins = [(20, 40), (40, 60), (60, 140), (140, 400)]
threshold = 0.88
invalid = separate

[region_split.zll_65wp_raw_gn2]
enabled = true
parents = 65-0
pt_bins = [(20, 40), (40, 60), (60, 140), (140, 400)]
threshold = 3.5
invalid = separate
```

The c-vs-light score is always the nominal-GN2v01
`p_c/(p_c+p_u+p_tau)` score, including inside a GN2Flip physical parent.
The PCBT65 split uses the canonical continuous nominal-GN2v01 signed raw
b-discriminant (`jet_Zll_probe_GN2_b_discriminant`); larger values are more
b-like and 3.5 must be an exact stored axis edge.  Children are named
`GN2lt3p5`, `GN2ge3p5` and (when required) `GN2invalid3p5`.  Fit keeps the
unsplit parent in the ROOT superset but routes either the parent or its
explicit children, never both.  Enabling overlapping replacement splits for
one physical parent is rejected with a configuration error.

The mLB children are `0–60`, `60–100`, `100–150`, and `150–inf`. The raw-GN2
children are `raw_gn2 < 6` and `raw_gn2 >= 6` on the PCBT65 side. D1c and Zll
c-vs-light children are `low`, `high`, and explicit `invalid` when enabled.
All splits are exhaustive projection features and close in Sumw/Sumw2. D1c
and c-vs-light thresholds are implemented capabilities, not nominal physics
choices; the maintained settings leave both disabled until full-statistics
diagnostics justify a threshold.

The W-probe score interface can select one already-produced score
variant without replacing the ordinary parent globally:

```ini
[region_split.wprobe_charm]
enabled = true
score = d1c_max
variant = binary_t0p70
mode = binary
parents = 100x90
edges = [0.70]
invalid = separate
```

The supported score tokens are `d1c_max`, `exact1c`, `exact1c_vs_ll`, and the
ordered `ordered_c_vs_light` mode.  Binary and multi-bin variants consume the
corresponding scalar score children; ordered mode consumes `LL`, `LH`, `HL`,
`HH`, and `invalid`.  Score edges must be exact boundaries of the FastFrames
0.025 W-probe axis.  The legacy `[region_split.wprobe_d1c]` section remains a
binary `d1c_max` interface.  Postprocess produces a superset (ordinary,
raw-GN2, and requested score children); Fit only routes the explicit selected
parents, so changing this section does not require new FastFrames output.

The Zll production tagger is stated once:

```ini
[zll]
tagger = GN2Flip
```

GN2v01 probabilities and c-vs-light are auxiliary diagnostics only.

## Plotting policy

`reference = auto` resolves to CDI for data and truth for alternative-MC
closure. It may be set explicitly to `cdi`, `truth`, or `none` subject to the
fit target. `formats` accepts `pdf`, `png`, or both. Correlation plots use the
configured `compact`, `standard`, or `full` profile and annotation threshold;
CLI flags override those values for one invocation.

`plotsf` shows tagged SFs and the derived untagged 100–90 AntiSF. `plotsfcompare`
also writes pointwise uncertainty tables and exact-bin uncertainty ratios.
`plotcorrcompare` compares common physical parameter names and writes the
largest correlation changes without aligning matrices by position. `plotnftruth`
accepts `--plot-types default,overview,comparison,delta,pull,physical,all`;
`default` is the concise overview/family suite. `plotcorr` is the correlation
command name (not the historical `plotcorrelation`).

## Validation

The cheap source-only regression is:

```bash
cd /home/leet/FF/sim_cali_test
./tests/run_nominal_regression.sh
```

It checks syntax, maintained contract tests, configuration ownership and model
presentation policy. The real-data FastFrames/Postprocess validation and the
sideways physics diagnostics are documented in `../Postprocess/README.md`.
