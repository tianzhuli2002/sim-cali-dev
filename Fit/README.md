# Simultaneous Calibration Config Generation

This package generates TRExFitter configs for GN2 simultaneous calibration.
The active interface is canonical and declarative: choose a fit target,
calibration profile, sample groups, and parameter policies. Generated manifests
are an audit/reproducibility artifact; plotting remains settings-driven unless
`[plotting] use_manifest = true` is explicitly requested.

## Environment

Use one clean shell:

```bash
cd /data/leet/FFTutorial/myanalysis-fastframes/Fit
source /cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase/user/atlasLocalSetup.sh
source setup.sh
```

Do not run a separate `asetup` before `setup.sh`; the script configures the
StatAnalysis/ROOT environment used for generation.

## Full Workflow (Two Shells)

Shell 1: config generation + ROOT-free tests

```bash
cd /data/leet/FFTutorial/myanalysis-fastframes/Fit
source /cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase/user/atlasLocalSetup.sh
source setup.sh

python -m unittest discover -s tests
python -m compileall -q src/config_tools src/plot_tools tests

genconfig --settings settings_combined.ini
genconfig --settings settings_ttbar_sl_alt.ini
genconfig --settings settings_zll_alt.ini
```

If PyROOT segfaults during shutdown after configs are written, use the
shutdown-safe wrapper instead of `genconfig`:

```bash
python scripts/genconfig_shutdown_safe.py --settings settings_combined.ini
python scripts/genconfig_shutdown_safe.py --settings settings_ttbar_sl_alt.ini
python scripts/genconfig_shutdown_safe.py --settings settings_zll_alt.ini
```

Shell 2: TRExFitter + plotting (fresh shell)

```bash
cd /data/leet/FFTutorial/myanalysis-fastframes/Fit
source condor_setup.sh
trex-fitter hwfdp trex-output-sim/configs_pcbt/config_PCBT_HyPER_zll_alt.config
```

Heavy (not recommended for smoke):

```bash
trex-fitter hwfdp trex-output-sim/configs_pcbt/config_PCBT_HyPER_all.config
trex-fitter hwfdp trex-output-sim/configs_pcbt/config_PCBT_HyPER_ttbar_sl_alt.config
```

Plotting (use repo venv after `condor_setup.sh` to avoid miniforge entrypoints):

```bash
cd /data/leet/FFTutorial/myanalysis-fastframes/Fit
source condor_setup.sh
source .venv/bin/activate
plotsf --settings settings_zll_alt.ini
plot_altMC_comp --settings settings_zll_alt.ini
```

Helper scripts (optional):

- `scripts/run_genconfig_smoke.sh` (set `FIT_SHUTDOWN_SAFE=1` to use the
  shutdown-safe wrapper)
- `scripts/run_zll_trex_smoke.sh`
- `scripts/run_zll_plot_smoke.sh`

## Common Failure Modes

- PyROOT finalization segfault after `genconfig`: configs/manifests are written;
  rerun with `scripts/genconfig_shutdown_safe.py`.
- `trex-fitter` not on `PATH`: re-source `condor_setup.sh` in a clean shell.
- `plotsf`/`plot_altMC_comp` resolve to miniforge: activate `.venv` after
  `condor_setup.sh` so the repo entrypoints win.
- Plotting fails with missing fit outputs: run `trex-fitter hwfdp` first.

## Supported Workflows

Active settings at the `Fit/` root:

- `settings_combined.ini`: real-data combined ttbar SL + Zll fit.
- `settings_ttbar_sl_alt.ini`: ttbar SL Herwig pseudo-data closure with nominal
  ttbar templates retained.
- `settings_zll_alt.ini`: Zll MadGraph pseudo-data closure with nominal Zll
  templates retained.
- `settings_all.ini`: canonical duplicate of `settings_combined.ini`.

Legacy `[defaults]`/`[special]` settings are archived under `legacy/settings/`
and are no longer parsed by active workflows.

## Canonical Settings Surface

```ini
[fit]
fit_name = all
target = data
profile = combined
alt_mc_source = none
reco_alg = HyPER
run_period = run2
config_file = sim_calib_fit_pt_binned.yaml

[paths]
input_dir = /path/to/root/files
config_dir = /path/to/trex-output/configs
fit_dir = /path/to/trex-output

[samples]
ttbar_sl = data,ttbar_nonallhad,W_jets,Z_jets,single_top
zll = Zll_data,Zll_Z_jets,Zll_VBS,Zll_Wjets_Sh,Zll_ttbar,Zll_WW,Zll_ZZ,Zll_WZ,Zll_stop

[parameters]
SF_b = float
SF_c = float
SF_l = fix_to_cdi
Norm_W = float
Norm_bLep = float
Norm_Zll_b = fix_to_truth
Norm_Zll_c = fix_to_truth
Norm_Zll_l = float
Norm_ttbarSL_b = off
Norm_ttbarSL_c = off
Norm_ttbarSL_l = off

[plotting]
plot_flavours = all
comparison = auto
show_cdi_uncertainty = true
output_format = pdf
use_manifest = false
```

Optional native ttbar SL category overrides:

```ini
[parameter_overrides]
Norm_bLep_l = fix_to_truth
Norm_bLep_c = constrain:0.05
Norm_W_light = fix_to_truth
Norm_W_cc = float
```

Overrides only target existing emitted categories: `Norm_bLep_b/c/l` and
`Norm_W_<ij>`. `Norm_W_light` expands to `ll`, `lc`, `cl`, `lb`, and `bl`.
No `Norm_ttbarSL_*` family is emitted.

Accepted fit values:

- `target = data|alt_mc|asimov`
- `profile = combined|ttbar_sl|zll`
- `alt_mc_source = none|auto|herwig|madgraph`

Accepted parameter policies:

- `float`
- `fix_to_cdi`
- `fix_to_truth`
- `off` for inapplicable NormFactor families
- `fix_to_constant:<value>` for low-level/debug NormFactor studies only
- `constrain` only where explicitly supported

## Physics Model

The simultaneous calibration shares `SF_b`, `SF_c`, and `SF_l` across configured
regions. Normalization factors are region-owned:

- ttbar SL electron b-enhanced region probes leptonic b jets with
  `Norm_bLep_f(pt)`.
- ttbar SL muon l/c-enhanced region probes W jets with `Norm_W_ij(pt1, pt2)`.
- Zll uses pT-binned `Norm_Zll_b/c/l(pt)` attached only to Zll samples.
- `Norm_ttbarSL_b/c/l(pt)` names are reserved for future ttbarSL-owned flavour
  norms. They are not emitted until the ttbarSL truth-yield definition is made
  explicit.

Alt-MC closure uses alternative MC as observed pseudo-data and keeps nominal MC
as the fitted template. Truth-like fixed SFs use generator truth for alt-MC
closure and CDI/reference values for data or Asimov fits. The same reference
rule is used for region-owned normalization factors; for Zll norms, CDI/reference
means a unit normalization.

## Generate And Audit

```bash
genconfig --settings settings_combined.ini
genconfig --settings settings_ttbar_sl_alt.ini
genconfig --settings settings_zll_alt.ini
```

Generated files:

```text
trex-output-sim/configs_pcbt/config_PCBT_<reco_alg>_<fit_name>.config
trex-output-sim/configs_pcbt/config_PCBT_<reco_alg>_<fit_name>.manifest.json
```

The manifest records fit target, calibration profile, alt-MC source, canonical
sample groups, observed samples, nominal templates, parameter policies, and
resolved references. Plot tools use settings by default. Set
`[plotting] use_manifest = true` to opt in to manifest sample-role lookup.

## Validation

```bash
python -m unittest discover -s tests
python -m compileall -q src/config_tools src/plot_tools tests
```

Config smoke tests use the environment above. If PyROOT segfaults only during
shutdown after writing configs, validate the written configs and manifests
directly.

## Maintenance Rules

- Do not add new public booleans for fit-generation modes.
- Add sample/source semantics in `fit_model.py` or `samples_utils.py`.
- Add SF/NormFactor semantics in `parameter_policy.py`.
- Keep `line_filler.py` focused on TREx rendering/orchestration.
- Do not silently change histogram paths, region names, selections, efficiency
  definitions, pT/WP semantics, CDI/truth resolution, or normalization meaning.
