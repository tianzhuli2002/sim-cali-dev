# MODES_CHEATSHEET

Copy-paste settings blocks for common workflows.

How to use:
1. Start from a working settings file (for example `settings_LCali_perflavournorm_pt.ini`).
2. Replace only the `[special]` block with one block below.
3. Adjust `[defaults]` (`fit_name`, `samples`, `config_file`, `zll_fake_data_file`) if needed.
4. Run: `genconfig --settings <your_settings.ini>`.

## Global Notes

- `zjets_only_unified_mode = true`:
  - Uses unified sample naming in generated config (`Zll_b_jets*`, `Zll_c_jets*`, `Zll_light_jets*`).
- `truth_zjets_only = true`:
  - Truth SF / truth norm calculations use Z+jets nominal/alt only.
- Keep one normalization strategy active at a time.

---

## Mode A: Baseline LCali (Simple, Stable)

```ini
[special]
split = true
doEffPlot = false
doPCBT = true

truth_zjets_only = true
zjets_only_unified_mode = true

# normalization strategy: none (global/default behavior)
per_flavor_norm = false
per_flavor_norm_wp = false
per_flavor_norm_ptbins = false
use_flavour_fraction_model = false
per_flavor_flavfrac_ptbins = false

fix_SFbc_to_truth = false
float_light_norm_factors = false

merge_SFl_65_70_PCBT = true
use_sfl65_from_7065 = true

isRun2 = true
fitHerwig = false
fitMadGraph = false
fitAsimov = false
noGlobalNorm = false
fitLCali = true
```

---

## Mode B: Per-Flavour Norms Per pT Bin (Most Common for your flow)

```ini
[special]
split = true
doEffPlot = false
doPCBT = true

truth_zjets_only = true
zjets_only_unified_mode = true

# normalization strategy: per_flavor_ptbin
per_flavor_norm = false
per_flavor_norm_wp = false
per_flavor_norm_ptbins = true

# disable flav-fraction modes
use_flavour_fraction_model = false
per_flavor_flavfrac_ptbins = false

fix_SFbc_to_truth = true
float_light_norm_factors = true

merge_SFl_65_70_PCBT = true
use_sfl65_from_7065 = true

isRun2 = true
fitHerwig = false
fitMadGraph = false
fitAsimov = false
noGlobalNorm = false
fitLCali = true
```

---

## Mode C: Per-Flavour Norms Per WP

```ini
[special]
split = true
doPCBT = true

truth_zjets_only = true
zjets_only_unified_mode = true

per_flavor_norm = false
per_flavor_norm_wp = true
per_flavor_norm_ptbins = false

use_flavour_fraction_model = false
per_flavor_flavfrac_ptbins = false

fix_SFbc_to_truth = true
float_light_norm_factors = false

merge_SFl_65_70_PCBT = false

isRun2 = true
fitLCali = true
```

---

## Mode D: Flavour-Fraction Model (Global)

```ini
[special]
split = true
doPCBT = true

truth_zjets_only = true
zjets_only_unified_mode = true

# normalization strategy: flavfrac_global
per_flavor_norm = true
per_flavor_norm_wp = false
per_flavor_norm_ptbins = false

use_flavour_fraction_model = true
per_flavor_flavfrac_ptbins = false
flavfrac_only_global = false
flavfrac_sum_sigma = 0.05

fix_SFbc_to_truth = true
float_light_norm_factors = false

merge_SFl_65_70_PCBT = true

isRun2 = true
fitLCali = true
```

---

## Mode E: Flavour-Fraction Model Per pT Bin

```ini
[special]
split = true
doPCBT = true

truth_zjets_only = true
zjets_only_unified_mode = true

# normalization strategy: flavfrac_ptbin
per_flavor_norm = false
per_flavor_norm_wp = false
per_flavor_norm_ptbins = false

use_flavour_fraction_model = true
per_flavor_flavfrac_ptbins = true
flavfrac_only_global = false
flavfrac_sum_sigma = 0.05

fix_SFbc_to_truth = true
float_light_norm_factors = false

merge_SFl_65_70_PCBT = true

isRun2 = true
fitLCali = true
```

---

## Mode F: Closure Stress Test (b/c fixed to truth, light free)

```ini
[special]
split = true
doPCBT = true

truth_zjets_only = true
zjets_only_unified_mode = true

per_flavor_norm = false
per_flavor_norm_wp = false
per_flavor_norm_ptbins = true
use_flavour_fraction_model = false
per_flavor_flavfrac_ptbins = false

fix_SFbc_to_truth = true
float_light_norm_factors = true

# useful to reduce instability
merge_SFl_65_70_PCBT = true
use_sfl65_from_7065 = true

isRun2 = true
fitLCali = true
```

---

## Naming Toggle Only (Legacy compatibility)

Unified naming:
```ini
zjets_only_unified_mode = true
```

Legacy split naming:
```ini
zjets_only_unified_mode = false
```

---

## Minimal [defaults] hints

Typical Z+jets-only closure defaults:

```ini
[defaults]
samples = Zll_Z_jets,Zll_Z_jets_MadGraph
config_file = /data/leet/FFTutorial/myanalysis-fastframes/Fit/sim_calib_LCali.yaml
```

Typical pseudo-data source:

```ini
[special]
zll_fake_data_file = Zll_Z_jets_MadGraph_run2_toy
```

---

## Quick sanity checks after generation

1. Generate config:
```bash
genconfig --settings <your_settings.ini>
```

2. Check mode effect on sample naming:
```bash
grep -n "Zll_Zjets_\|Zll_bkg_\|Zll_b_jets\|Zll_c_jets\|Zll_light_jets" trex-output-sim/configs_pcbt/config_PCBT_*.config | head
```

3. Check low-pT sensitive parameters:
```bash
grep -n "SFl_pcbt70_20_50\|Norm_l_20_50\|Norm_b_20_50\|Norm_c_20_50" trex-output-sim/SIM_CAL_GN2v01_PCBT_*/Fits/*.txt
```

4. Validate config parsing:
```bash
trex-fitter hwfdp trex-output-sim/configs_pcbt/<your_config>.config
```
