# Simultaneous Calibration Config Generation

This package generates TRExFitter configuration files for GN2 simultaneous calibration studies.

---

# Environment Setup

From a clean shell:

```bash
cd /home/leet/FF/myanalysis-fastframes/Fit

source /cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase/user/atlasLocalSetup.sh
source setup.sh
```

Use `setup.sh` for `genconfig`, `plotsf`, and Python plotting modules.

Use `condor_setup.sh` only for running `trex-fitter`.

---

# Basic Workflow

## 1. Generate Configs

```bash
genconfig --settings settings_combined.ini
```

Examples:

```bash
genconfig --settings settings_ttbar_sl_alt.ini
genconfig --settings settings_zll_alt.ini
genconfig --settings settings_combined.ini
genconfig --settings settings_combined_alt.ini
```

---

## 2. Run TRExFitter

Submit using `pcbt_fit.sub`, which sources the modified ROOT environment automatically.

---

## 3. Plot Results

```bash
plotsf --settings settings_combined.ini
```

Examples:

```bash
plotsf --settings settings_ttbar_sl_alt.ini

plotsf --settings settings_zll_alt.ini

plotsf --settings settings_combined.ini

plotsf --settings settings_combined_alt.ini
```

---

# Active Settings Files

The supported sections are:

```text
[fit]
[paths]
[samples]
[parameters]
[constraints]
[norm_factors]
[cdi]
[working_points]
[jet_pt]
[plotting]
[region_splits]
```

| Settings File | Description |
|---|---|
| `settings_combined.ini` | Real-data combined ttbar SL + Zll calibration |
| `settings_ttbar_sl.ini` | Real-data ttbar SL calibration |
| `settings_ttbar_sl_alt.ini` | ttbar SL Herwig pseudo-data closure |
| `settings_ttbar_sl_alt_100mlb.ini` | ttbar SL Herwig closure with electron 100WP mLB split regions and light mLB bLep modifiers |
| `settings_ttbar_sl_alt_65GN2.ini` | ttbar SL Herwig closure with muon 65WP GN2 split regions |
| `settings_zll_alt.ini` | Zll MadGraph pseudo-data closure |
| `settings_combined_alt.ini` | Combined Herwig + MadGraph pseudo-data closure |

---

# Settings Overview

## `[fit]`

| Setting | Allowed Values | Default | Description |
|---|---|---:|---|
| `fit_name` | string | required | Name used for generated config/output |
| `target` | `data`, `alt_mc`, `asimov` | required | Fit target type |
| `profile` | `combined`, `ttbar_sl`, `zll` | required | Calibration profile |
| `alt_mc_source` | `none`, `auto`, `herwig`, `madgraph` | `none` | Alternative MC source |
| `reco_alg` | string | `HyPER` | Reconstruction algorithm |
| `run_period` | `run2`, `run3` | `run2` | Data-taking period |
| `config_file` | path/string | required | FastFrames YAML config |
| `do_lhscan` | boolean | `true` | Emit `doLHscan` in generated config |
| `only_ptbin` | `ptN`, `N`, `low,high` | empty | Restrict generation to a single $begin:math:text$p\_T$end:math:text$ bin |
| `only_wp` | WP string | empty | Restrict generation to a single WP |

---

## `[paths]`

| Setting | Required | Description |
|---|---:|---|
| `input_dir` | Yes | Input histogram directory |
| `config_dir` | Yes | Generated config output directory |
| `fit_dir` | Yes | Main TRExFitter output directory |

---

## `[samples]`

| Setting | Required | Description |
|---|---:|---|
| `ttbar_sl` | No | Comma-separated ttbar SL samples |
| `zll` | No | Comma-separated Z+jets samples |
| `zll_pseudodata_file` | No | Optional Zll pseudo-data override |

For `profile = combined`, both `ttbar_sl` and `zll` samples are used.

---

## `[parameters]`

### Parameter Policies

| Policy | Description |
|---|---|
| `float` | Free floating parameter |
| `fix` | Fixed to nominal |
| `fix_to_truth` | Fixed to generator truth/reference |
| `constrain:<tau>` | Floating parameter with Gaussian TREx `Tau` constraint |
| `off` | Disable NormFactor family where allowed |

### Shared Scale Factors

These SFs are shared across all configured regions:

```text
SF_b
SF_c
SF_l
```

| Setting | Allowed Policies | Description |
|---|---|---|
| `SF_b` | `float`, `fix`, `fix_to_truth`, `constrain:<tau>` | Shared b-jet SF |
| `SF_c` | `float`, `fix`, `fix_to_truth`, `constrain:<tau>` | Shared c-jet SF |
| `SF_l` | `float`, `fix`, `fix_to_truth`, `constrain:<tau>` | Shared light-jet SF |

### Region-Owned Normalisation Factors

| Region | Parameters |
|---|---|
| ttbar SL electron b-enhanced | `Norm_bLep_f(pt)` |
| ttbar SL muon l/c-enhanced | `Norm_W_ij(pt1, pt2)` |
| Zll | `Norm_Zll_b/c/l(pt)` |

| Setting | Allowed Policies | Description |
|---|---|---|
| `Norm_Zll_b` | `float`, `fix`, `fix_to_truth`, `constrain:<tau>`, `off` | Zll b normalisation |
| `Norm_Zll_c` | `float`, `fix`, `fix_to_truth`, `constrain:<tau>`, `off` | Zll c normalisation |
| `Norm_Zll_l` | `float`, `fix`, `fix_to_truth`, `constrain:<tau>`, `off` | Zll light normalisation |
| `Norm_W` | `float`, `fix`, `fix_to_truth`, `constrain:<tau>`, `off` | W-probe normalisation family |
| `Norm_bLep` | `float`, `fix`, `fix_to_truth`, `constrain:<tau>`, `off` | b-enhanced normalisation family |

### Overrides and Hierarchy

Overrides may be specified directly in `[parameters]`.

| Setting | Description |
|---|---|
| `Norm_bLep_b` | b-enhanced b normalisation |
| `Norm_bLep_c` | b-enhanced c normalisation |
| `Norm_bLep_l` | b-enhanced light normalisation |
| `Norm_W_b` | All W-probe combinations containing b |
| `Norm_W_c` | All W-probe combinations containing c |
| `Norm_W_l` | All W-probe combinations containing light |
| `Norm_W_<combo>` | Specific W-probe flavour-combination group |
| `Norm_W_<combo>_<ptW1>_<ptW2>` | Exact W-probe bin override |
| `Norm_bLep_<flavour>_<pt_low>_<pt_high>` | Exact b-enhanced bin override |
| `Norm_Zll_<flavour>_<pt_low>_<pt_high>` | Exact Zll bin override |

Example:

```ini
[parameters]
Norm_bLep_c = constrain:5
Norm_Zll_b = constrain:5
Norm_Zll_c = constrain:5
```

The configured `Tau` value is emitted directly into the generated TRExFitter config.

Precedence is:

exact pT-bin override
  > WP-level override
  > flavour-family policy

Examples:

```ini
[parameters]
SF_b = float
SF_c = float
SF_l = float
SF_c_pcbt65 = fix_to_constant:1
```

This fixes all emitted SFc_pcbt65_<pt> parameters to 1 while leaving
other charm SFs floating.

Exact pT-bin overrides take precedence over WP-level overrides:

```ini
[parameters]
SF_c = float
SF_c_pcbt65 = fix_to_constant:1
SF_c_pcbt65_60_140 = float
```

This fixes all SFc_pcbt65_* bins except SFc_pcbt65_60_140, which
remains floating.

# Physics Model

The simultaneous calibration shares flavour-tagging SFs globally while using region-owned flavour normalisation factors to absorb flavour-fraction mismodelling between data and MC.

The design philosophy is:

| Region | Dominant Sensitivity | Typical NormFactor Behaviour |
|---|---|---|
| ttbar SL electron b-enhanced | b-jet SFs | `Norm_bLep_b` usually floated |
| ttbar SL muon l/c-enhanced | c/light separation | `Norm_W_*` floated or partially merged |
| Zll | light-jet SFs | `Norm_Zll_l` floated; heavy flavour often constrained |

Typical combined-fit strategy:

```ini
[parameters]
SF_b = float
SF_c = float
SF_l = float

Norm_bLep_b = float
Norm_bLep_c = constrain:5
Norm_bLep_l = float

Norm_W = float

Norm_Zll_b = constrain:5
Norm_Zll_c = constrain:5
Norm_Zll_l = float
```

This keeps flavour-fraction freedom where the fit has sensitivity while preventing poorly constrained heavy-flavour nuisance directions from absorbing SF shifts.

---

# Alt-MC Closure

Alternative-MC closure uses alternative MC as pseudo-data while fitting nominal MC templates.

| Fit Type | Fixed SF Reference |
|---|---|
| `alt_mc` | Generator truth |
| `data` | CDI/reference values |
| `asimov` | CDI/reference values |

Plotting comparison mode is configured in `[plotting]`:

```ini
[plotting]
comparison = auto
```

Allowed values:

| Value | Meaning |
|---|---|
| `auto` | Truth for alt-MC; CDI for data/asimov |
| `truth` | Generator truth comparison |
| `cdi` | CDI/reference comparison |
| `none` | Disable comparison overlay |

---

# `[constraints]`

| Setting | Type | Default | Description |
|---|---|---:|---|
| `merge_sfl_tail_bins` | boolean | `false` | Merge SFl 70–65 and 65–0 PCBT bins |
| `fix_sfl_65_0_to_one` | boolean | `false` | Fix SFl 65–0 bin to unity |
| `exclude_wprobe_norm_combos` | CSV | empty | Exclude full W-probe flavour combinations |
| `exclude_wprobe_norm_bins` | CSV | empty | Exclude exact W-probe bins |
| `merge_wprobe_light_charm_norms` | boolean | `false` | Merge ll/lc/cl W-probe normalisations |

Example:

```ini
[constraints]
merge_wprobe_light_charm_norms = true
exclude_wprobe_norm_bins = ll:140_400:140_400
```

---

# `[norm_factors]`

| Setting | Allowed Values | Description |
|---|---|---|
| `blep_mlb_flavours` | `b`, `c`, `l`, CSV, or empty | Enable mLB-split bLep NormFactors |

Requires:

```ini
[region_splits]
electron_mlb = four_bin
```

---

# Split Regions

Optional split-region emission is controlled via:

```ini
[region_splits]
electron_mlb = off|low_high|four_bin|true
electron_mult3 = off|low_high|four_bin|true
muon_65wp_gn2 = off|all|true|PCBT65_PCBT100
```

## Electron Split Regions

| Split Type | Description |
|---|---|
| `mLB_*` | m(lb)-based split regions |
| `mult3Score_*` | HyPER mult3 score split regions |

## Muon 65WP GN2 Split Regions

Examples:

```ini
[region_splits]
muon_65wp_gn2 = PCBT65_PCBT100
```

or

```ini
[region_splits]
muon_65wp_gn2 = all
```

`all` enables exactly-one-65 pairings with:

```text
PCBT100
PCBT90
PCBT85
PCBT77
PCBT70
```

It does not enable `PCBT65_PCBT65`.

---

# `[working_points]`

Example:

```ini
[working_points]
wp = ["90", "85", "77", "70", "65"]
```

---

# `[jet_pt]`

Example:

```ini
[jet_pt]
pt1 = [20, 40]
pt2 = [40, 60]
pt3 = [60, 140]
pt4 = [140, 400]
```

---

# `[cdi]`

| Setting | Description |
|---|---|
| `base_dir` | Base directory for CDI/reference files |
| `b_jets` | b-jet CDI file |
| `c_jets` | c-jet CDI file |
| `l_jets` | light-jet CDI file |

---

# `[plotting]`

| Setting | Allowed Values | Default | Description |
|---|---|---:|---|
| `plot_flavours` | `all` or flavour selector | `all` | Flavours to plot |
| `comparison` | `auto`, `truth`, `cdi`, `none` | `auto` | Comparison overlay mode |
| `show_cdi_uncertainty` | boolean | `true` | Draw CDI uncertainty bands |
| `output_format` | string | `pdf` | Plot output format |
| `use_manifest` | boolean | `false` | Use manifest-based plotting |