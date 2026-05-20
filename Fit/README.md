# Simultaneous Calibration Config Generation

This package generates TRExFitter configuration files for GN2 simultaneous calibration studies using a canonical declarative settings interface.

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

## 2. Run TRExFitter using pcbt_fit.sub (sources modified ROOT environment)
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

plot_altMC_comp --settings settings_zll_alt.ini
```

# Active Settings Files

Active settings are canonical-only.  The supported sections are:

```text
[fit] [paths] [samples] [parameters] [constraints] [cdi]
[working_points] [jet_pt] [plotting] [region_splits]
```

| Settings File | Description |
|---|---|
| `settings_combined.ini` | Real-data combined ttbar SL + Zll calibration |
| `settings_ttbar_sl.ini` | Real-data ttbar SL calibration |
| `settings_ttbar_sl_alt.ini` | ttbar SL Herwig pseudo-data closure |
| `settings_zll_alt.ini` | Zll MadGraph pseudo-data closure |
| `settings_combined_alt.ini` | Combined Herwig + MadGraph pseudo-data closure |

---

# Canonical Settings Interface

## `[fit]`

| Setting | Accepted Values | Description |
|---|---|---|
| `target` | `data`, `alt_mc`, `asimov` | Fit target type |
| `profile` | `combined`, `ttbar_sl`, `zll` | Calibration profile |
| `alt_mc_source` | `none`, `auto`, `herwig`, `madgraph` | Alternative MC source |
| `reco_alg` | e.g. `HyPER` | Reconstruction algorithm |
| `run_period` | e.g. `run2` | Data-taking period |

---

## `[parameters]`

| Policy | Description |
|---|---|
| `float` | Free floating parameter |
| `fix_to_cdi` | Fixed to CDI reference |
| `fix_to_truth` | Fixed to generator truth |
| `off` | Disable parameter family |
| `fix_to_constant:<value>` | Fixed to explicit constant |
| `constrain:<tau>` | Floating parameter with TREx `Tau` constraint |

For `target = alt_mc`, `fix_to_truth` uses the active calibration profile:

| Profile | Truth-reference source |
|---|---|
| `ttbar_sl` | ttbar single-lepton nominal vs Herwig efficiencies/yields |
| `zll` | nominal Z+jets vs MadGraph Z+jets efficiencies/yields |
| `combined` | effective simultaneous composition: ttbar nominal/Herwig plus Z+jets nominal/MadGraph, with nominal backgrounds included |

For combined alt-MC closures, shared SF truth references are effective
composition ratios across both calibration profiles. Region-owned NormFactors
remain local: `Norm_W` and `Norm_bLep_*` use ttbar SL yield ratios, while
`Norm_Zll_*` uses Zll yield ratios.

The source policy is implemented in `src/config_tools/truth_reference.py` and
shared by config generation and truth-reference plotting. Missing truth inputs
raise an error; they are not silently replaced by unit SFs.

---

# Physics Model

The simultaneous calibration shares:

```text
SF_b
SF_c
SF_l
```

across all configured regions.

Normalization factors are region-owned:

| Region | Parameters |
|---|---|
| ttbar SL electron b-enhanced | `Norm_bLep_f(pt)` |
| ttbar SL muon l/c-enhanced | `Norm_W_ij(pt1, pt2)` |
| Zll | `Norm_Zll_b/c/l(pt)` |

Use `Norm_bLep_c = constrain:<tau>` for constrained b-enhanced charm
normalization factors, for example:

```ini
[parameters]
Norm_bLep_c = constrain:20
```

The configured Tau is emitted verbatim as the TREx `Tau` field; it is not
inverted or rescaled by the generator.  This dedicated constraint does not
affect `Norm_bLep_b_*`, fixed/off `Norm_bLep_c_*`, `Norm_bLep_l_*`, Zll
NormFactors, or the `POI:` list.
---

# Alt-MC Closure

Alternative-MC closure uses alternative MC as observed pseudo-data while retaining nominal MC as the fitted template.

Reference handling:

| Fit Type | Fixed SF Reference |
|---|---|
| `alt_mc` | Generator truth |
| `data` | CDI/reference values |
| `asimov` | CDI/reference values |

Plotting comparison is configured in `[plotting]`, not `[cdi]`:

```ini
[plotting]
comparison = auto   # auto, truth, cdi, or none
```

`auto` resolves to generator truth for `target = alt_mc` and to CDI/reference
overlays for `target = data` or `target = asimov`. `[cdi]` should only contain
the reference file locations (`base_dir`, `b_jets`, `c_jets`, `l_jets`).

---

# Split Regions

Optional split-region emission is controlled via:

```ini
[region_splits]
```

## Electron Split Regions

Fit-oriented split extensions:

| Split Type | Description |
|---|---|
| `mLB_*` | m(lb)-based splitting |
| `mult3Score_*` | HyPER mult3 score splitting |

---
