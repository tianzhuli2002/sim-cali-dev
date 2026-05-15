# Simultaneous Calibration Config Generation

This package generates TRExFitter configuration files for GN2 simultaneous calibration studies using a canonical declarative settings interface.

---

# Environment Setup

From a clean shell:

```bash
cd /data/leet/FFTutorial/myanalysis-fastframes/Fit

source /cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase/user/atlasLocalSetup.sh
source setup.sh
```

Do not run a separate `asetup` before `setup.sh`.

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
```

Generated configs are written to:

```text
trex-output-sim/configs_pcbt/
```

---

## 2. Run TRExFitter

```bash
trex-fitter hwfdp trex-output-sim/configs_pcbt/config_PCBT_HyPER_all.config
```

Examples:

```bash
trex-fitter hwfdp trex-output-sim/configs_pcbt/config_PCBT_HyPER_ttbar_sl_alt.config

trex-fitter hwfdp trex-output-sim/configs_pcbt/config_PCBT_HyPER_zll_alt.config
```

---

## 3. Plot Results

```bash
plotsf --settings settings_combined.ini
```

Examples:

```bash
plotsf --settings settings_zll_alt.ini

plot_altMC_comp --settings settings_zll_alt.ini
```

---

# Active Settings Files

| Settings File | Description |
|---|---|
| `settings_combined.ini` | Real-data combined ttbar SL + Zll calibration |
| `settings_ttbar_sl_alt.ini` | ttbar SL Herwig pseudo-data closure |
| `settings_zll_alt.ini` | Zll MadGraph pseudo-data closure |
| `settings_all.ini` | Alias of `settings_combined.ini` |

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
| `constrain:<value>` | Gaussian-constrained parameter |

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

Notes:

- `Norm_ttbarSL_b/c/l(pt)` names are reserved for future ttbarSL-owned flavour normalization factors.
- These parameters are currently not emitted.

---

# Alt-MC Closure

Alternative-MC closure uses alternative MC as observed pseudo-data while retaining nominal MC as the fitted template.

Reference handling:

| Fit Type | Fixed SF Reference |
|---|---|
| `alt_mc` | Generator truth |
| `data` | CDI/reference values |
| `asimov` | CDI/reference values |

For Zll normalization factors, the CDI/reference convention corresponds to unit normalization.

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

