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
Do not run a separate `asetup` before `setup.sh`.

## Environment Sanity Check

```bash
which genconfig
which plotsf
which trex-fitter
python -c "import config_tools.generate_config as m; print(m.__file__)"
python -c "import plot_tools.all_in_one_scale_factor as m; print(m.__file__)"
python -c "import ROOT; print(ROOT.gROOT.GetVersion())"
```

The expected import roots are under `/home/leet/FF/myanalysis-fastframes/Fit/src`.

## Shutdown-Safe Wrapper

PyROOT can still segfault during interpreter teardown even when the command
itself succeeds. If that happens, use the wrapper form below to exit cleanly:

```bash
python -u -c "from config_tools.generate_config import main; main(); import os; os._exit(0)" --settings settings_ttbar_sl_alt.ini
python -u -c "from plot_tools.all_in_one_scale_factor import main; main(); import os; os._exit(0)" --settings settings_ttbar_sl_alt.ini
```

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

trex-fitter hwfdp trex-output-sim-combined/configs_pcbt/config_PCBT_HyPER_combined.config

trex-fitter hwfdp trex-output-sim-combined/configs_pcbt/config_PCBT_HyPER_combined_alt.config
```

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

If `plotsf` or `genconfig` exits with a PyROOT shutdown segfault, rerun with
the shutdown-safe wrapper shown above.

`plot_altMC_comp` is a legacy entry point for the truth-reference backend.
Prefer `plotsf --settings ...` with `[plotting] comparison = truth|auto` for
new workflows.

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

`[constraints] constrain_benhanced_charm_norms = true` applies only to
floating `Norm_bLep_c_*` parameters.  The configured
`benhanced_charm_norm_tau` value is emitted verbatim as the TREx `Tau` field;
it is not inverted or rescaled by the generator.  This dedicated constraint
does not affect `Norm_bLep_b_*`, fixed/off `Norm_bLep_c_*`, `Norm_bLep_l_*`,
Zll NormFactors, or the `POI:` list.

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
