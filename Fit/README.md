# Simultaneous Calibration Config Generation

This package generates TRExFitter configuration files for GN2 simultaneous calibration studies.

The active workflow is driven by canonical settings_*.ini files parsed by:

text src/config_tools/arguments_utils.py 

Only canonical settings sections are supported.

---

# Environment Setup

From a clean shell:

bash cd /home/leet/FF/myanalysis-fastframes/Fit  source /cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase/user/atlasLocalSetup.sh source setup.sh 

Use setup.sh for:

text genconfig plotsf plot_altMC_comp Python plotting modules 

Use the TRExFitter wrapper for running fits:

bash ./trex-fit.sh /path/to/generated.config 

The wrapper sets up the custom ROOT/TRExFitter environment and keeps the working directory as the Fit/ directory, so relative TRExFitter outputs are written under the configured fit_dir.

condor_setup.sh is only needed for batch/Condor-style TRExFitter jobs.

---

# Basic Workflow

## 1. Generate Configs

bash genconfig --settings settings_combined.ini 

Examples:

bash genconfig --settings settings_ttbar_sl_alt.ini genconfig --settings settings_zll_alt.ini genconfig --settings settings_combined.ini genconfig --settings settings_combined_alt.ini 

Generated configs are written under the configured [paths] config_dir.

---

## 2. Run TRExFitter

Run locally with the wrapper:

bash ./trex-fit.sh trex-output-sim-combined/configs_pcbt/config_PCBT_HyPER_combined_alt.config 

The default TRExFitter step sequence is:

text hwf 

Additional TRExFitter steps can be passed after the config:

bash ./trex-fit.sh trex-output-sim-combined/configs_pcbt/config_PCBT_HyPER_combined_alt.config hwfdp 

For logging:

bash ./trex-fit.sh trex-output-sim-combined/configs_pcbt/config_PCBT_HyPER_combined_alt.config \   2>&1 | tee trex_combined_alt_$(date +%Y%m%d_%H%M%S).log 

Submit batch jobs with pcbt_fit.sub where appropriate.

---

## 3. Plot Results

bash plotsf --settings settings_combined.ini 

Examples:

bash plotsf --settings settings_ttbar_sl_alt.ini plotsf --settings settings_zll_alt.ini plotsf --settings settings_combined.ini plotsf --settings settings_combined_alt.ini 

plotsf resolves the comparison backend from [plotting] comparison:

| Resolved comparison | Backend |
|---|---|
| cdi | all_in_one_scale_factor.py CDI/reference overlay |
| truth | altMCvsNominal.py truth alt/nom efficiency-ratio overlay |
| none | Fit SFs only |

For fit.target = alt_mc and comparison = auto, plotsf dispatches to the truth-reference backend. This is equivalent to using the plot_altMC_comp entry point.

For fit.target = data or asimov and comparison = auto, plotsf uses the CDI/reference overlay backend.

---

# Active Settings Files

Supported canonical sections are:

text [fit] [paths] [samples] [parameters] [constraints] [norm_factors] [cdi] [working_points] [jet_pt] [plotting] [region_splits] 

| Settings File | Description |
|---|---|
| settings_combined.ini | Real-data combined ttbar SL + Zll calibration |
| settings_ttbar_sl.ini | Real-data ttbar SL calibration |
| settings_ttbar_sl_alt.ini | ttbar SL Herwig pseudo-data closure |
| settings_ttbar_sl_alt_100mlb.ini | ttbar SL Herwig closure with electron 100WP mLB split regions and light mLB bLep modifiers |
| settings_ttbar_sl_alt_65GN2.ini | ttbar SL Herwig closure with muon 65WP GN2 split regions |
| settings_zll_alt.ini | Zll MadGraph pseudo-data closure |
| settings_combined_alt.ini | Combined Herwig + MadGraph pseudo-data closure |

---

# Settings Overview

## [fit]

| Setting | Allowed Values | Default | Description |
|---|---|---:|---|
| fit_name | string | required | Name used for generated config/output |
| target | data, alt_mc, asimov | required | Fit target type |
| profile | combined, ttbar_sl, zll | required | Calibration profile |
| alt_mc_source | none, auto, herwig, madgraph | none | Alternative MC source |
| reco_alg | string | HyPER | Reconstruction algorithm |
| run_period | run2, run3 | run2 | Data-taking period |
| config_file | path/string | required | FastFrames YAML config |
| do_lhscan | boolean | true | Emit doLHscan in generated config |
| only_ptbin | ptN, N, low,high | empty | Restrict generation to a single pT bin |
| only_wp | WP string | empty | Restrict generation to a single WP |

Rules:

text target = alt_mc requires alt_mc_source = auto, herwig, or madgraph target = data/asimov requires alt_mc_source = none target = asimov requires alt_mc_source = none 

---

## [paths]

| Setting | Required | Description |
|---|---:|---|
| input_dir | Yes | Input histogram directory |
| config_dir | Yes | Generated config output directory |
| fit_dir | Yes | Main TRExFitter output directory |

---

## [samples]

| Setting | Required | Description |
|---|---:|---|
| ttbar_sl | No | Comma-separated ttbar single-lepton samples |
| zll | No | Comma-separated Z+jets samples |
| zll_pseudodata_file | No | Optional Zll pseudo-data override |

For profile = combined, both ttbar_sl and zll sample groups are used.

The parser resolves the active fit model from the configured profile and sample groups.

---

## [parameters]

### Parameter Policies

| Policy | Description |
|---|---|
| float | Free floating parameter |
| fix | Fixed to nominal |
| fix_to_truth | Fixed to generator truth/reference |
| fix_to_constant:<value> | Fixed to a specific constant |
| constrain:<tau> | Floating parameter with Gaussian TREx Tau constraint |
| off | Disable NormFactor family where allowed |

off is not supported for shared SFs.

### Shared Scale Factors

These SFs are shared globally across all configured regions:

text SF_b SF_c SF_l 

| Setting | Allowed Policies | Description |
|---|---|---|
| SF_b | float, fix, fix_to_truth, fix_to_constant:<value>, constrain:<tau> | Shared b-jet SF |
| SF_c | float, fix, fix_to_truth, fix_to_constant:<value>, constrain:<tau> | Shared c-jet SF |
| SF_l | float, fix, fix_to_truth, fix_to_constant:<value>, constrain:<tau> | Shared light-jet SF |

### SF Overrides

SF overrides may be specified directly in [parameters].

Supported forms:

text SF_<flavour>_pcbt<wp> SF_<flavour>_pcbt<wp>_<pt_low>_<pt_high> SF<flavour>_pcbt<wp> SF<flavour>_pcbt<wp>_<pt_low>_<pt_high> 

Examples:

ini [parameters] SF_b = float SF_c = float SF_l = float SF_c_pcbt65 = fix_to_constant:1 

This fixes all emitted SFc_pcbt65_<pt> parameters to 1 while leaving other charm SFs floating.

Exact pT-bin overrides take precedence over WP-level overrides:

ini [parameters] SF_c = float SF_c_pcbt65 = fix_to_constant:1 SF_c_pcbt65_60_140 = float 

This fixes all SFc_pcbt65_* bins except SFc_pcbt65_60_140, which remains floating.

If constraints.merge_sfl_tail_bins = true, per-65 SFl overrides are rejected because the emitted 65–0 light parameter is merged onto the 70–65 parameter.

### Region-Owned Normalisation Factors

| Region | Parameters |
|---|---|
| ttbar SL electron b-enhanced | Norm_bLep_f(pt) |
| ttbar SL muon l/c-enhanced | Norm_W_ij(pt1, pt2) |
| Zll | Norm_Zll_b/c/l(pt) |

| Setting | Allowed Policies | Description |
|---|---|---|
| Norm_Zll_b | float, fix, fix_to_truth, fix_to_constant:<value>, constrain:<tau>, off | Zll b normalisation |
| Norm_Zll_c | float, fix, fix_to_truth, fix_to_constant:<value>, constrain:<tau>, off | Zll c normalisation |
| Norm_Zll_l | float, fix, fix_to_truth, fix_to_constant:<value>, constrain:<tau>, off | Zll light normalisation |
| Norm_W | float, fix, fix_to_truth, fix_to_constant:<value>, constrain:<tau>, off | W-probe normalisation family |
| Norm_bLep | float, fix, fix_to_truth, fix_to_constant:<value>, constrain:<tau>, off | b-enhanced normalisation family |

### NormFactor Overrides and Hierarchy

Overrides may be specified directly in [parameters].

| Setting | Description |
|---|---|
| Norm_bLep_b | b-enhanced b normalisation |
| Norm_bLep_c | b-enhanced c normalisation |
| Norm_bLep_l | b-enhanced light normalisation |
| Norm_W_b | All W-probe combinations containing b |
| Norm_W_c | All W-probe combinations containing c |
| Norm_W_l | All W-probe combinations containing light |
| Norm_W_<combo> | Specific W-probe flavour-combination group |
| Norm_W_<combo>_<ptW1_low>_<ptW1_high>_<ptW2_low>_<ptW2_high> | Exact W-probe bin override |
| Norm_bLep_<flavour>_<pt_low>_<pt_high> | Exact b-enhanced bin override |
| Norm_Zll_<flavour>_<pt_low>_<pt_high> | Exact Zll bin override |

Example:

ini [parameters] Norm_bLep_c = constrain:5 Norm_Zll_b = constrain:5 Norm_Zll_c = constrain:5 

The configured Tau value is emitted directly into the generated TRExFitter config.

Precedence is:

text exact pT-bin override   > WP-level override   > flavour-family policy   > family policy 

---

# Physics Model

The simultaneous calibration shares flavour-tagging SFs globally while using region-owned flavour normalisation factors to absorb flavour-fraction mismodelling between data and MC.

The design philosophy is:

| Region | Dominant Sensitivity | Typical NormFactor Behaviour |
|---|---|---|
| ttbar SL electron b-enhanced | b-jet SFs | Norm_bLep_b usually floated |
| ttbar SL muon l/c-enhanced | c/light separation | Norm_W_* floated or partially merged |
| Zll | light-jet SFs | Norm_Zll_l floated; heavy flavour often constrained |

Typical combined-fit strategy:

ini [parameters] SF_b = float SF_c = float SF_l = float  Norm_bLep_b = float Norm_bLep_c = constrain:5 Norm_bLep_l = float  Norm_W = float  Norm_Zll_b = constrain:5 Norm_Zll_c = constrain:5 Norm_Zll_l = float 

This keeps flavour-fraction freedom where the fit has sensitivity while preventing poorly constrained heavy-flavour nuisance directions from absorbing SF shifts.

---

# Alt-MC Closure

Alternative-MC closure uses alternative MC as pseudo-data while fitting nominal MC templates.

| Fit Type | Fixed SF Reference |
|---|---|
| alt_mc | Generator truth/reference |
| data | CDI/reference values |
| asimov | CDI/reference values |

Plotting comparison mode is configured in [plotting]:

ini [plotting] comparison = auto 

Allowed values:

| Value | Meaning |
|---|---|
| auto | Truth for alt_mc; CDI for data and asimov |
| truth | Generator truth comparison |
| cdi | CDI/reference comparison |
| none | Disable comparison overlay |

For comparison = truth, the plotting backend computes truth reference SFs as alternative/nominal MC efficiency ratios.

---

# [constraints]

| Setting | Type | Default | Description |
|---|---|---:|---|
| merge_sfl_tail_bins | boolean | false | Merge SFl 70–65 and 65–0 PCBT bins |
| fix_sfl_65_0_to_one | boolean | false | Fix SFl 65–0 bin to unity |
| exclude_wprobe_norm_combos | CSV | empty | Exclude full W-probe flavour combinations |
| exclude_wprobe_norm_bins | CSV | empty | Exclude exact W-probe bins |
| merge_wprobe_light_charm_norms | boolean | false | Merge ll/lc/cl W-probe normalisations |

Example:

ini [constraints] merge_wprobe_light_charm_norms = true exclude_wprobe_norm_bins = ll:140_400:140_400 

exclude_wprobe_norm_combos accepts W-probe flavour combinations such as:

text ll, lc, cl, cc, lb, bl, cb, bc, bb 

The parser rejects configurations that exclude all W-probe combinations.

---

# [norm_factors]

| Setting | Allowed Values | Description |
|---|---|---|
| blep_mlb_flavours | b, c, l, CSV, or empty | Enable mLB-split bLep NormFactors |

Requires:

ini [region_splits] electron_mlb = four_bin 

Example:

ini [norm_factors] blep_mlb_flavours = l 

---

# Split Regions

Optional split-region emission is controlled via:

ini [region_splits] electron_mlb = off|low_high|four_bin|true electron_mult3 = off|low_high|four_bin|true muon_65wp_gn2 = off|all|true|PCBT65_PCBT100 zll_65wp_gn2 = off|low_high|true zll_100_mzj = off|four_bin|true 

## Electron Split Regions

| Split Type | Description |
|---|---|
| mLB_* | m(lb)-based split regions |
| mult3Score_* | HyPER mult3 score split regions |

true maps to four_bin.

## Muon 65WP GN2 Split Regions

Examples:

ini [region_splits] muon_65wp_gn2 = PCBT65_PCBT100 

or:

ini [region_splits] muon_65wp_gn2 = all 

all enables exactly-one-65 pairings with:

text PCBT100 PCBT90 PCBT85 PCBT77 PCBT70 

It does not enable PCBT65_PCBT65.

## Zll Split Regions

Zll GN2 split:

ini [region_splits] zll_65wp_gn2 = low_high 

Zll 100WP mZ+j split:

ini [region_splits] zll_100_mzj = four_bin 

---

# [working_points]

Example:

ini [working_points] wp = ["90", "85", "77", "70", "65"] 

The anti-SF plot corresponds to the 100–90 fail bin and is derived from the configured pass WPs and MC efficiencies.

---

# [jet_pt]

Example:

ini [jet_pt] pt1 = [20, 40] pt2 = [40, 60] pt3 = [60, 140] pt4 = [140, 400] 

The fit.only_ptbin selector can restrict generation to one bin using:

text pt2 2 40,60 

---

# [cdi]

| Setting | Description |
|---|---|
| base_dir | Base directory for CDI/reference text files |
| b_jets | b-jet CDI file |
| c_jets | c-jet CDI file |
| l_jets | light-jet CDI file |
| cdi_fixing_strategy | CDI pT-bin mapping strategy |

Allowed cdi_fixing_strategy values:

| Value | Description |
|---|---|
| ordered | Map analysis bins to CDI entries by order |
| explicit_range | Prefer exact CDI pT range selected from the analysis bin |
| max_overlap | Select CDI bin with largest pT overlap |
| first_overlap | Select first overlapping CDI bin |
| mc_weighted_overlap | Compute MC-pass-yield-weighted SF over overlapping CDI bins |

Default:

ini [cdi] cdi_fixing_strategy = ordered 

The ordered strategy is useful when analysis bins and CDI bins do not have identical pT ranges but are intended to correspond by bin order.

Set:

bash export CDI_FIX_DEBUG=1 

to print CDI bin mapping diagnostics.

---

# [plotting]

| Setting | Allowed Values | Default | Description |
|---|---|---:|---|
| plot_flavours | all, b, c, l, or CSV subset | all | Flavours to plot |
| comparison | auto, truth, cdi, none | auto | Comparison overlay mode |
| show_cdi_uncertainty | boolean | true | Include CDI stat/sys/usys uncertainty |
| output_format | pdf, png, svg | pdf | Plot output format |
| use_manifest | boolean | false | Use manifest-based plotting sample resolution |

Examples:

ini [plotting] plot_flavours = all comparison = auto output_format = pdf 

Single-flavour plot:

ini [plotting] plot_flavours = l 

Two-flavour plot:

ini [plotting] plot_flavours = l,c 

The plotting code preserves the canonical flavour order from FLAV_AXIS, currently:

text l, c, b 

so plot_flavours = b,l is plotted as l,b.

---

# CDI and Anti-SF Plotting

For ordinary PCBT SF plots, the CDI overlay is read directly from the configured CDI text files.

For the 100–90 anti-SF bin, the CDI anti-SF is derived from the CDI pass-bin SFs and nominal MC pass efficiencies:

text SF_anti = (1 - sum_i SF_i * eff_i) / eff_fail eff_fail = 1 - sum_i eff_i 

where i runs over the configured pass WPs.

The CDI anti-SF uncertainty is propagated as:

text sigma_anti = sqrt(sum_i (eff_i / eff_fail * sigma_i)^2) 

where sigma_i is the CDI uncertainty parsed from:

text central_value(..., stat%) sys(..., syst%) usys(..., syst%) 

This propagation treats CDI pass-bin uncertainties as uncorrelated and treats MC efficiencies as fixed.

---

# Removed / Unsupported Settings

The parser intentionally rejects old non-canonical settings.

Use the current canonical alternatives:

| Removed style | Replacement |
|---|---|
| [wprobe] | [constraints] exclude_wprobe_norm_combos |
| [parameter_overrides] | Put native overrides directly in [parameters] |
| constraints.blep_norm_mlb_splits | [norm_factors] blep_mlb_flavours |
| parameters.Norm_bLep_light | parameters.Norm_bLep_l |
| parameters.Norm_W_light | parameters.Norm_W_l |
| parameters.Norm_ttbarSL_b/c/l | Native Norm_bLep_* and Norm_W_* |
| plotting.external_sf_file | Removed; external SF overlay is not part of the active workflow |

---

# Useful Commands

Generate:

bash genconfig --settings settings_combined_alt.ini 

Run fit:

bash ./trex-fit.sh trex-output-sim-combined/configs_pcbt/config_PCBT_HyPER_combined_alt.config 

Plot with automatic comparison backend:

bash plotsf --settings settings_combined_alt.ini 

Run truth-reference plotting directly:

bash plot_altMC_comp --settings settings_combined_alt.ini 

Check output plots:

bash find trex-output-sim-combined -path '*SFsPlots*' -type f | sort find trex-output-sim-combined -path '*SFsPlots_truthVSfit*' -type f | sort 

Compile-check Python modules after edits:

bash python -m py_compile \   src/config_tools/arguments_utils.py \   src/plot_tools/all_in_one_scale_factor.py \   src/plot_tools/altMCvsNominal.py \   src/plot_tools/readCDI.py \   src/plot_tools/sf_plot_style.py 
